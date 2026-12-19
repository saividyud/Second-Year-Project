# Importing the necessary modules
from typing import Callable, List, Optional
import hashlib
import json
import warnings
from pathlib import Path

import numpy as np
import scipy.optimize as optimize
from scipy.signal import lfilter
import pandas as pd

from tqdm import tqdm
import time as t
import sys
import concurrent.futures as cf

import astropy.units as u
import astropy.constants as c

# Custom libraries
import functions
from PhotonicLanternDevice import PhotonicLanternDevice

class PhotonicLanternNoise:
    '''
    Class to add various noise terms to the output of a photonic lantern device. The noise terms include:
    1. Tip/tilt jitter noise (correlated noise)
    2. Photon noise (Poisson noise)
    3. Dark current noise (Poisson noise)
    4. Read noise (Gaussian noise)
    5. APD/shot noise

    Parameters
    ----------
    lantern : PhotonicLanternDevice
        The photonic lantern device to which noise will be added
    DT : float
        Time per frame of exposure [s]
    N_FRAMES_PER_EXP : int
        Number of frames per exposure
    N_EXP : int
        Number of exposures

    SIGMA_JITTER : float
        Standard deviation of the jitter noise [mas]
    TAU_JITTER : float
        Correlation time of the jitter noise [s]

    WAV_RANGE : np.ndarray
        Wavelength range of the spectra [nm]
    THROUGHPUT : float
        The throughput of the photonic lantern [dimensionless]
    flux_units : astropy.units.Unit
        The units of the flux [erg/s/cm^2/nm]

    N_PIXELS_PSF : int, optional
        The number of pixels across the PSF camera (stored for reference: the camera is simulated at the level of
        centroids, not images) (default is None)
    DT_PSF : float, optional
        Integration time of one PSF camera frame [s]. Setting it turns on the simultaneous PSF camera, which can
        have any integration time relative to DT (default is None, in which case the PSF camera is not simulated)
    FOV_PSF : float, optional
        Field of view of the PSF camera [mas] (stored for reference) (default is None)
    WAV_PSF : float, optional
        Central wavelength of the PSF camera [nm] (default is None, which uses the lantern's WAV_MIDDLE)
    STREHL_PSF : float, optional
        Strehl ratio at the PSF camera wavelength (default is 1)
    PHOTON_RATE_PSF : float, optional
        Number of photons per second detected by the PSF camera [photons/s] (default is None)
    SIGMA_CENTROID_PSF : float, optional
        Centroid error of one full PSF camera frame [mas]. Overrides the value computed from WAV_PSF, STREHL_PSF and
        PHOTON_RATE_PSF, sigma = 0.42 (lambda/D) / sqrt(S N_ph) (default is None; if neither is available, the camera
        measures the jitter perfectly)
    SIGMA_NCP : float, optional
        RMS per axis of the non-common-path jitter, which the lantern sees but the PSF camera does not [mas]
        (default is 0)
    TAU_NCP : float, optional
        Correlation time of the non-common-path jitter [s] (default is None, which uses TAU_JITTER)
    N_JITTER_SUBSTEPS : int, optional
        Number of jitter samples per lantern frame, so that the motion during a frame is included (default is None:
        1 without the PSF camera, otherwise enough for at least 10 samples per frame of the faster detector)

    N_PIXELS : int, optional
        The number of pixels in a trace (per wavelength channel per port) (default is 4)
    DARK_CURRENT : float, optional
        The dark current of the detector [e-/pixel/s] (default is 80)
    N_DARK_FRAMES : int, optional
        The number of dark frames to simulate (default is 100)

    EXCESS_NOISE : float, optional
        The excess noise factor of the detector (default is 1.25)

    N_READS : int, optional
        The number of reads per exposure (default is 1)
    READ_NOISE : float, optional
        The read noise of the detector [e- rms/pixel/read] (default is 1)

    seed : int, optional
        The seed for the random number generator (default is 42)

    use_jitter_cache : bool, optional
        Whether to reuse previously computed jitter exposures with identical inputs (default is True)
    jitter_cache_dir : str or Path, optional
        Directory in which to also store jitter exposures on disk, so they persist between sessions
        (default is None, in which case the cache is held in memory only)
    '''

    # In-memory jitter cache shared by all instances, so a new instance with different detector
    # parameters (but the same jitter inputs) reuses the jitter exposures:
    # {key: (flux (N_EXP x N_SPEC x N_PORTS), common-path track (N_SUBSTEPS x 2), non-common-path track (N_SUBSTEPS x 2) or None)}
    _JITTER_CACHE = {}

    # Bump this whenever the jitter algorithm changes, so stale cached results are not reused
    # (v2: OU process generated with scipy.signal.lfilter, which draws the random numbers in a different order)
    _JITTER_CACHE_VERSION = 2

    def __init__(self, lantern : PhotonicLanternDevice, DT : float, N_FRAMES_PER_EXP : int, N_EXP : int,
                 SIGMA_JITTER : float, TAU_JITTER : float,
                 WAV_RANGE : np.ndarray, THROUGHPUT : float, flux_units : u.Unit = u.erg / u.s / u.cm**2 / u.um,
                 N_PIXELS_PSF : int = None, DT_PSF : float = None, FOV_PSF : float = None,
                 WAV_PSF : float = None, STREHL_PSF : float = 1.0, PHOTON_RATE_PSF : float = None,
                 SIGMA_CENTROID_PSF : float = None, SIGMA_NCP : float = 0.0, TAU_NCP : float = None,
                 N_JITTER_SUBSTEPS : int = None,
                 N_PIXELS : int = 4, DARK_CURRENT : float = 80, N_DARK_FRAMES : int = 100,
                 EXCESS_NOISE : float = 1.25,
                 N_READS  : int = 1, READ_NOISE  : float = 1,
                 seed : int = 42,
                 use_jitter_cache : bool = True, jitter_cache_dir : Optional[str] = './datafiles/jitter_cache'):
        self.lantern = lantern

        self.use_jitter_cache = use_jitter_cache
        self.jitter_cache_dir = Path(jitter_cache_dir) if jitter_cache_dir is not None else None
        if self.jitter_cache_dir is not None:
            self.jitter_cache_dir.mkdir(parents=True, exist_ok=True)
        self.jitter_cache_hit = None # Whether the last jitter calculation came from the cache

        self.DT = DT
        self.N_FRAMES_PER_EXP = N_FRAMES_PER_EXP
        self.N_EXP = N_EXP
        self.N_FRAMES = self.N_FRAMES_PER_EXP * self.N_EXP
        # Computing total exposure time per exposure and for the whole observation
        self.T_EXP = self.N_FRAMES_PER_EXP * self.DT * u.s # [s]
        self.T_OBS = self.N_EXP * self.T_EXP.value # [s]

        # All times use one continuous clock for the whole observation, with t = 0 at the start of the first exposure,
        # and exposures taken back to back. Edges are built from integer indices (k * dt) rather than with
        # np.arange(0, T, dt), which can return one element too many because of floating-point rounding
        self.EDGES_EXP = np.arange(self.N_EXP + 1) * self.T_EXP.value # [s], start/end time of every exposure (N_EXP + 1)
        self.EDGES_FRAMES = np.arange(self.N_FRAMES + 1) * self.DT # [s], start/end time of every lantern frame (N_FRAMES + 1)
        self.TIMES_FRAMES = self.EDGES_FRAMES[:-1] # [s], start time of every lantern frame (N_FRAMES)

        # Common-path tip/tilt jitter (seen by both the lantern and the PSF camera)
        self.SIGMA_JITTER = SIGMA_JITTER
        self.TAU_JITTER = TAU_JITTER

        # Non-common-path tip/tilt jitter (seen by the lantern only)
        self.SIGMA_NCP = SIGMA_NCP
        self.TAU_NCP = self.TAU_JITTER if TAU_NCP is None else TAU_NCP

        self.WAV_RANGE = WAV_RANGE
        self.THROUGHPUT = THROUGHPUT
        self.flux_units = flux_units

        # PSF camera parameters (the camera is turned on by giving it an integration time)
        self.N_PIXELS_PSF = N_PIXELS_PSF
        self.DT_PSF = DT_PSF
        self.FOV_PSF = FOV_PSF
        self.WAV_PSF = self.lantern.WAV_MIDDLE if WAV_PSF is None else WAV_PSF
        self.STREHL_PSF = STREHL_PSF
        self.PHOTON_RATE_PSF = PHOTON_RATE_PSF
        self.calibrate_jitter = self.DT_PSF is not None

        # Jitter substeps: the jitter is sampled N_JITTER_SUBSTEPS times per lantern frame. The substep divides DT
        # exactly, so every lantern frame and exposure starts and ends exactly on a substep edge (no fractional
        # weights and no drift for the lantern). Only the PSF camera, whose DT_PSF is arbitrary, needs fractional weights
        if N_JITTER_SUBSTEPS is None:
            N_JITTER_SUBSTEPS = int(np.ceil(10 * self.DT / min(self.DT, self.DT_PSF))) if self.calibrate_jitter else 1
        self.N_JITTER_SUBSTEPS = int(N_JITTER_SUBSTEPS)
        self.DT_SUBSTEP = self.DT / self.N_JITTER_SUBSTEPS # [s], time between jitter samples
        self.N_SUBSTEPS_PER_EXP = self.N_FRAMES_PER_EXP * self.N_JITTER_SUBSTEPS # number of jitter samples per exposure
        self.N_SUBSTEPS = self.N_EXP * self.N_SUBSTEPS_PER_EXP # total number of jitter samples
        self.EDGES_SUBSTEPS = np.arange(self.N_SUBSTEPS + 1) * self.DT_SUBSTEP # [s], start/end time of every jitter sample (N_SUBSTEPS + 1)

        if self.calibrate_jitter:
            # Number of PSF camera frames needed to cover the observation. The camera runs continuously and is not
            # synchronized with the lantern, so its frames straddle lantern frame and exposure boundaries
            ratio = self.T_OBS / self.DT_PSF
            self.N_FRAMES_PSF = int(round(ratio)) if np.isclose(ratio, round(ratio), rtol=0, atol=1e-6) else int(np.ceil(ratio))

            # Camera frame edges. The last frame is cut short at the end of the observation if DT_PSF does not divide T_OBS
            self.EDGES_PSF = np.minimum(np.arange(self.N_FRAMES_PSF + 1) * self.DT_PSF, self.T_OBS) # [s] (N_FRAMES_PSF + 1)
            self.TIMES_FRAMES_PSF = self.EDGES_PSF[:-1] # [s], start time of every PSF camera frame (N_FRAMES_PSF)

            # Centroid error of one full camera frame: sigma_PSF / sqrt(S * N_ph), with sigma_PSF = 0.42 lambda / D, the
            # width of the Gaussian that best fits the core of the Airy pattern
            if SIGMA_CENTROID_PSF is not None:
                self.SIGMA_CENTROID_PSF = SIGMA_CENTROID_PSF
            elif self.PHOTON_RATE_PSF is not None:
                self.SIGMA_PSF = 0.42 * self.WAV_PSF * 1e-9 / self.lantern.DIAMETER / self.lantern.MAS_TO_RAD # [mas]
                N_PHOTONS_PSF = self.PHOTON_RATE_PSF * self.DT_PSF # photons per camera frame
                self.SIGMA_CENTROID_PSF = self.SIGMA_PSF / np.sqrt(self.STREHL_PSF * N_PHOTONS_PSF) # [mas]
            else:
                self.SIGMA_CENTROID_PSF = 0.0 # perfect centroiding

            # The jitter track is piecewise constant over each substep, so it should be well sampled within a camera frame
            if self.DT_SUBSTEP > self.DT_PSF / 5:
                warnings.warn(f'DT_SUBSTEP ({self.DT_SUBSTEP:.2e} s) is more than 1/5 of DT_PSF ({self.DT_PSF:.2e} s); '
                              'increase N_JITTER_SUBSTEPS to resolve the motion within a PSF camera frame.')

            print(f'Calibrating jitter with a simulated PSF camera: {self.N_FRAMES_PSF} frames of {self.DT_PSF*1e3:.2f} ms, '
                  f'centroid error {self.SIGMA_CENTROID_PSF:.3f} mas per frame, '
                  f'{self.N_JITTER_SUBSTEPS} jitter samples per lantern frame ({self.DT_SUBSTEP*1e3:.3f} ms).')

        self.N_PIXELS = N_PIXELS
        self.DARK_CURRENT = DARK_CURRENT
        self.N_DARK_FRAMES = N_DARK_FRAMES
        # Expected dark current counts per exposure
        self.DARK_EXPECTED = self.DARK_CURRENT * self.N_PIXELS * self.T_EXP.to(u.s).value # [e-]
        
        self.EXCESS_NOISE = EXCESS_NOISE

        self.N_READS = N_READS
        self.READ_NOISE = READ_NOISE

        self.seed = seed

        # Calibration constant: total output for a unit-flux, on-axis point source (N_SPEC,)
        self.norm = self.lantern.calculate_flat_outputs_per_body(np.zeros((1, 2)))[0].sum(axis=1)

        # Computing flux to photon count conversion constants
        wav = self.WAV_RANGE * u.nm # [nm], wavelength range
        dlam = np.gradient(wav) # [nm], wavelength channel spacing
        area = np.pi * (self.lantern.DIAMETER * u.m / 2)**2 # [m^2], area of the telescope aperture
        E_PHOTON = (c.h * c.c / wav).to(u.erg) # [erg], energy of a photon at each wavelength

        self.flux_to_counts = (flux_units * dlam * area * self.T_EXP * THROUGHPUT / E_PHOTON).decompose().value

        self.noise_terms = []

    def compute_point_with_noise(self, positions : np.ndarray, spectra : np.ndarray) -> np.ndarray:
        '''
        Computes the outputs of the photonic lantern with noise added, given a set of point sources with positions and spectra.

        Parameters
        ----------
        positions : np.ndarray
            Array of positions [mas] (N_BODIES x 2)
        spectra : np.ndarray
            Array of spectra over the same wavelength range (N_BODIES x N_SPEC)

        Returns
        -------
        noisy_outputs : np.ndarray
            Array of output spectra from each photonic lantern port in counts (N_EXP x N_SPEC x N_PORTS)
        '''
        # Defining RNGs for each different noise term and different ones for science vs calibration
        rngs = {name: np.random.default_rng([self.seed, k]) for k, name in enumerate(
            ['jitter', 'photon', 'dark_sci', 'dark_cal', 'gain_sci', 'gain_cal', 'read_sci', 'read_cal']
        )}

        # Calculating the outputs of the photonic lantern without noise
        self.static_outputs = self.lantern.compute_point(positions, spectra) / self.norm[:, np.newaxis]  # Normalizing the outputs by the total light coming through the photonic lantern

        # Stage 1: expected flux per exposure with jitter noise (N_EXP x N_SPEC x N_PORTS)
        if 'jitter' in self.noise_terms:
            flux = self._cached_jitter(
                'point', {'positions': positions, 'spectra': spectra},
                lambda: self._add_jitter_noise(positions, spectra, rngs['jitter'])
            )
        else:
            flux = np.broadcast_to(self.static_outputs, (self.N_EXP,) + self.static_outputs.shape).copy()

        # Converting to counts before proceeding
        self.expected_counts = flux * self.flux_to_counts[np.newaxis, :, np.newaxis]
        counts = self.expected_counts.copy()

        # Initializing the dark frames array to store the dark current noise for each exposure
        dark_frames = None

        # Stage 2: adding photon noise
        if 'photon' in self.noise_terms:
            counts = self._add_photon_noise(self.expected_counts, rngs['photon'])

        # Stage 3: adding dark current noise
        if 'dark_current' in self.noise_terms:
            counts = self._add_dark_current_noise(counts, rngs['dark_sci'], science=True)
            dark_frames = self._add_dark_current_noise(counts, rngs['dark_cal'], science=False)

        # Stage 4: adding avalanche gain noise
        if 'avalanche_gain' in self.noise_terms:
            counts = self._add_avalanche_gain_noise(counts, rngs['gain_sci'])
            if dark_frames is not None:
                dark_frames = self._add_avalanche_gain_noise(dark_frames, rngs['gain_cal'])

        # Stage 5: adding read noise
        if 'read_noise' in self.noise_terms:
            counts = self._add_read_noise(counts, rngs['read_sci'])
            if dark_frames is not None:
                dark_frames = self._add_read_noise(dark_frames, rngs['read_cal'])

        # Computing a final master dark frame by averaging the dark frames
        self.master_dark_frame = dark_frames.mean(axis=0) if dark_frames is not None else np.zeros(counts.shape[1:])
        self.noisy_outputs = counts - self.master_dark_frame[np.newaxis]

        return self.noisy_outputs

    def compute_image_with_noise(self, images : np.ndarray) -> np.ndarray:
        '''
        Computes the outputs of the photonic lantern with noise added, given a set of images that vary as a function of wavelength.

        Parameters
        ----------
        images : np.ndarray
            Array of images over the same wavelength range (N_SPEC x N_IMAGE x N_IMAGE)

        Returns
        -------
        noisy_outputs : np.ndarray
            Array of output spectra from each photonic lantern port in counts (N_EXP x N_SPEC x N_PORTS)
        '''
        # Checking some important parameters
        if not self.lantern.accept_images:
            raise ValueError('The photonic lantern device has not been set up to accept images. Please run `.create_image_grid()` in the PhotonicLanternDevice class.')

        if images.shape[0] != self.lantern.N_SPEC:
            raise ValueError(f'The number of wavelength channels in the images ({images.shape[0]}) does not match the number of wavelength channels in the photonic lantern device ({self.lantern.N_SPEC}).')

        if images.shape[1] != self.lantern.N_IMAGE or images.shape[2] != self.lantern.N_IMAGE:
            raise ValueError(f'The image dimensions ({images.shape[1]} x {images.shape[2]}) do not match the expected dimensions of the photonic lantern device ({self.lantern.N_IMAGE} x {self.lantern.N_IMAGE}).')

        # Defining RNGs for each different noise term and different ones for science vs calibration
        rngs = {name: np.random.default_rng([self.seed, k]) for k, name in enumerate(
            ['jitter', 'photon', 'dark_sci', 'dark_cal', 'gain_sci', 'gain_cal', 'read_sci', 'read_cal']
        )}

        # Calculating the outputs of the photonic lantern without noise
        self.static_outputs = self.lantern.compute_image(images) / self.norm[:, np.newaxis]  # Normalizing the outputs by the total light coming through the photonic lantern

        # Stage 1: expected flux per exposure with jitter noise (N_EXP x N_SPEC x N_PORTS)
        if 'jitter' in self.noise_terms:
            flux = self._cached_jitter(
                'image', {'images': images},
                lambda: self._add_jitter_noise_for_images(images, rngs['jitter'])
            )
        else:
            flux = np.broadcast_to(self.static_outputs, (self.N_EXP,) + self.static_outputs.shape).copy()

        # Converting to counts before proceeding
        self.expected_counts = flux * self.flux_to_counts[np.newaxis, :, np.newaxis]
        counts = self.expected_counts.copy()

        # Initializing the dark frames array to store the dark current noise for each exposure
        dark_frames = None

        # Stage 2: adding photon noise
        if 'photon' in self.noise_terms:
            counts = self._add_photon_noise(self.expected_counts, rngs['photon'])

        # Stage 3: adding dark current noise
        if 'dark_current' in self.noise_terms:
            counts = self._add_dark_current_noise(counts, rngs['dark_sci'], science=True)
            dark_frames = self._add_dark_current_noise(counts, rngs['dark_cal'], science=False)

        # Stage 4: adding avalanche gain noise
        if 'avalanche_gain' in self.noise_terms:
            counts = self._add_avalanche_gain_noise(counts, rngs['gain_sci'])
            if dark_frames is not None:
                dark_frames = self._add_avalanche_gain_noise(dark_frames, rngs['gain_cal'])

        # Stage 5: adding read noise
        if 'read_noise' in self.noise_terms:
            counts = self._add_read_noise(counts, rngs['read_sci'])
            if dark_frames is not None:
                dark_frames = self._add_read_noise(dark_frames, rngs['read_cal'])

        # Computing a final master dark frame by averaging the dark frames
        self.master_dark_frame = dark_frames.mean(axis=0) if dark_frames is not None else np.zeros(counts.shape[1:])
        self.noisy_outputs = counts - self.master_dark_frame[np.newaxis]

        return self.noisy_outputs

    def include_jitter(self) -> List[str]:
        '''
        Include tip/tilt jitter noise in the noise model.

        Returns
        -------
        noise_terms : List[str]
            List of noise terms included in the noise model
        '''
        if 'jitter' not in self.noise_terms:
            self.noise_terms.append('jitter')

        return self.noise_terms

    def include_photon_noise(self) -> List[str]:
        '''
        Include photon noise in the noise model.

        Returns
        -------
        noise_terms : List[str]
            List of noise terms included in the noise model
        '''
        if 'photon' not in self.noise_terms:
            self.noise_terms.append('photon')

        return self.noise_terms

    def include_dark_current_noise(self) -> List[str]:
        '''
        Include dark current noise in the noise model.

        Returns
        -------
        noise_terms : List[str]
            List of noise terms included in the noise model
        '''
        if 'dark_current' not in self.noise_terms:
            self.noise_terms.append('dark_current')

        return self.noise_terms

    def include_avalanche_gain_noise(self) -> List[str]:
        '''
        Include avalanche gain noise in the noise model.

        Returns
        -------
        noise_terms : List[str]
            List of noise terms included in the noise model
        '''
        if 'avalanche_gain' not in self.noise_terms:
            self.noise_terms.append('avalanche_gain')

        return self.noise_terms

    def include_read_noise(self) -> List[str]:
        '''
        Include read noise in the noise model.

        Returns
        -------
        noise_terms : List[str]
            List of noise terms included in the noise model
        '''
        if 'read_noise' not in self.noise_terms:
            self.noise_terms.append('read_noise')

        return self.noise_terms

    def _jitter_cache_key(self, kind : str, inputs : dict) -> tuple[str, str]:
        '''
        Builds a hash of everything the jitter exposures depend on. Detector parameters (throughput,
        dark current, gain, read noise, ...) are deliberately excluded, since they act after the jitter stage.

        Parameters
        ----------
        kind : str
            Which jitter calculation is cached ('point' or 'image')
        inputs : dict
            The arrays describing the scene (positions and spectra, or images)

        Returns
        -------
        key : str
            SHA-1 hash identifying the jitter exposures
        description : str
            JSON string of the scalar parameters in the key (stored alongside the cached exposures on disk)
        '''
        L = self.lantern

        params = {
            'version': self._JITTER_CACHE_VERSION,
            'kind': kind,
            # Jitter parameters
            'DT': float(self.DT),
            'N_FRAMES_PER_EXP': int(self.N_FRAMES_PER_EXP),
            'N_EXP': int(self.N_EXP),
            'SIGMA_JITTER': float(self.SIGMA_JITTER),
            'TAU_JITTER': float(self.TAU_JITTER),
            'seed': int(self.seed),
            # Lantern parameters
            'N_DIM': int(L.N_DIM),
            'DIAMETER': float(L.DIAMETER),
            'FOCAL_RESOLUTION': float(L.FOCAL_RESOLUTION),
            'FOCAL_LENGTH': float(L.FOCAL_LENGTH),
            'N_CORE': float(L.N_CORE),
            'N_CLAD': float(L.N_CLAD),
            'R_CORE': float(L.R_CORE),
            'N_SPEC': int(L.N_SPEC),
            'WAV_MIDDLE': float(L.WAV_MIDDLE),
        }
        if kind == 'image':
            params['FOV'] = float(L.FOV)
            params['N_IMAGE'] = int(L.N_IMAGE)

        # Jitter sampling and non-common-path jitter. These are only added when they differ from the defaults (one
        # sample per frame, no non-common-path jitter), so the keys of runs cached before they existed stay valid.
        # The PSF camera parameters are not included: the camera only reads the cached track, it does not change it
        if self.N_JITTER_SUBSTEPS != 1:
            params['N_JITTER_SUBSTEPS'] = int(self.N_JITTER_SUBSTEPS)
        if self.SIGMA_NCP > 0:
            params['SIGMA_NCP'] = float(self.SIGMA_NCP)
            params['TAU_NCP'] = float(self.TAU_NCP)

        description = json.dumps(params, sort_keys=True)

        h = hashlib.sha1(description.encode())

        # The unitary matrix and the on-axis normalization fingerprint the device and the OTF, plus the scene arrays
        arrays = {'matrix': L.device.matrix, 'norm': self.norm, **inputs}
        for name in sorted(arrays):
            a = np.ascontiguousarray(arrays[name])
            h.update(f'{name}|{a.dtype.str}|{a.shape}'.encode())
            h.update(a.tobytes())

        return h.hexdigest(), description

    def _cached_jitter(self, kind : str, inputs : dict, compute : Callable[[], np.ndarray]) -> np.ndarray:
        '''
        Returns the jitter exposures from the cache (memory, then disk) if available, otherwise computes and stores them.
        The jitter tracks are cached alongside the exposures and restored on a cache hit, exactly as a fresh calculation
        would set them: `self.jittered_offsets` (seen by the lantern), `self.jitter_track` (common path, seen by the
        PSF camera) and `self.jitter_track_ncp` (non-common path, or None).

        Parameters
        ----------
        kind : str
            Which jitter calculation is cached ('point' or 'image')
        inputs : dict
            The arrays describing the scene (positions and spectra, or images)
        compute : Callable[[], np.ndarray]
            Function that computes the jitter exposures (N_EXP x N_SPEC x N_PORTS)

        Returns
        -------
        flux : np.ndarray
            Jittered exposures (N_EXP x N_SPEC x N_PORTS), a copy that is safe to modify
        '''
        if not self.use_jitter_cache:
            self.jitter_cache_hit = False
            return compute() # Also sets the jitter tracks

        key, description = self._jitter_cache_key(kind, inputs)
        self.jitter_cache_key = key

        # 1. Memory
        if key in self._JITTER_CACHE:
            flux, track, ncp = self._JITTER_CACHE[key]
            self._restore_jitter_tracks(track, ncp)
            self.jitter_cache_hit = True
            return flux.copy()

        # 2. Disk
        path = self.jitter_cache_dir / f'jitter_{key}.npz' if self.jitter_cache_dir is not None else None
        if path is not None and path.exists():
            with np.load(path, allow_pickle=False) as data:
                flux = data['flux']
                ncp = data['ncp'] if 'ncp' in data.files else None
                # Without non-common-path jitter, the total offsets are the common-path track
                track = data['track'] if 'track' in data.files else (data['offsets'] if 'offsets' in data.files else None)

            # Files cached before the offsets were stored: regenerate the tracks from the jitter RNG stream (the same
            # [seed, 0] stream used in the compute_*_with_noise methods) and re-save the file
            if track is None:
                self._generate_jitter_tracks(np.random.default_rng([self.seed, 0]))
                track, ncp = self.jitter_track, self.jitter_track_ncp
                self._save_jitter_cache_file(path, flux, track, ncp, description)

            self._JITTER_CACHE[key] = (flux, track, ncp)
            self._restore_jitter_tracks(track, ncp)
            self.jitter_cache_hit = True
            return flux.copy()

        # 3. Compute (which sets the jitter tracks) and store
        flux = compute()
        track = self.jitter_track.copy()
        ncp = None if self.jitter_track_ncp is None else self.jitter_track_ncp.copy()
        self._JITTER_CACHE[key] = (flux.copy(), track, ncp)
        if path is not None:
            self._save_jitter_cache_file(path, flux, track, ncp, description)
        self.jitter_cache_hit = False

        return flux

    def _restore_jitter_tracks(self, track : np.ndarray, ncp : Optional[np.ndarray]) -> None:
        '''
        Sets the jitter track attributes from cached arrays (as copies, so the cache cannot be modified through them),
        combining them exactly as `_generate_jitter_tracks` does, so the result is bit-identical to a fresh calculation.

        Parameters
        ----------
        track : np.ndarray
            Common-path jitter at every substep [mas] (N_SUBSTEPS x 2)
        ncp : np.ndarray or None
            Non-common-path jitter at every substep [mas] (N_SUBSTEPS x 2), or None if there is none
        '''
        self.jitter_track = track.copy()
        if ncp is None:
            self.jitter_track_ncp = None
            self.jittered_offsets = self.jitter_track
        else:
            self.jitter_track_ncp = ncp.copy()
            self.jittered_offsets = self.jitter_track + self.jitter_track_ncp

    @staticmethod
    def _save_jitter_cache_file(path : Path, flux : np.ndarray, track : np.ndarray, ncp : Optional[np.ndarray], description : str) -> None:
        '''
        Saves jitter exposures and tracks to an .npz cache file. Without non-common-path jitter the common-path track is
        saved as 'offsets' (the total jitter, as in earlier cache files); with it, 'track' and 'ncp' are saved separately.
        '''
        arrays = {'flux': flux, 'params': np.array(description)}
        if ncp is None:
            arrays['offsets'] = track
        else:
            arrays['track'] = track
            arrays['ncp'] = ncp
        np.savez(path, **arrays)

    @classmethod
    def clear_jitter_cache(cls, cache_dir : Optional[str] = None) -> None:
        '''
        Clears the in-memory jitter cache, and also deletes the cached files in `cache_dir` if given.

        Parameters
        ----------
        cache_dir : str or Path, optional
            Directory of on-disk jitter cache files to delete (default is None, which leaves the disk untouched)
        '''
        cls._JITTER_CACHE.clear()

        if cache_dir is not None:
            for f in Path(cache_dir).glob('jitter_*.npz'):
                f.unlink()

    @staticmethod
    def ou_track(n : int, dt : float, tau : float, sigma : float, rng : np.random.Generator) -> np.ndarray:
        '''
        Samples a 2D Ornstein-Uhlenbeck (AR(1)) process at a uniform time step, vectorized with `scipy.signal.lfilter`.
        Each axis is independent, starts from the stationary distribution N(0, sigma^2), and evolves as
        x[t] = alpha * x[t-1] + sqrt(1 - alpha^2) * sigma * z[t], with alpha = exp(-dt / tau).

        Parameters
        ----------
        n : int
            Number of samples
        dt : float
            Time step between samples [s]
        tau : float
            Correlation time of the process [s]
        sigma : float
            Stationary standard deviation per axis [mas]
        rng : np.random.Generator
            Random number generator for reproducibility

        Returns
        -------
        track : np.ndarray
            Array of offsets at each time step [mas] (n x 2)
        '''
        alpha = np.exp(-dt / tau)

        # Driving noise: the first sample is drawn from the stationary distribution, the rest are the AR(1) innovations
        z = rng.standard_normal((n, 2))
        w = np.sqrt(1 - alpha**2) * sigma * z
        w[0] = sigma * z[0]

        # y[t] = alpha * y[t-1] + w[t], with y[-1] = 0 so that y[0] = w[0]
        return lfilter([1.0], [1.0, -alpha], w, axis=0)

    def _generate_jitter_offsets(self, rng : np.random.Generator, n : Optional[int] = None, dt : Optional[float] = None) -> np.ndarray:
        '''
        Generates correlated common-path tip/tilt jitter offsets using an Ornstein-Uhlenbeck (AR(1)) process.

        Parameters
        ----------
        rng : np.random.Generator
            Random number generator for reproducibility
        n : int, optional
            Number of samples (default is N_SUBSTEPS, one per jitter substep)
        dt : float, optional
            Time step between samples [s] (default is DT_SUBSTEP)

        Returns
        -------
        offsets : np.ndarray
            Array of tip/tilt offsets for each sample [mas] (n x 2)
        '''
        n = self.N_SUBSTEPS if n is None else n
        dt = self.DT_SUBSTEP if dt is None else dt

        return self.ou_track(n, dt, self.TAU_JITTER, self.SIGMA_JITTER, rng)

    def _generate_jitter_tracks(self, rng : np.random.Generator) -> np.ndarray:
        '''
        Generates the jitter at every substep of the observation and stores its parts:
        - `self.jitter_track`: common-path jitter, seen by both the lantern and the PSF camera (N_SUBSTEPS x 2)
        - `self.jitter_track_ncp`: non-common-path jitter, seen by the lantern only (N_SUBSTEPS x 2), or None
        - `self.jittered_offsets`: total jitter seen by the lantern, the sum of the two (N_SUBSTEPS x 2)

        Parameters
        ----------
        rng : np.random.Generator
            Random number generator for the common-path jitter (the non-common-path jitter has its own [seed, 9] stream)

        Returns
        -------
        jittered_offsets : np.ndarray
            Total jitter seen by the lantern at every substep [mas] (N_SUBSTEPS x 2)
        '''
        # Common-path jitter on the substep grid
        self.jitter_track = self._generate_jitter_offsets(rng)

        # Non-common-path jitter: an independent OU process on the same grid, added to the lantern only
        if self.SIGMA_NCP > 0:
            rng_ncp = np.random.default_rng([self.seed, 9])
            self.jitter_track_ncp = self.ou_track(self.N_SUBSTEPS, self.DT_SUBSTEP, self.TAU_NCP, self.SIGMA_NCP, rng_ncp)
            self.jittered_offsets = self.jitter_track + self.jitter_track_ncp
        else:
            self.jitter_track_ncp = None
            self.jittered_offsets = self.jitter_track

        return self.jittered_offsets

    def _lantern_windows(self) -> list:
        '''
        Sample windows for the lantern exposures: every exposure contains exactly N_SUBSTEPS_PER_EXP substeps, so each
        substep has the same weight.

        Returns
        -------
        windows : list of (int, int, np.ndarray)
            For each exposure, the first and last + 1 sample index and the normalized weights of those samples
        '''
        w = np.full(self.N_SUBSTEPS_PER_EXP, 1 / self.N_SUBSTEPS_PER_EXP)
        return [(i * self.N_SUBSTEPS_PER_EXP, (i + 1) * self.N_SUBSTEPS_PER_EXP, w) for i in range(self.N_EXP)]

    @staticmethod
    def _rebin(values : np.ndarray, sample_edges : np.ndarray, window_edges : np.ndarray) -> np.ndarray:
        '''
        Time-weighted average of a piecewise-constant signal over new time windows. Sample k holds the value values[k]
        from sample_edges[k] to sample_edges[k+1]; a sample that straddles a window edge contributes to each window
        in proportion to its overlap (the "fractional multipliers" used to match PSF camera frames to lantern frames).

        It works by integrating the signal over time, reading the integral off at every window edge (linear
        interpolation is exact here because the integral of a piecewise-constant signal is piecewise linear), and
        dividing the difference across each window by the window's length.

        Parameters
        ----------
        values : np.ndarray
            Value of each sample (N_SAMPLES x N_DIM)
        sample_edges : np.ndarray
            Start/end time of every sample [s] (N_SAMPLES + 1)
        window_edges : np.ndarray
            Start/end time of every window [s] (N_WINDOWS + 1), within the span of sample_edges

        Returns
        -------
        rebinned : np.ndarray
            Time-averaged value over each window (N_WINDOWS x N_DIM)
        '''
        # Integral of the signal from the first sample edge up to every sample edge (N_SAMPLES + 1 x N_DIM)
        integral = np.concatenate([np.zeros((1, values.shape[1])), np.cumsum(values * np.diff(sample_edges)[:, np.newaxis], axis=0)])

        # Integral up to every window edge (N_WINDOWS + 1 x N_DIM)
        integral_windows = np.stack([np.interp(window_edges, sample_edges, integral[:, a]) for a in range(values.shape[1])], axis=1)

        # Average over each window
        return np.diff(integral_windows, axis=0) / np.diff(window_edges)[:, np.newaxis]

    @staticmethod
    def _overlap_windows(sample_edges : np.ndarray, window_edges : np.ndarray) -> list:
        '''
        For each window, finds the samples that overlap it and weights each by the length of the overlap, normalized
        so the weights in a window sum to 1. Samples straddling a window edge get a fractional weight in both windows.

        Parameters
        ----------
        sample_edges : np.ndarray
            Start/end time of every sample [s] (N_SAMPLES + 1)
        window_edges : np.ndarray
            Start/end time of every window [s] (N_WINDOWS + 1)

        Returns
        -------
        windows : list of (int, int, np.ndarray)
            For each window, the first and last + 1 sample index and the normalized weights of those samples
        '''
        windows = []
        for start, end in zip(window_edges[:-1], window_edges[1:]):
            # Samples that can overlap [start, end)
            j0 = max(np.searchsorted(sample_edges, start, side='right') - 1, 0)
            j1 = min(np.searchsorted(sample_edges, end, side='left'), len(sample_edges) - 1)

            # Length of the overlap of each sample with the window
            overlap = np.minimum(sample_edges[j0+1:j1+1], end) - np.maximum(sample_edges[j0:j1], start)

            # Dropping slivers created by floating-point rounding when edges coincide
            keep = overlap > 1e-9 * (end - start)
            idx = np.arange(j0, j1)[keep]
            weights = overlap[keep]

            windows.append((idx[0], idx[-1] + 1, weights / weights.sum()))

        return windows

    def measure_psf_offsets(self) -> np.ndarray:
        '''
        Simulates the simultaneous PSF camera measuring the jitter. The camera sees only the common-path jitter.
        Run `compute_point_with_noise` or `compute_image_with_noise` with jitter included first, so the jitter track exists.

        Sets
        ----
        psf_offsets_true : np.ndarray
            True centroid of each camera frame, the time-average of the common-path jitter over the frame [mas] (N_FRAMES_PSF x 2)
        psf_offsets_measured : np.ndarray
            Measured centroid of each camera frame, including the centroid error [mas] (N_FRAMES_PSF x 2)
        measured_offsets_frames : np.ndarray
            Measured centroids summed into each lantern frame with fractional multipliers [mas] (N_FRAMES x 2)

        Returns
        -------
        psf_offsets_measured : np.ndarray
            Measured centroid of each camera frame [mas] (N_FRAMES_PSF x 2)
        '''
        if not self.calibrate_jitter:
            raise ValueError('The PSF camera has not been set up. Please provide DT_PSF when initializing the PhotonicLanternNoise class.')
        if getattr(self, 'jitter_track', None) is None:
            raise ValueError('No jitter track yet. Run `compute_point_with_noise` or `compute_image_with_noise` with jitter included first.')

        # Separate RNG stream for the camera's measurement error, so it does not change any other noise term
        rng = np.random.default_rng([self.seed, 8])

        # Step 1: the centroid of an image integrated over a frame is the time-average of the PSF position over that
        # frame, so average the common-path track over each camera frame (substeps straddling a frame edge are split)
        self.psf_offsets_true = self._rebin(self.jitter_track, self.EDGES_SUBSTEPS, self.EDGES_PSF)

        # Step 2: centroid error, drawn independently for every frame. It scales as 1/sqrt(photons), so the (possibly
        # shorter) last frame gets a proportionally larger error
        frame_fraction = np.diff(self.EDGES_PSF) / self.DT_PSF
        sigma = self.SIGMA_CENTROID_PSF / np.sqrt(frame_fraction)
        self.psf_offsets_measured = self.psf_offsets_true + sigma[:, np.newaxis] * rng.standard_normal(self.psf_offsets_true.shape)

        # Step 3: sum the camera frames into the lantern frames with fractional multipliers, to match the lantern time stamps
        self.measured_offsets_frames = self._rebin(self.psf_offsets_measured, self.EDGES_PSF, self.EDGES_FRAMES)

        return self.psf_offsets_measured

    def jitter_calibration(self, images : Optional[np.ndarray] = None, positions : Optional[np.ndarray] = None, spectra : Optional[np.ndarray] = None) -> np.ndarray:
        '''
        Estimates the jitter contribution to each exposure from the simultaneous PSF camera. The scene is passed
        through the lantern with each exposure's jitter rebuilt from the measured camera centroids, and compared
        with the static (jitter-free) outputs. Subtracting the result from the noisy outputs removes the jitter:
            corrected = noisy_outputs - jitter_calibration(...)

        Pass the same scene as in the `compute_*_with_noise` call: either `images`, or `positions` and `spectra`. Using
        the true scene makes this a best-case (oracle) correction; with real data the scene would come from a fit.

        Parameters
        ----------
        images : np.ndarray, optional
            Array of images over the wavelength range (N_SPEC x N_IMAGE x N_IMAGE)
        positions : np.ndarray, optional
            Array of positions [mas] (N_BODIES x 2)
        spectra : np.ndarray, optional
            Array of spectra over the wavelength range (N_BODIES x N_SPEC)

        Returns
        -------
        jitter_noise : np.ndarray
            Estimated jitter contribution to each exposure in counts (N_EXP x N_SPEC x N_PORTS)
        '''
        if not self.calibrate_jitter:
            raise ValueError('Jitter calibration has not been set up. Please provide DT_PSF when initializing the PhotonicLanternNoise class.')

        # Step 1: simulate the camera's measurements of the jitter
        self.measure_psf_offsets()

        # Step 2: weights of the camera frames in each exposure, by their overlap in time (fractional for frames
        # straddling an exposure edge). Each measured centroid stands for the PSF position during its camera frame
        windows = self._overlap_windows(self.EDGES_PSF, self.EDGES_EXP)

        # Step 3: lantern outputs with the measured jitter
        if images is not None:
            flux = self._jittered_exposures_images(images, self.psf_offsets_measured, windows)
            static = self.lantern.compute_image(images) / self.norm[:, np.newaxis]
        elif positions is not None and spectra is not None:
            flux = self._jittered_exposures_points(positions, spectra, self.psf_offsets_measured, windows)
            static = self.lantern.compute_point(positions, spectra) / self.norm[:, np.newaxis]
        else:
            raise ValueError('Pass either `images`, or `positions` and `spectra`.')

        # Step 4: convert to counts, and take the difference from the static outputs as the jitter contribution
        self.calibration_counts = flux * self.flux_to_counts[np.newaxis, :, np.newaxis] # (N_EXP x N_SPEC x N_PORTS)
        static_counts = static * self.flux_to_counts[:, np.newaxis] # (N_SPEC x N_PORTS)
        self.jitter_noise_estimate = self.calibration_counts - static_counts[np.newaxis]

        return self.jitter_noise_estimate

    def _add_jitter_noise(self, positions : np.ndarray, spectra : np.ndarray, rng : np.random.Generator) -> np.ndarray:
        '''
        Generates correlated tip/tilt jitter noise using an Ornstein-Uhlenbeck process, for point sources.

        Parameters
        ----------
        positions : np.ndarray
            Array of positions [mas] (N_BODIES x 2)
        spectra : np.ndarray
            Array of spectra over the same wavelength range [arbitrary units] (N_BODIES x N_SPEC)
        rng : np.random.Generator
            Random number generator for reproducibility

        Returns
        -------
        jittered_exposures : np.ndarray
            Array of shape (N_EXP, N_SPEC, N_PORTS) containing the jittered exposures
        '''
        if 'jitter' not in self.noise_terms:
            raise ValueError('Jitter noise has not been included in the noise model. Please call `include_jitter` method first.')

        # Generating the jitter at every substep (N_SUBSTEPS, 2)
        self._generate_jitter_tracks(rng)

        # Each exposure averages over all of its substeps with equal weights
        return self._jittered_exposures_points(positions, spectra, self.jittered_offsets, self._lantern_windows())

    def _add_jitter_noise_for_images(self, images : np.ndarray, rng : np.random.Generator) -> np.ndarray:
        '''
        Generates correlated tip/tilt jitter noise using an Ornstein-Uhlenbeck process, for images.

        Parameters
        ----------
        images : np.ndarray
            Array of images over the same wavelength range (N_SPEC x N_IMAGE x N_IMAGE)
        rng : np.random.Generator
            Random number generator for reproducibility

        Returns
        -------
        jittered_exposures : np.ndarray
            Array of shape (N_EXP, N_SPEC, N_PORTS) containing the jittered exposures
        '''
        if 'jitter' not in self.noise_terms:
            raise ValueError('Jitter noise has not been included in the noise model. Please call `include_jitter` method first.')

        # Generating the jitter at every substep (N_SUBSTEPS, 2)
        self._generate_jitter_tracks(rng)

        # Each exposure averages over all of its substeps with equal weights
        return self._jittered_exposures_images(images, self.jittered_offsets, self._lantern_windows())

    def _jittered_exposures_points(self, positions : np.ndarray, spectra : np.ndarray, samples : np.ndarray, windows : list) -> np.ndarray:
        '''
        Lantern outputs of point sources, with each exposure averaged over a weighted set of jitter offsets.

        A tip/tilt offset d moves a point source from x to x + d, which multiplies its mutual intensity
        J(u, v) = exp(-2 pi i (u x + v y)) by exp(-2 pi i (u dx + v dy)). Averaging over the samples of an exposure
        therefore multiplies every source's J by the same jitter kernel
            K(u, v) = sum_t w_t exp(-2 pi i (u dx_t + v dy_t)),
        which is separable in u and v, so it is a single matrix product. Each exposure then needs only one projection
        onto the OTF, however many samples it contains.

        Parameters
        ----------
        positions : np.ndarray
            Array of positions [mas] (N_BODIES x 2)
        spectra : np.ndarray
            Array of spectra over the same wavelength range (N_BODIES x N_SPEC)
        samples : np.ndarray
            Jitter offsets [mas] (N_SAMPLES x 2)
        windows : list of (int, int, np.ndarray)
            For each exposure, the first and last + 1 sample index and the normalized sample weights

        Returns
        -------
        jittered_exposures : np.ndarray
            Normalized outputs for each exposure (N_EXP x N_SPEC x N_PORTS)
        '''
        L = self.lantern

        # Spatial frequencies of the mutual-intensity grid [1/rad]. The grid is stored with u varying fastest, so
        # an array indexed [v, u] flattens to the same order
        u_1d, v_1d = L.scene.egrid_uv.separated_coords

        # Mutual intensity of each source at its static position (N_PIXELS x N_BODIES)
        J0 = np.stack([L.scene.J_point(x * L.MAS_TO_RAD, y * L.MAS_TO_RAD) for x, y in positions], axis=1)

        jittered_exposures = np.zeros((len(windows), L.N_SPEC, L.N_PORTS))

        for i, (i0, i1, w) in enumerate(tqdm(windows)):
            # Offsets in this exposure, in radians
            d = samples[i0:i1] * L.MAS_TO_RAD

            # Jitter kernel in the uv plane, from the separable phase ramps (N_PIXELS,)
            Ex = np.exp(-2j * np.pi * np.outer(d[:, 0], u_1d)) # (N_SAMPLES_EXP x N_U)
            Ey = np.exp(-2j * np.pi * np.outer(d[:, 1], v_1d)) # (N_SAMPLES_EXP x N_V)
            K = ((Ey.T * w) @ Ex).ravel()

            # Projecting the jittered mutual intensities onto the OTF (N_PORTS x N_PORTS x N_BODIES)
            projected = np.tensordot(L.otf.full_ccpupils, J0 * K[:, np.newaxis], axes=([2], [0]))

            # Weighting each source by its spectrum and summing (N_PORTS x N_PORTS x N_SPEC)
            combined = projected @ spectra

            # Passing through the lantern at every wavelength
            jittered_exposures[i] = L.device.calculate_outputs(combined.transpose(2, 0, 1))

        # Normalizing the outputs by the total light coming through the photonic lantern
        jittered_exposures /= self.norm[np.newaxis, :, np.newaxis]

        return jittered_exposures

    def _jittered_exposures_images(self, images : np.ndarray, samples : np.ndarray, windows : list) -> np.ndarray:
        '''
        Lantern outputs of an image cube, with each exposure averaged over a weighted set of jitter offsets.

        Shifting an image by d multiplies its Fourier transform by exp(-2 pi i (fx dx + fy dy)), so averaging over the
        samples of an exposure convolves the image with the jitter kernel, whose transform is
            K(fx, fy) = sum_t w_t exp(-2 pi i (fx dx_t + fy dy_t)).

        Parameters
        ----------
        images : np.ndarray
            Array of images over the same wavelength range (N_SPEC x N_IMAGE x N_IMAGE)
        samples : np.ndarray
            Jitter offsets [mas] (N_SAMPLES x 2)
        windows : list of (int, int, np.ndarray)
            For each exposure, the first and last + 1 sample index and the normalized sample weights

        Returns
        -------
        jittered_exposures : np.ndarray
            Normalized outputs for each exposure (N_EXP x N_SPEC x N_PORTS)
        '''
        L = self.lantern

        # Zero-padding so that light shifted off one edge is lost rather than wrapping around to the other edge. The
        # padding is 5 sigma of the total jitter, or the largest offset in the track if that is bigger, so no shift can wrap
        sigma_total = np.sqrt(self.SIGMA_JITTER**2 + self.SIGMA_NCP**2)
        pad = int(np.ceil(max(5 * sigma_total, np.max(np.abs(samples))) / L.RESOLUTION))
        images = np.pad(images, ((0, 0), (pad, pad), (pad, pad)))
        N_IMAGE_PADDED = L.N_IMAGE + 2*pad

        # Fourier frequencies of the padded grid [1/mas] (the grid is square, so the same for rows and columns)
        f = np.fft.fftfreq(N_IMAGE_PADDED, d=L.RESOLUTION)

        # Fourier transform of the images, computed once
        images_ft = np.fft.fft2(images)

        jittered_exposures = np.zeros((len(windows), L.N_SPEC, L.N_PORTS))

        for i, (i0, i1, w) in enumerate(tqdm(windows)):
            # Offsets in this exposure [mas]
            d = samples[i0:i1]

            # Separable phase ramps along x (columns) and y (rows)
            Ex = np.exp(-2j * np.pi * np.outer(d[:, 0], f)) # (N_SAMPLES_EXP x N_IMAGE_PADDED)
            Ey = np.exp(-2j * np.pi * np.outer(d[:, 1], f)) # (N_SAMPLES_EXP x N_IMAGE_PADDED)

            # Weighted average of the shifts: the transform of the jitter kernel (N_IMAGE_PADDED x N_IMAGE_PADDED)
            kernel = (Ey.T * w) @ Ex

            # Convolving with the kernel, then cropping the padding (N_SPEC x N_IMAGE x N_IMAGE)
            jittered_images = np.fft.ifft2(images_ft * kernel).real[:, pad:pad+L.N_IMAGE, pad:pad+L.N_IMAGE]

            # Passing the jittered images through the lantern
            jittered_exposures[i] = L.compute_image(jittered_images)

        # Normalizing the outputs by the total light coming through the photonic lantern
        jittered_exposures /= self.norm[np.newaxis, :, np.newaxis]

        return jittered_exposures

    def _add_photon_noise(self, expected_counts : np.ndarray, rng : np.random.Generator) -> np.ndarray:
        '''
        Adds photon noise to the outputs of the photonic lantern.

        Parameters
        ----------
        expected_counts : np.ndarray
            Array of expected photon counts from the photonic lantern output (N_EXP x N_SPEC x N_PORTS)
        rng : np.random.Generator
            Random number generator for reproducibility

        Returns
        -------
        photon_noise : np.ndarray
            Array of counts with photon noise added (N_EXP x N_SPEC x N_PORTS)
        '''
        if 'photon' not in self.noise_terms:
            raise ValueError('Photon noise has not been included in the noise model. Please call `include_photon_noise` method first.')

        # Poisson noise for all exposures, ports, and wavelengths
        photon_noise = rng.poisson(expected_counts) # [number of photons], (N_EXP x N_SPEC x N_PORTS)

        return photon_noise

    def _add_dark_current_noise(self, expected_counts : np.ndarray, rng : np.random.Generator, science : bool = True) -> np.ndarray:
        '''
        Adds dark current noise to the outputs of the photonic lantern.

        Parameters
        ----------
        expected_counts : np.ndarray
            Array of expected photon counts from the photonic lantern output (N_EXP x N_SPEC x N_PORTS)
        rng : np.random.Generator
            Random number generator for reproducibility
        science : bool, optional
            Whether the dark current noise is for science exposures (True) or calibration exposures (False)

        Returns
        -------
        dark_current : np.ndarray
            Array of counts with dark current noise added (N_EXP x N_SPEC x N_PORTS)
        '''
        if 'dark_current' not in self.noise_terms:
            raise ValueError('Dark current noise has not been included in the noise model. Please call `include_dark_current_noise` method first.')

        # Poisson noise for all exposures, ports, and wavelengths
        if science:
            dark_current = expected_counts + rng.poisson(self.DARK_EXPECTED, size=expected_counts.shape) # [number of electrons], (N_EXP x N_SPEC x N_PORTS)
        else:
            dark_current = rng.poisson(self.DARK_EXPECTED, size=(self.N_DARK_FRAMES,) + expected_counts.shape[1:]) # [number of electrons], (N_EXP x N_SPEC x N_PORTS)

        return dark_current

    def _add_avalanche_gain_noise(self, counts : np.ndarray, rng : np.random.Generator) -> np.ndarray:
        '''
        Adds avalanche gain noise to the outputs of the photonic lantern.

        Parameters
        ----------
        counts : np.ndarray
            Array of electron counts from the photonic lantern output (N_EXP x N_SPEC x N_PORTS)
        rng : np.random.Generator
            Random number generator for reproducibility

        Returns
        -------
        avalanche_gain : np.ndarray
            Array of counts with avalanche gain noise added (N_EXP x N_SPEC x N_PORTS)
        '''
        if 'avalanche_gain' not in self.noise_terms:
            raise ValueError('Avalanche gain noise has not been included in the noise model. Please call `include_avalanche_gain_noise` method first.')

        if self.EXCESS_NOISE <= 1:
            return counts.astype(float)  # No avalanche gain noise if excess noise factor is <= 1

        # Applying avalanche gain noise to all exposures, ports, and wavelengths
        avalanche_gain = rng.gamma(counts / (self.EXCESS_NOISE - 1), self.EXCESS_NOISE - 1)

        return avalanche_gain

    def _add_read_noise(self, counts : np.ndarray, rng : np.random.Generator) -> np.ndarray:
        '''
        Adds read noise to the outputs of the photonic lantern.

        Parameters
        ----------
        counts : np.ndarray
            Array of electron counts from the photonic lantern output (N_EXP x N_SPEC x N_PORTS)
        rng : np.random.Generator
            Random number generator for reproducibility

        Returns
        -------
        read_noise : np.ndarray
            Array of counts with read noise added (N_EXP x N_SPEC x N_PORTS)
        '''
        if 'read_noise' not in self.noise_terms:
            raise ValueError('Read noise has not been included in the noise model. Please call `include_read_noise` method first.')

        # Applying read noise to all exposures, ports, and wavelengths
        read_noise = counts + rng.normal(0.0, self.READ_NOISE * np.sqrt(self.N_PIXELS * self.N_READS), size=counts.shape)

        return read_noise

    def predict_noise(self, expected_counts : np.ndarray = None) -> dict:
        '''
        Predicts the variance across exposures of the dark-subtracted outputs, broken down by noise term.

        Parameters
        ----------
        expected_counts : np.ndarray, optional
            Expected counts per exposure (N_EXP x N_SPEC x N_PORTS). Defaults to the array stored by the
            last call to `compute_point_with_noise`.

        Returns
        -------
        prediction : dict
            Each entry is an array of shape (N_SPEC x N_PORTS) in [counts^2] (except 'mean', in [counts]):
            'mean', 'jitter', 'shot', 'gain', 'read', 'total', and 'master_dark' (the variance of the fixed
            master-dark offset, which is NOT part of the scatter between exposures)
        '''
        if expected_counts is None:
            if not hasattr(self, 'expected_counts'):
                raise ValueError('Run `compute_point_with_noise` or `compute_imagewith` first, or pass `expected_counts`.')
            expected_counts = self.expected_counts

        terms = self.noise_terms
        N_mean = expected_counts.mean(axis=0) # (N_SPEC x N_PORTS), mean expected signal [counts]
        zeros = np.zeros_like(N_mean)

        # Stage 1: jitter, the scatter of the expected counts between exposures
        var_jitter = expected_counts.var(axis=0, ddof=1) if 'jitter' in terms else zeros

        # Stages 2 + 3: Poisson shot noise from photons and dark current
        var_shot = zeros.copy()
        electrons = N_mean.copy() # mean electrons entering the avalanche stage
        if 'photon' in terms:
            var_shot += N_mean
        if 'dark_current' in terms:
            var_shot += self.DARK_EXPECTED
            electrons += self.DARK_EXPECTED

        # Stage 4: APD excess noise, extra variance (F - 1) per electron entering the gain stage
        var_gain = (self.EXCESS_NOISE - 1) * electrons if 'avalanche_gain' in terms else zeros

        # Stage 5: read noise, added after the gain, so not multiplied by F
        var_read_value = self.N_PIXELS * self.N_READS * self.READ_NOISE**2
        var_read = np.full_like(N_mean, var_read_value) if 'read_noise' in terms else zeros

        total = var_jitter + var_shot + var_gain + var_read

        # Master dark: dark frames go through Poisson -> gain -> read, then are averaged over N_DARK_FRAMES
        if 'dark_current' in terms:
            F = self.EXCESS_NOISE if 'avalanche_gain' in terms else 1.0
            R = var_read_value if 'read_noise' in terms else 0.0
            var_master_dark = np.full_like(N_mean, (F * self.DARK_EXPECTED + R) / self.N_DARK_FRAMES)
        else:
            var_master_dark = zeros

        return {'mean': N_mean, 'jitter': var_jitter, 'shot': var_shot, 'gain': var_gain,
                'read': var_read, 'total': total, 'master_dark': var_master_dark}