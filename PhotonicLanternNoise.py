# Importing the necessary modules
from typing import Callable, List, Optional
import hashlib
import json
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

    N_PIXELS_PSF : float, optional
        The number of pixels in the PSF camera (default is None, in which case the PSF camera is not simulated)
    DT_PSF : float, optional
        Time per frame of the PSF camera [s] (default is None, in which case the PSF camera is not simulated)
    FOV_PSF : float, optional
        Field of view of the PSF camera [mas] (default is None, in which case the PSF camera is not simulated)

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
    # {key: (flux (N_EXP x N_SPEC x N_PORTS), offsets (N_FRAMES x 2))}
    _JITTER_CACHE = {}

    # Bump this whenever the jitter algorithm changes, so stale cached results are not reused
    # (v2: OU process generated with scipy.signal.lfilter, which draws the random numbers in a different order)
    _JITTER_CACHE_VERSION = 2

    def __init__(self, lantern : PhotonicLanternDevice, DT : float, N_FRAMES_PER_EXP : int, N_EXP : int,
                 SIGMA_JITTER : float, TAU_JITTER : float,
                 WAV_RANGE : np.ndarray, THROUGHPUT : float, flux_units : u.Unit = u.erg / u.s / u.cm**2 / u.um,
                 N_PIXELS_PSF : int = None, DT_PSF : float = None, FOV_PSF : float = None,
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
        # Computing total exposure time per exposure
        self.T_EXP = self.N_FRAMES_PER_EXP * self.DT * u.s # [s]
        self.TIMES_FRAMES = np.arange(0, self.T_EXP.value, self.DT) # [s], times of each frame in the exposure

        self.SIGMA_JITTER = SIGMA_JITTER
        self.TAU_JITTER = TAU_JITTER

        self.WAV_RANGE = WAV_RANGE
        self.THROUGHPUT = THROUGHPUT
        self.flux_units = flux_units

        self.N_PIXELS_PSF = N_PIXELS_PSF
        self.DT_PSF = DT_PSF
        self.FOV_PSF = FOV_PSF
        self.calibrate_jitter = False

        if self.N_PIXELS_PSF is not None and self.DT_PSF is not None and self.FOV_PSF is not None:
            self.calibrate_jitter = True

            self.N_EXP_PSF = self.N_EXP # [frames], number of exposures for PSF simulation same as the observation
            self.N_FRAMES_PER_EXP_PSF = int(self.T_EXP.value / self.DT_PSF) # [frames], number of frames per exposure for PSF simulation
            self.N_FRAMES_PSF = self.N_FRAMES_PER_EXP_PSF * self.N_EXP_PSF # [frames], total number of frames for PSF simulation
            self.TIMES_FRAMES_PSF = np.arange(0, self.T_EXP.value, self.DT_PSF) # [s], times of each frame in the PSF exposure

            self.N_EXP_SUBSTEP = self.N_EXP # [frames], number of exposures for substep simulation same as the observation
            self.DT_SUBSTEP = np.min(self.DT, self.DT_PSF)/10 # [s], substep time for jitter simulation (10x smaller than the smallest frame time)
            self.N_FRAMES_PER_EXP_SUBSTEP = int(self.T_EXP.value / self.DT_SUBSTEP) # [frames], number of substep frames per exposure
            self.N_FRAMES_SUBSTEP = self.N_FRAMES_PER_EXP_SUBSTEP * self.N_EXP_SUBSTEP # [frames], total number of frames for substep simulation
            self.TIMES_FRAMES_SUBSTEP = np.arange(0, self.T_EXP.value, self.DT_SUBSTEP) # [s], times of each substep frame in the exposure
            
            print('Calibrating jitter using PSF camera simulation with passed parameters.')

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
        The jitter offsets are cached alongside the exposures, and restored to `self.jittered_offsets` on a cache hit.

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
            return compute() # Also sets self.jittered_offsets

        key, description = self._jitter_cache_key(kind, inputs)
        self.jitter_cache_key = key

        # 1. Memory
        if key in self._JITTER_CACHE:
            flux, offsets = self._JITTER_CACHE[key]
            self.jittered_offsets = offsets.copy()
            self.jitter_cache_hit = True
            return flux.copy()

        # 2. Disk
        path = self.jitter_cache_dir / f'jitter_{key}.npz' if self.jitter_cache_dir is not None else None
        if path is not None and path.exists():
            with np.load(path, allow_pickle=False) as data:
                flux = data['flux']
                offsets = data['offsets'] if 'offsets' in data.files else None

            # Files cached before offsets were stored: regenerate the offsets from the jitter RNG stream
            # (the same [seed, 0] stream used in the compute_*_with_noise methods) and re-save the file
            if offsets is None:
                offsets = self._generate_jitter_offsets(np.random.default_rng([self.seed, 0]))
                np.savez(path, flux=flux, offsets=offsets, params=np.array(description))

            self._JITTER_CACHE[key] = (flux, offsets)
            self.jittered_offsets = offsets.copy()
            self.jitter_cache_hit = True
            return flux.copy()

        # 3. Compute (which sets self.jittered_offsets) and store
        flux = compute()
        offsets = self.jittered_offsets.copy()
        self._JITTER_CACHE[key] = (flux.copy(), offsets)
        if path is not None:
            np.savez(path, flux=flux, offsets=offsets, params=np.array(description))
        self.jitter_cache_hit = False

        return flux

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
        Generates correlated tip/tilt jitter offsets using an Ornstein-Uhlenbeck (AR(1)) process.

        Parameters
        ----------
        rng : np.random.Generator
            Random number generator for reproducibility
        n : int, optional
            Number of samples (default is N_FRAMES, one per photonic lantern frame)
        dt : float, optional
            Time step between samples [s] (default is DT, the photonic lantern frame time)

        Returns
        -------
        offsets : np.ndarray
            Array of tip/tilt offsets for each sample [mas] (n x 2)
        '''
        n = self.N_FRAMES if n is None else n
        dt = self.DT if dt is None else dt

        return self.ou_track(n, dt, self.TAU_JITTER, self.SIGMA_JITTER, rng)

    def jitter_calibration(self) -> np.ndarray:
        '''
        Calculates the contributions to jitter using a PSF camera.

        Parameters
        ----------

        Returns
        -------
        jitter_noise : np.ndarray
            Array of jitter noise contributions for each exposure (N_EXP, N_SPEC, N_PORTS)
        '''
        if not self.calibrate_jitter:
            raise ValueError('Jitter calibration has not been set up. Please provide PSF camera parameters (N_PIXELS_PSF, DT_PSF, FOV_PSF) when initializing the PhotonicLanternNoise class.')

        
        

    def _add_jitter_noise(self, positions : np.ndarray, spectra : np.ndarray, rng : np.random.Generator) -> np.ndarray:
        '''
        Generates correlated tip/tilt jitter noise using an Ornstein-Uhlenbeck process.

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
            Array of shape (N_EXP, N_SPEC, N_PORTS) containing the jittered exposures for each exposure and frame
        '''
        if 'jitter' not in self.noise_terms:
            raise ValueError('Jitter noise has not been included in the noise model. Please call `include_jitter` method first.')

        # Generating the jitter offsets for each frame (N_FRAMES, 2)
        self.jittered_offsets = self._generate_jitter_offsets(rng)

        # Offsetting the poisitions of the body to create the jittered positions for each frame in the exposure
        jitter = positions[np.newaxis, :, :] + self.jittered_offsets[:, np.newaxis, :] # (N_FRAMES, N_BODIES, 2)

        # Calculating the photonic lantern outputs for each frame in the exposure with the jittered positions
        jittered_exposures = np.zeros((self.N_EXP, self.lantern.N_SPEC, self.lantern.N_PORTS)) # (N_FRAMES, N_SPEC, N_PORTS)

        # Creating the spectra for each frame in the exposure
        frame_spectra = np.tile(spectra, (self.N_FRAMES_PER_EXP, 1)) / self.N_FRAMES_PER_EXP

        # Iterating through each exposure
        for i in tqdm(range(self.N_EXP)):
            # Extracting the positions for each frame in this exposure
            jittered_positions = jitter[i*self.N_FRAMES_PER_EXP : (i+1)*self.N_FRAMES_PER_EXP]
            jittered_positions = jittered_positions.reshape(-1, 2)

            # Calculating the jittered exposure outputs
            jittered_exposures[i] = self.lantern.compute_point(jittered_positions, frame_spectra)

        # Normalizing the outputs by the total light coming through the photonic lantern
        jittered_exposures /= self.norm[np.newaxis, :, np.newaxis]

        return jittered_exposures

    def _add_jitter_noise_for_images(self, images : np.ndarray, rng : np.random.Generator) -> np.ndarray:
        '''
        Generates correlated tip/tilt jitter noise using an Ornstein-Uhlenbeck process.

        Parameters
        ----------
        images : np.ndarray
            Array of images over the same wavelength range (N_SPEC x N_IMAGE x N_IMAGE)
        rng : np.random.Generator
            Random number generator for reproducibility

        Returns
        -------
        jittered_exposures : np.ndarray
            Array of shape (N_EXP, N_SPEC, N_PORTS) containing the jittered exposures for each exposure and frame
        '''
        if 'jitter' not in self.noise_terms:
            raise ValueError('Jitter noise has not been included in the noise model. Please call `include_jitter` method first.')

        # Generating the jitter offsets for each frame (N_FRAMES, 2)
        if self.calibrate_jitter:
            # Using the substep jitter offsets for the PSF camera simulation
            substep_offsets = self._generate_jitter_offsets(rng, n=self.N_FRAMES_SUBSTEP, dt=self.DT_SUBSTEP)

            # Averaging the substep offsets to get the jitter offsets for the photonic lantern frames
            self.jittered_offsets = np.zeros((self.N_FRAMES, 2))
            for i in range(self.N_EXP):
                for j in range(self.N_FRAMES_PER_EXP):
                    substep_start = i*self.N_FRAMES_PER_EXP_SUBSTEP + j*(self.N_FRAMES_PER_EXP_SUBSTEP // self.N_FRAMES_PER_EXP)
                    substep_end = substep_start + (self.N_FRAMES_PER_EXP_SUBSTEP // self.N_FRAMES_PER_EXP)
                    self.jittered_offsets[i*self.N_FRAMES_PER_EXP + j] = substep_offsets[substep_start:substep_end].mean(axis=0)
        else:
            self.jittered_offsets = self._generate_jitter_offsets(rng)

        # Introducing padding
        pad = int(np.ceil(5 * self.SIGMA_JITTER / self.lantern.RESOLUTION)) # 5-sigma padding
        images = np.pad(images, ((0, 0), (pad, pad), (pad, pad)))

        # New number of pixels after padding
        N_IMAGE_PADDED = self.lantern.N_IMAGE + 2*pad

        # Computing the Fourier frequency grid
        f = np.fft.fftfreq(N_IMAGE_PADDED, d=self.lantern.RESOLUTION) # Rows

        # Computing the Fourier transform of the images
        images_ft = np.fft.fft2(images)

        # Calculating the photonic lantern outputs for each frame in the exposure with the jittered positions
        jittered_exposures = np.zeros((self.N_EXP, self.lantern.N_SPEC, self.lantern.N_PORTS)) # (N_FRAMES, N_SPEC, N_PORTS)

        # Iterating through each exposure
        for i in tqdm(range(self.N_EXP)):
            # Extracting the positions for each frame in this exposure
            jittered_offsets = self.jittered_offsets[i*self.N_FRAMES_PER_EXP : (i+1)*self.N_FRAMES_PER_EXP]
            jittered_offsets = jittered_offsets.reshape(-1, 2)

            # Defining the Fourier transform of the jittered images
            Ex = np.exp(-2j * np.pi * np.outer(jittered_offsets[:, 0], f)) # (N_FRAMES_PER_EXP x N_IMAGE)
            Ey = np.exp(-2j * np.pi * np.outer(jittered_offsets[:, 1], f)) # (N_FRAMES_PER_EXP x N_IMAGE)

            # Creating the kernel for the convolution
            kernel = Ey.T @ Ex / len(jittered_offsets) # (N_IMAGE x N_IMAGE)

            # Convolving the images with the kernel in Fourier space
            jittered_images_ft = images_ft * kernel

            # Inverse Fourier transform to get the jittered images
            jittered_images = np.fft.ifft2(jittered_images_ft).real[:, pad:pad+self.lantern.N_IMAGE, pad:pad+self.lantern.N_IMAGE] # (N_SPEC x N_IMAGE x N_IMAGE)

            # Calculating the jittered exposure outputs
            jittered_exposures[i] = self.lantern.compute_image(jittered_images)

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