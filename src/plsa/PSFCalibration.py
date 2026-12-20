# Importing the necessary modules
from typing import Optional

import numpy as np

import astropy.units as u
import astropy.constants as c

class PSFCalibration:
    '''
    Simultaneous PSF camera used to measure the tip/tilt jitter while the photonic lantern observes, so the jitter can
    be calibrated out of the lantern outputs. The camera takes its light from a separate path to the lantern, so it
    sees the common-path jitter but not the non-common-path jitter.

    The camera is simulated at the level of centroids: the true centroid of each camera frame is the time-average of
    the common-path jitter over the frame, and the measured centroid adds a Gaussian centroid error. The camera runs
    continuously with its own integration time, which does not need to divide the lantern's.

    Create the camera, then pass it to `PhotonicLanternNoise` through its `psf_calibration` argument. The noise class
    calls `attach` to set up the camera's time grid for the observation, and `measure` to simulate its measurements.

    Parameters
    ----------
    DT_PSF : float
        Integration time of one PSF camera frame [s]

    THROUGHPUT_PSF : float, optional
        End-to-end throughput of the PSF camera's light path, including the detector's quantum efficiency
        [dimensionless] (default is None)
    WAV_RANGE_PSF : np.ndarray, optional
        Wavelengths sampling the PSF camera's bandpass [nm] (N_WAV_PSF,), at least two (default is None)
    spectra : np.ndarray, optional
        Spectra of the sources seen by the camera over WAV_RANGE_PSF, in `flux_units` (N_WAV_PSF,) or
        (N_BODIES x N_WAV_PSF). All sources are summed (default is None)
    flux_units : astropy.units.Unit, optional
        Units of the spectra (default is erg/s/cm^2/um, the same as PhotonicLanternNoise)
    WAV_PSF : float, optional
        Central wavelength of the PSF camera, which sets the width of the PSF core [nm] (default is None, which uses
        the middle of WAV_RANGE_PSF if given, otherwise the lantern's WAV_MIDDLE)
    STREHL_PSF : float, optional
        Strehl ratio at the PSF camera wavelength (default is 1)
    SIGMA_CENTROID_PSF : float, optional
        Centroid error of one full PSF camera frame [mas]. Overrides the value computed from the photon rate
        (default is None; if neither this nor THROUGHPUT_PSF, WAV_RANGE_PSF and spectra are given, the camera
        measures the jitter perfectly)

    SIGMA_NCP : float, optional
        RMS per axis of the non-common-path jitter, which the lantern sees but the PSF camera does not [mas]
        (default is 0)
    TAU_NCP : float, optional
        Correlation time of the non-common-path jitter [s] (default is None, which uses the noise model's TAU_JITTER)

    N_PIXELS_PSF : int, optional
        Number of pixels across the PSF camera. With FOV_PSF it sets the pixel scale used for the read-noise part of
        the centroid error (the camera is simulated at the level of centroids, not images) (default is None)
    FOV_PSF : float, optional
        Field of view of the PSF camera [mas] (default is None)

    READ_NOISE_PSF : float, optional
        Read noise of the camera [e- rms/pixel/read]. It enters through the centroid error (see `centroid_error`),
        and needs N_PIXELS_PSF and FOV_PSF for the pixel scale (default is 0.1)
    '''

    def __init__(self, DT_PSF : float,
                 THROUGHPUT_PSF : Optional[float] = None, WAV_RANGE_PSF : Optional[np.ndarray] = None,
                 spectra : Optional[np.ndarray] = None, flux_units : u.Unit = u.erg / u.s / u.cm**2 / u.um,
                 WAV_PSF : Optional[float] = None, STREHL_PSF : float = 1.0,
                 SIGMA_CENTROID_PSF : Optional[float] = None,
                 SIGMA_NCP : float = 0.0, TAU_NCP : Optional[float] = None,
                 N_PIXELS_PSF : Optional[int] = None, FOV_PSF : Optional[float] = None,
                 READ_NOISE_PSF : Optional[float] = 0.1):
        
        # Camera timing
        self.DT_PSF = DT_PSF

        # Light reaching the camera. The photon rate also needs the telescope's aperture, so it is computed in `attach`
        self.THROUGHPUT_PSF = THROUGHPUT_PSF
        self.WAV_RANGE_PSF = None if WAV_RANGE_PSF is None else np.asarray(WAV_RANGE_PSF, dtype=float)
        self.spectra = None if spectra is None else np.atleast_2d(np.asarray(spectra, dtype=float)) # (N_BODIES x N_WAV_PSF)
        self.flux_units = flux_units

        # The photon rate needs all three of throughput, wavelengths and spectra
        given = [x is not None for x in (THROUGHPUT_PSF, WAV_RANGE_PSF, spectra)]
        if any(given) and not all(given):
            raise ValueError('To compute the photon rate, pass all of THROUGHPUT_PSF, WAV_RANGE_PSF and spectra.')
        if all(given):
            if self.WAV_RANGE_PSF.ndim != 1 or len(self.WAV_RANGE_PSF) < 2:
                raise ValueError('WAV_RANGE_PSF must be a 1D array of at least two wavelengths.')
            if self.spectra.shape[-1] != len(self.WAV_RANGE_PSF):
                raise ValueError(f'The spectra have {self.spectra.shape[-1]} wavelengths, but WAV_RANGE_PSF has {len(self.WAV_RANGE_PSF)}.')

        # Centroiding parameters. WAV_PSF and the centroid error need the lantern, so the defaults that depend on
        # it are filled in by `attach`
        self.WAV_PSF = WAV_PSF
        self.STREHL_PSF = STREHL_PSF
        self.SIGMA_CENTROID_PSF_INPUT = SIGMA_CENTROID_PSF
        self.SIGMA_CENTROID_PSF = SIGMA_CENTROID_PSF
        self.PHOTON_RATE_PSF = None

        # Non-common-path jitter (TAU_NCP defaults to the noise model's TAU_JITTER, filled in by `attach`)
        self.SIGMA_NCP = SIGMA_NCP
        self.TAU_NCP_INPUT = TAU_NCP
        self.TAU_NCP = TAU_NCP

        # Detector geometry, which sets the pixel scale for the read-noise part of the centroid error
        self.N_PIXELS_PSF = N_PIXELS_PSF
        self.FOV_PSF = FOV_PSF
        self.RESOLUTION_PSF = None if N_PIXELS_PSF is None or FOV_PSF is None else FOV_PSF / (N_PIXELS_PSF - 1) # [mas/pixel]

        # Detector read noise, which enters through the centroid error
        self.READ_NOISE_PSF = READ_NOISE_PSF

        # Whether `attach` has set up the time grid for an observation
        self.attached = False

    def attach(self, T_OBS : float, DIAMETER : float, WAV_MIDDLE : float, MAS_TO_RAD : float, TAU_JITTER : float) -> None:
        '''
        Sets up the camera for an observation: its frame edges on the observation's clock, the centroid error, and the
        defaults that depend on the telescope and the jitter. Called by `PhotonicLanternNoise` when the camera is
        passed to it. Attaching the camera to another noise model recomputes all of these.

        Parameters
        ----------
        T_OBS : float
            Total length of the observation [s], with t = 0 at the start of the first exposure
        DIAMETER : float
            Diameter of the telescope aperture [m]
        WAV_MIDDLE : float
            Middle wavelength of the photonic lantern [nm], the default camera wavelength
        MAS_TO_RAD : float
            Conversion from milliarcseconds to radians [rad/mas]
        TAU_JITTER : float
            Correlation time of the common-path jitter [s], the default for TAU_NCP
        '''
        self.T_OBS = T_OBS

        # Defaults that depend on the lantern and the jitter. The camera's wavelength defaults to the middle of its
        # bandpass if one is given, otherwise to the lantern's
        if self.WAV_PSF is not None:
            self.WAV_PSF_USED = self.WAV_PSF # [nm]
        elif self.WAV_RANGE_PSF is not None:
            self.WAV_PSF_USED = 0.5 * (self.WAV_RANGE_PSF.min() + self.WAV_RANGE_PSF.max()) # [nm]
        else:
            self.WAV_PSF_USED = WAV_MIDDLE # [nm]
        self.TAU_NCP = TAU_JITTER if self.TAU_NCP_INPUT is None else self.TAU_NCP_INPUT # [s]

        # Number of camera frames needed to cover the observation. The camera runs continuously and is not
        # synchronized with the lantern, so its frames straddle lantern frame and exposure boundaries
        ratio = T_OBS / self.DT_PSF
        self.N_FRAMES_PSF = int(round(ratio)) if np.isclose(ratio, round(ratio), rtol=0, atol=1e-6) else int(np.ceil(ratio))

        # Camera frame edges on the observation's clock, built from integer indices to avoid floating-point drift.
        # The last frame is cut short at the end of the observation if DT_PSF does not divide T_OBS
        self.EDGES_PSF = np.minimum(np.arange(self.N_FRAMES_PSF + 1) * self.DT_PSF, T_OBS) # [s] (N_FRAMES_PSF + 1)
        self.TIMES_FRAMES_PSF = self.EDGES_PSF[:-1] # [s], start time of every camera frame (N_FRAMES_PSF)

        # Width of the PSF core: sigma_PSF = 0.42 lambda / D, the Gaussian that best fits the core of the Airy pattern
        self.SIGMA_PSF = 0.42 * self.WAV_PSF_USED * 1e-9 / DIAMETER / MAS_TO_RAD # [mas]

        # Photon rate at the camera, if its throughput, bandpass and spectra were given
        if self.spectra is not None:
            self.PHOTON_RATE_PSF = self.photon_rate(DIAMETER) # [photons/s]

        # Centroid error of one full camera frame
        self.SIGMA_CENTROID_PHOTON_PSF = 0.0 # [mas], photon-noise part
        self.SIGMA_CENTROID_READ_PSF = 0.0 # [mas], read-noise part
        if self.SIGMA_CENTROID_PSF_INPUT is not None:
            self.SIGMA_CENTROID_PSF = self.SIGMA_CENTROID_PSF_INPUT
        elif self.PHOTON_RATE_PSF is not None:
            self.N_PHOTONS_PSF = self.PHOTON_RATE_PSF * self.DT_PSF # photons per camera frame
            self.SIGMA_CENTROID_PHOTON_PSF, self.SIGMA_CENTROID_READ_PSF = self.centroid_error(self.N_PHOTONS_PSF)
            self.SIGMA_CENTROID_PSF = np.hypot(self.SIGMA_CENTROID_PHOTON_PSF, self.SIGMA_CENTROID_READ_PSF) # [mas]
        else:
            self.SIGMA_CENTROID_PSF = 0.0 # perfect centroiding

        self.attached = True

    def photon_rate(self, DIAMETER : float) -> float:
        '''
        Number of photons per second detected by the camera, computed the same way as `flux_to_counts` in
        PhotonicLanternNoise, but per second rather than per exposure, and summed over the sources and the
        wavelengths of WAV_RANGE_PSF:

            rate = sum over sources and wavelengths of F_lambda * d_lambda * A * THROUGHPUT_PSF / (h c / lambda)

        Parameters
        ----------
        DIAMETER : float
            Diameter of the telescope aperture [m]

        Returns
        -------
        photon_rate : float
            Photons per second detected by the camera [photons/s]
        '''
        if self.spectra is None:
            raise ValueError('Pass THROUGHPUT_PSF, WAV_RANGE_PSF and spectra to compute the photon rate.')

        wav = self.WAV_RANGE_PSF * u.nm # [nm], wavelengths across the camera's bandpass
        dlam = np.gradient(wav) # [nm], width of each wavelength channel
        area = np.pi * (DIAMETER * u.m / 2)**2 # [m^2], area of the telescope aperture
        E_PHOTON = (c.h * c.c / wav).to(u.erg) # [erg], energy of a photon at each wavelength

        # Photons per second per unit flux in each wavelength channel [photons/s per flux unit] (N_WAV_PSF,)
        flux_to_rate = (self.flux_units * dlam * area * self.THROUGHPUT_PSF / E_PHOTON).to(1 / u.s).value

        # Weighting by the spectra and summing over the sources and the wavelengths
        return float(np.sum(self.spectra * flux_to_rate[np.newaxis, :]))

    def centroid_error(self, N_PHOTONS : float) -> tuple:
        '''
        Centroid error of one camera frame, per axis, split into its photon-noise and read-noise parts. For a
        Gaussian PSF of width sigma_PSF on pixels of size p, read noise acts like a uniform background of variance
        R^2 per pixel, and the Cramer-Rao bound (e.g. Mendez et al. 2013, PASP 125, 580) gives

            sigma_eps^2 = sigma_PSF^2 / N  +  8 pi sigma_PSF^4 R^2 / (p^2 N^2),

        with N = S * N_PHOTONS the photons in the diffraction-limited core (only those carry useful position
        information). The read-noise term falls as 1/N^2, so it only matters for faint stars or noisy detectors.
        It is zero if the pixel scale (N_PIXELS_PSF and FOV_PSF) or READ_NOISE_PSF is not given.

        Parameters
        ----------
        N_PHOTONS : float
            Photons detected in one camera frame

        Returns
        -------
        sigma_photon : float
            Photon-noise part of the centroid error [mas]
        sigma_read : float
            Read-noise part of the centroid error [mas]
        '''
        N = self.STREHL_PSF * N_PHOTONS # photons in the PSF core

        sigma_photon = self.SIGMA_PSF / np.sqrt(N) # [mas]

        if self.READ_NOISE_PSF is None or self.RESOLUTION_PSF is None:
            sigma_read = 0.0
        else:
            sigma_read = np.sqrt(8 * np.pi) * self.SIGMA_PSF**2 * self.READ_NOISE_PSF / (self.RESOLUTION_PSF * N) # [mas]

        return sigma_photon, sigma_read

    def measure(self, jitter_track : np.ndarray, edges_substeps : np.ndarray, edges_frames : np.ndarray,
                rng : np.random.Generator) -> np.ndarray:
        '''
        Simulates the camera measuring the common-path jitter.

        Parameters
        ----------
        jitter_track : np.ndarray
            Common-path jitter at every substep of the observation [mas] (N_SUBSTEPS x 2)
        edges_substeps : np.ndarray
            Start/end time of every substep [s] (N_SUBSTEPS + 1)
        edges_frames : np.ndarray
            Start/end time of every photonic lantern frame [s] (N_FRAMES + 1)
        rng : np.random.Generator
            Random number generator for the centroid error

        Sets
        ----
        offsets_true : np.ndarray
            True centroid of each camera frame, the time-average of the jitter over the frame [mas] (N_FRAMES_PSF x 2)
        offsets_measured : np.ndarray
            Measured centroid of each camera frame, including the centroid error [mas] (N_FRAMES_PSF x 2)
        offsets_frames : np.ndarray
            Measured centroids summed into each lantern frame with fractional multipliers [mas] (N_FRAMES x 2)

        Returns
        -------
        offsets_measured : np.ndarray
            Measured centroid of each camera frame [mas] (N_FRAMES_PSF x 2)
        '''
        if not self.attached:
            raise ValueError('The PSF camera is not attached to an observation. Pass it to PhotonicLanternNoise through `psf_calibration`.')

        # Step 1: the centroid of an image integrated over a frame is the time-average of the PSF position over that
        # frame, so average the jitter over each camera frame (substeps straddling a frame edge are split)
        self.offsets_true = self.rebin(jitter_track, edges_substeps, self.EDGES_PSF)

        # Step 2: centroid error, drawn independently for every frame. It scales as 1/sqrt(photons), so the (possibly
        # shorter) last frame gets a proportionally larger error
        frame_fraction = np.diff(self.EDGES_PSF) / self.DT_PSF
        sigma = self.SIGMA_CENTROID_PSF / np.sqrt(frame_fraction)
        self.offsets_measured = self.offsets_true + sigma[:, np.newaxis] * rng.standard_normal(self.offsets_true.shape)

        # Step 3: sum the camera frames into the lantern frames with fractional multipliers, to match the lantern time stamps
        self.offsets_frames = self.rebin(self.offsets_measured, self.EDGES_PSF, edges_frames)

        return self.offsets_measured

    def exposure_windows(self, edges_exp : np.ndarray) -> list:
        '''
        Weights of the camera frames in each exposure, by their overlap in time. Frames straddling an exposure edge
        get a fractional weight in both exposures.

        Parameters
        ----------
        edges_exp : np.ndarray
            Start/end time of every exposure [s] (N_EXP + 1)

        Returns
        -------
        windows : list of (int, int, np.ndarray)
            For each exposure, the first and last + 1 camera frame index and the normalized weights of those frames
        '''
        if not self.attached:
            raise ValueError('The PSF camera is not attached to an observation. Pass it to PhotonicLanternNoise through `psf_calibration`.')

        return self.overlap_windows(self.EDGES_PSF, edges_exp)

    def summary(self) -> str:
        '''
        One-line description of the camera setup.
        '''
        if not self.attached:
            return f'PSF camera with {self.DT_PSF*1e3:.2f} ms frames (not attached to an observation)'

        rate = '' if self.PHOTON_RATE_PSF is None else f'{self.PHOTON_RATE_PSF:.2e} photons/s, '
        # Photon/read breakdown, only when the centroid error was computed rather than passed in
        parts = (f' (photon {self.SIGMA_CENTROID_PHOTON_PSF:.3f}, read {self.SIGMA_CENTROID_READ_PSF:.3f})'
                 if self.SIGMA_CENTROID_PHOTON_PSF > 0 else '')
        return (f'PSF camera: {self.N_FRAMES_PSF} frames of {self.DT_PSF*1e3:.2f} ms at {self.WAV_PSF_USED:.1f} nm, {rate}'
                f'centroid error {self.SIGMA_CENTROID_PSF:.3f} mas per frame{parts}, '
                f'non-common-path jitter {self.SIGMA_NCP:.2f} mas')

    @staticmethod
    def rebin(values : np.ndarray, sample_edges : np.ndarray, window_edges : np.ndarray) -> np.ndarray:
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
    def overlap_windows(sample_edges : np.ndarray, window_edges : np.ndarray) -> list:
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
