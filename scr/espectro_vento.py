#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import get_window, detrend
from scipy.stats import chi2
from scipy.fftpack import fft
#################################### FUNCION 1
def espectro_vento_empirico(freq, spec_name, u, z, Iu=0.1):
    """
    == Function for computing theoretical wind spectra ==
    Computes different empirical/theoretical spectra depending on `spec_name`.

    Available models:
    - 'NPD'   : NPD (Norwegian Petroleum Directorate), also known as Frøya model.
                Andersen and Løvseth (1992, 2006).
    - 'ochi'  : Ochi and Shin spectrum.
    - 'API'   : API (American Petroleum Institute) - API_RP_2SK.
    - 'Kaimal': Kaimal spectrum for longitudinal wind turbulence.
    - 'Harris': Harris spectrum.
    - 'Hrovat_API'   : Hrovat API spectrum (bridge engineering).
    - 'Hrovat_Froya' : Hrovat Frøya spectrum (bridge engineering).

    Parameters
    ----------
    freq : array_like        Frequency vector (Hz).
    spec_name : str
        Spectrum name ('NPD', 'ochi', 'API', 'Kaimal', 'Harris', 'Hrovat_API', 'Hrovat_Froya').
    u : float        Mean wind speed (1h average, m/s).
    z : float        Measurement height (m).
    Iu : float, optional
        Turbulence intensity (σ_u / U), default=0.1.
        Used in Kaimal/Harris/Hrovat models to scale variance.
    Returns
    -------
    spec : ndarray        One-sided spectral density S(f) in (m/s)^2/Hz.
    References
    ----------
    - DNV-RP-C205-2014
    - API_RP_2SK
    - Kaimal et al. (1972)
    - Harris (1971)
    - Hrovat et al. (1988)
    """
    freq = np.asarray(freq)
    spec = None

    if spec_name == 'NPD':
        u0 = u
        z_ref = 10.0
        u_ref = 10.0
        n = 0.468
        fn = 172.0 * freq * (z / z_ref) ** (2.0 / 3.0) * (u0 / u_ref) ** (-0.75)
        spec = 320.0 * ((u0 / u_ref) ** 2 * (z / z_ref) ** 0.45) / (1.0 + fn ** n) ** (5.0 / (3 * n))

    elif spec_name == 'ochi':
        umean = u
        z_ref = 10.0
        u10 = umean / (1 + 0.137 * np.log(z / z_ref))  # wind speed at 10 m
        ka = 0.4  # von Karman constant
        z0 = 0.001  # roughness length (m)
        ustar = (u * ka) / np.log(z / z0)  # friction velocity
        fstar = freq * z / u10  # non-dimensional frequency
        spec_star = np.zeros_like(freq)
        k1 = np.where((fstar >= 0) & (fstar <= 0.003))
        spec_star[k1] = 583 * fstar[k1]
        k2 = np.where((fstar > 0.003) & (fstar <= 0.1))
        spec_star[k2] = (420 * fstar[k2] ** 0.7) / ((1 + fstar[k2] ** 0.35) ** 11.5)
        k3 = np.where(fstar > 0.1)
        spec_star[k3] = (838 * fstar[k3]) / ((1 + fstar[k3] ** 0.35) ** 11.5)
        spec = np.zeros_like(freq)
        k4 = np.where(freq > 0)
        spec[k4] = (spec_star[k4] * (ustar ** 2)) / freq[k4]

    elif spec_name == 'API':
        u1hr = u
        zs = 20.0  # surface layer depth (m)
        alpha = 0.025
        if z <= zs:            I = 0.15 * (z / zs) ** (-0.125)
        else:            I = 0.15 * (z / zs) ** (-0.275)
        sigma = I * u1hr
        freq_p = (alpha / z) * u1hr
        spec = (sigma ** 2) / (freq_p * (1 + 1.5 * freq / freq_p) ** (5 / 3))

    elif spec_name == 'Kaimal':
        sigma_u = Iu * u
        n = freq * z / u
        # Kaimal spectrum (longitudinal component, Kansas experiment)
        spec = (4 * sigma_u**2 * n) / ((1 + 6 * n) ** (5/3)) / freq

    elif spec_name == 'Harris':
        sigma_u = Iu * u
        # Harris spectrum (alternative formulation, using reference frequency fn)
        # fn often taken as fn = 0.1 * u / z (integral timescale scaling)
        fn = 0.1 * u / z
        spec = (4 * sigma_u**2 * (freq / fn)) / ((1 + (freq / fn)**2) ** (4/3)) / freq

    elif spec_name == 'Hrovat_API':
        sigma_u = Iu * u
        n = freq * z / u
        spec = (20.4 * sigma_u**2 * (z / u)) / ((1 + 9.6 * n) ** (5/3))

    elif spec_name == 'Hrovat_Froya':
        sigma_u = Iu * u
        n = freq * z / u
        spec = (18.3 * sigma_u**2 * (z / u)) / ((1 + 9.6 * n) ** (5/3))

    else:
        raise ValueError(f"Spectrum '{spec_name}' not implemented.")
    return spec

#################################### FUNCION 2
def analise_espectral(x, dt=1.0, ndf=2, window="rectangular"):
    """
    Energy spectral density analysis (PSD) and amplitude spectrum from a uniformly sampled time series.
    Unified version from MATLAB functions.
    Parameters
    ----------
    x : array_like        Time series (e.g. wind speed).
    dt : float, optional        Sampling interval (seconds). Default = 1.0
    ndf : int, optional        Degrees of freedom for smoothing (default=2).
    window : str, optional        Window type: 'rectangular', 'hanning', 'hamming', 'kaiser'.
    Returns
    -------
    freq : ndarray        Frequency vector (Hz).
    psd : ndarray        Power spectral density (same units as x^2 / Hz).
    amp : ndarray        Amplitude spectrum (same units as x).
    low_ci : ndarray        Lower 95% confidence interval for PSD.
    up_ci : ndarray        Upper 95% confidence interval for PSD.
    """
    x = np.asarray(x)
    if x.ndim != 1:
        raise ValueError("Input series x must be one-dimensional")
    if np.any(np.isnan(x)):
        raise ValueError("Input series contains NaN values")

    n = len(x)
    n21 = n // 2 + 1  # one-sided length
    # Detrend (linear fit removed)
    xd = x - np.polyval(np.polyfit(np.arange(n), x, 1), np.arange(n))
    # Window selection
    if window == "rectangular":
        w = np.ones(n)
        Xk = fft(xd * w)
    elif window == "hanning":
        w = np.hanning(n)
        Xk = np.sqrt(8/3) * fft(xd * w)
    elif window == "hamming":
        w = np.hamming(n)
        Xk = 1.5863 * fft(xd * w)
    elif window == "kaiser":
        w = np.kaiser(n, beta=14)  # beta fixed as in MATLAB code
        Xk = fft(xd * w)
    else:
        raise ValueError("Unknown window type. Use 'rectangular', 'hanning', 'hamming', or 'kaiser'.")

    # Bilateral power spectrum
    pxx = dt * np.abs(Xk)**2 / n
    # One-sided spectrum
    pxx[1:n21] = 2 * pxx[1:n21]
    pxx = pxx[:n21]
    # Smoothing if ndf > 2
    if ndf > 2:
        m = ndf // 2
        rmean = np.ones(m) / m
        aux = np.concatenate([
            pxx[1:m//2][::-1],  # mirrored start
            [pxx[1]],
            pxx[1:n21],
            pxx[n21-m:n21-1][::-1]  # mirrored end
        ])
        smooth = np.convolve(aux, rmean, mode="valid")
        psd = np.concatenate([[pxx[0]], smooth[:n21-1]])
    else:
        psd = pxx
    # Amplitude spectrum
    amp = np.sqrt(2 * psd / (n * dt))
    # Frequency vector
    df = 1 / (n * dt)
    fc = 1 / (2 * dt)
    freq = np.linspace(0, fc, n21)
    # 95% confidence interval
    alpha = 0.05
    chi2_up = chi2.ppf(1 - alpha / 2, ndf)
    chi2_down = chi2.ppf(alpha / 2, ndf)
    up_ci = ndf * psd / chi2_up
    low_ci = ndf * psd / chi2_down
    return freq, psd, amp, low_ci, up_ci
