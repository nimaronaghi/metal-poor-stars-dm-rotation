"""Halo integrals and a xenon recoil-rate proxy from particle velocities.

The spin-independent differential rate is proportional to F^2(E_R) eta(v_min),
with the halo integral

    eta(v_min) = < Theta(|u| - v_min) / |u| >,     u = v_DM - v_obs,

averaged over dark-matter particles (velocities in the Galactic rest frame,
v_obs the observer's velocity). Normalisations (local density, cross section,
detector exposure) cancel in the *fractional* rate errors used here.
"""

from __future__ import annotations

import numpy as np

C_KMS = 299792.458
M_NUCLEON_GEV = 0.9315  # atomic mass unit in GeV


def eta_from_samples(u: np.ndarray, vmin: np.ndarray, weights: np.ndarray | None = None) -> np.ndarray:
    """Halo integral (s/km) on a grid of v_min from observer-frame velocities ``u``.

    Particles at exactly zero speed contribute an infinite 1/|u| and are rejected.
    """
    u = np.asarray(u, float)
    if u.ndim != 2 or u.shape[1] != 3 or not np.all(np.isfinite(u)):
        raise ValueError("eta_from_samples needs finite velocities of shape (n, 3)")
    speed = np.linalg.norm(u, axis=1)
    w = np.ones(len(speed)) if weights is None else np.asarray(weights, float)
    if w.shape != speed.shape or not np.all(np.isfinite(w)) or np.any(w < 0):
        raise ValueError("weights must be finite, non-negative and one per sample")
    if len(speed) == 0 or w.sum() <= 0:
        raise ValueError("eta_from_samples needs at least one sample with positive weight")
    if np.any(speed <= 0):
        raise ValueError("samples at zero speed in the observer frame make 1/|u| infinite")
    order = np.argsort(speed)
    s = speed[order]
    inv = w[order] / s
    tail = np.concatenate((np.cumsum(inv[::-1])[::-1], [0.0]))  # sum over speeds >= s_i
    idx = np.searchsorted(s, vmin, side="left")
    return tail[idx] / w.sum()


def shm_eta(vmin: np.ndarray, v0: float = 220.0, vesc: float = 544.0, vobs: float = 232.0) -> np.ndarray:
    """Analytic Standard Halo Model halo integral (truncated Maxwellian, Galactic frame).

    Valid for 0 < vobs <= vesc (the regime of any Earth-bound experiment).
    """
    from scipy.special import erf

    if not 0 < vobs <= vesc:
        raise ValueError("shm_eta requires 0 < vobs <= vesc")

    x = np.asarray(vmin, float) / v0
    y = vobs / v0
    z = vesc / v0
    nesc = erf(z) - 2 * z * np.exp(-z * z) / np.sqrt(np.pi)
    out = np.zeros_like(x)
    a = x < z - y
    b = (x >= z - y) & (x < z + y)
    out[a] = (erf(x[a] + y) - erf(x[a] - y) - 4 * y * np.exp(-z * z) / np.sqrt(np.pi)) / (2 * nesc * v0 * y)
    out[b] = (erf(z) - erf(x[b] - y) - 2 * (z + y - x[b]) * np.exp(-z * z) / np.sqrt(np.pi)) / (2 * nesc * v0 * y)
    return out


def helm_form_factor_sq(e_r_kev: np.ndarray, a_mass: float = 131.0) -> np.ndarray:
    """Helm form factor squared (Lewin & Smith 1996 parameters)."""
    q = np.sqrt(2 * a_mass * M_NUCLEON_GEV * 1e6 * np.asarray(e_r_kev, float))  # keV
    hbarc_fm = 197.327e3  # keV fm
    qr = q / hbarc_fm  # 1/fm
    s = 0.9
    c = 1.23 * a_mass ** (1 / 3) - 0.60
    rn = np.sqrt(c**2 + 7 / 3 * np.pi**2 * 0.52**2 - 5 * s**2)
    x = qr * rn
    j1 = np.where(x > 1e-8, (np.sin(x) - x * np.cos(x)) / np.maximum(x, 1e-8) ** 2, x / 3.0)
    f = 3 * j1 / np.maximum(x, 1e-8) * np.exp(-((qr * s) ** 2) / 2)
    f = np.where(x > 1e-8, f, 1.0)
    return f**2


def vmin_of_er(e_r_kev: np.ndarray, m_chi_gev: float, a_mass: float = 131.0) -> np.ndarray:
    """Minimum DM speed (km/s) to produce a recoil of energy E_R (elastic scattering)."""
    m_n = a_mass * M_NUCLEON_GEV
    mu = m_chi_gev * m_n / (m_chi_gev + m_n)
    return np.sqrt(m_n * np.asarray(e_r_kev, float) * 1e-6 / (2 * mu**2)) * C_KMS


def rate_proxy(
    eta_grid_v: np.ndarray,
    eta_grid: np.ndarray,
    m_chi_gev: float,
    e_lo: float = 5.0,
    e_hi: float = 40.0,
    a_mass: float = 131.0,
) -> float:
    """Integrated SI rate (arbitrary units) over [e_lo, e_hi] keV for a xenon-like target."""
    e = np.linspace(e_lo, e_hi, 400)
    vm = vmin_of_er(e, m_chi_gev, a_mass)
    eta = np.interp(vm, eta_grid_v, eta_grid, right=0.0)
    m_n = a_mass * M_NUCLEON_GEV
    mu = m_chi_gev * m_n / (m_chi_gev + m_n)
    return float(np.trapezoid(helm_form_factor_sq(e, a_mass) * eta, e) / (m_chi_gev * mu**2))
