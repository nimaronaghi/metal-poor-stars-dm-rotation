"""Tests of the halo integral, the SHM formula, the form factor and v_min."""

import numpy as np
import pytest

from dmtracers.halo_integral import eta_from_samples, helm_form_factor_sq, rate_proxy, shm_eta, vmin_of_er


def _shm_samples(n=400_000, v0=220.0, vesc=544.0, seed=0):
    rng = np.random.default_rng(seed)
    v = rng.normal(0.0, v0 / np.sqrt(2.0), (n, 3))
    return v[np.linalg.norm(v, axis=1) < vesc]


def test_monte_carlo_eta_matches_analytic_shm():
    v_obs = np.array([0.0, 232.0, 0.0])
    vmin = np.arange(0.0, 600.0, 25.0)  # beyond ~600 km/s the Monte Carlo is shot-noise limited
    mc = eta_from_samples(_shm_samples() - v_obs, vmin)
    an = shm_eta(vmin, v0=220.0, vesc=544.0, vobs=232.0)
    assert np.allclose(mc, an, rtol=0.02)
    assert shm_eta(np.array([544.0 + 232.0 + 1.0]), vobs=232.0)[0] == 0.0  # nothing above v_esc + v_obs


def test_eta_is_non_increasing_and_normalised():
    u = np.random.default_rng(1).normal(0, 200, (10_000, 3))
    vmin = np.linspace(0, 900, 91)
    e = eta_from_samples(u, vmin)
    assert np.all(np.diff(e) <= 1e-15)
    assert e[0] == pytest.approx(np.mean(1.0 / np.linalg.norm(u, axis=1)))


def test_weights_equal_to_duplication():
    rng = np.random.default_rng(2)
    u = rng.normal(0, 150, (500, 3))
    w = rng.integers(1, 4, 500)
    vmin = np.linspace(0, 600, 31)
    assert np.allclose(eta_from_samples(u, vmin, w), eta_from_samples(np.repeat(u, w, axis=0), vmin))


def test_helm_form_factor_limits():
    assert helm_form_factor_sq(np.array([1e-6]))[0] == pytest.approx(1.0, abs=1e-6)
    f = helm_form_factor_sq(np.array([10.0, 30.0, 60.0]))
    assert np.all(np.diff(f) < 0) and np.all(f > 0)


def test_vmin_kinematics():
    # Elastic scattering: v_min = sqrt(m_N E_R / (2 mu^2)); for m_chi = m_N, mu = m_N / 2.
    m_n = 131 * 0.9315
    v = vmin_of_er(np.array([10.0]), m_chi_gev=m_n)[0]
    expected = np.sqrt(m_n * 10e-6 / (2 * (m_n / 2) ** 2)) * 299792.458
    assert v == pytest.approx(expected, rel=1e-12)


def test_rate_response_to_observer_speed_depends_on_mass():
    # A faster observer populates the high-v_min tail (light DM gains) but lowers <1/u> at
    # small v_min (heavy DM loses): the standard behaviour behind annual-modulation phase flips.
    vmin = np.arange(0.0, 805.0, 5.0)
    slow = shm_eta(vmin, vobs=200.0)
    fast = shm_eta(vmin, vobs=260.0)
    light = rate_proxy(vmin, fast, 10.0) / rate_proxy(vmin, slow, 10.0)
    heavy = rate_proxy(vmin, fast, 1000.0) / rate_proxy(vmin, slow, 1000.0)
    assert light > 1.5 and 0.8 < heavy < 1.0
