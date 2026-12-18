"""Invalid inputs must fail loudly instead of returning a number."""

import numpy as np
import pytest

from dmtracers import models as M
from dmtracers.frames import _orthonormal_basis
from dmtracers.halo_integral import eta_from_samples, shm_eta
from dmtracers.validation import cv_residual_intervals, grouped_bootstrap

VMIN = np.array([0.0, 100.0, 300.0])
U = np.array([[100.0, 0.0, 0.0], [0.0, 200.0, 0.0], [0.0, 0.0, 300.0]])


@pytest.mark.parametrize(
    "u, w",
    [
        (np.empty((0, 3)), None),  # no samples
        (U, np.zeros(3)),  # zero total weight
        (U, np.array([-1.0, 1.0, 1.0])),  # negative weight
        (U, np.array([1.0, np.nan, 1.0])),  # non-finite weight
        (U, np.ones(2)),  # one weight too few
        (np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]), None),  # zero speed: 1/|u| infinite
        (np.array([[np.nan, 0.0, 0.0]]), None),  # non-finite velocity
        (np.ones((3, 2)), None),  # not three components
    ],
)
def test_eta_rejects_invalid_samples(u, w):
    with pytest.raises(ValueError):
        eta_from_samples(u, VMIN, w)


def test_eta_is_non_increasing():
    rng = np.random.default_rng(0)
    eta = eta_from_samples(rng.normal(0, 200, (1000, 3)), np.linspace(0, 800, 81), rng.uniform(0, 1, 1000))
    assert np.all(np.diff(eta) <= 1e-15)


@pytest.mark.parametrize("vobs", [0.0, -10.0, 600.0])
def test_shm_eta_rejects_observer_speeds_outside_its_domain(vobs):
    with pytest.raises(ValueError):
        shm_eta(VMIN, v0=220.0, vesc=544.0, vobs=vobs)


@pytest.mark.parametrize("axis", [np.zeros(3), np.array([np.nan, 0.0, 1.0])])
def test_frame_rejects_degenerate_angular_momentum(axis):
    with pytest.raises(ValueError):
        _orthonormal_basis(axis)


def test_bootstrap_needs_two_galaxies():
    X, y, g = np.ones((8, 1)), np.arange(8.0), np.zeros(8)
    with pytest.raises(ValueError, match="two galaxies"):
        grouped_bootstrap({"ols": M.ols()}, X, y, g, n_boot=5)


def test_bootstrap_redraws_replicates_with_a_single_galaxy():
    """With two galaxies, about half of all draws repeat one galaxy; every kept replicate has both."""
    rng = np.random.default_rng(1)
    g = np.repeat([0, 1], 8)
    X = rng.normal(size=(16, 1))
    out = grouped_bootstrap({"const": M.constant()}, X, X[:, 0], g, n_boot=50, seed=3)
    assert all(len(np.unique(d)) == 2 for d in out["draws"])


@pytest.mark.parametrize("alpha", [0.0, 1.0, -0.1, 1.5])
def test_intervals_reject_invalid_levels(alpha):
    g = np.repeat(np.arange(5), 4)
    X = np.arange(20.0)[:, None]
    with pytest.raises(ValueError):
        cv_residual_intervals(M.ols(), X, X[:, 0], g, alpha=alpha)


def test_intervals_need_three_galaxies():
    g = np.repeat([0, 1], 4)
    X = np.arange(8.0)[:, None]
    with pytest.raises(ValueError, match="three galaxies"):
        cv_residual_intervals(M.ols(), X, X[:, 0], g)
