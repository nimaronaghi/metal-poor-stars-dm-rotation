"""Leakage and calibration tests for the galaxy-grouped validation tools."""

import numpy as np
import pytest

from dmtracers import models as M
from dmtracers.validation import (
    block_permutation_test,
    cv_residual_intervals,
    grouped_bootstrap,
    host_rms,
    logo_predict,
)


def _synthetic(n_hosts=17, n_obs=8, slope=0.65, host_sd=10.0, obs_sd=3.0, seed=0):
    """Host-level star rotation drives DM rotation; observers share host offsets."""
    rng = np.random.default_rng(seed)
    g = np.repeat(np.arange(n_hosts), n_obs)
    star_host = rng.normal(60, 40, n_hosts)
    x = star_host[g] + rng.normal(0, 8, len(g))
    y = slope * x + rng.normal(0, host_sd, n_hosts)[g] + rng.normal(0, obs_sd, len(g))
    return x[:, None], y, g


def _spy(seen):
    """A fit-predict that records which galaxies it was trained on."""

    def fp(Xtr, ytr, gtr, Xte):
        seen.append(set(np.unique(gtr)))
        return M.ols()(Xtr, ytr, gtr, Xte)

    return fp


def test_logo_never_trains_on_the_test_galaxy():
    X, y, g = _synthetic()
    seen = []
    logo_predict(_spy(seen), X, y, g)
    assert len(seen) == 17
    for test, trained in zip(np.unique(g), seen, strict=True):
        assert test not in trained and len(trained) == 16


def test_grouped_bootstrap_has_no_copy_leakage():
    X, y, g = _synthetic(n_hosts=8)
    calls = []

    def fp(Xtr, ytr, gtr, Xte):
        # every test row's x-value must be absent from training (x values are unique per row)
        assert not np.isin(Xte[:, 0], Xtr[:, 0]).any()
        calls.append(1)
        return M.constant()(Xtr, ytr, gtr, Xte)

    grouped_bootstrap({"spy": fp}, X, y, g, n_boot=20, seed=3)
    assert len(calls) > 0


def test_host_rms_equal_blocks_equals_plain_rms():
    r = np.arange(16, dtype=float)
    g = np.repeat([0, 1], 8)
    assert host_rms(r, g) == pytest.approx(np.sqrt(np.mean(r**2)))


def test_host_rms_weights_hosts_equally():
    r = np.array([1.0, 1.0, 1.0, 3.0])
    g = np.array([0, 0, 0, 1])
    assert host_rms(r, g) == pytest.approx(np.sqrt((1.0 + 9.0) / 2))


def test_ols_recovers_slope_and_beats_constant():
    X, y, g = _synthetic(host_sd=5.0)
    p = logo_predict(M.ols(), X, y, g)
    c = logo_predict(M.constant(), X, y, g)
    assert host_rms(y - p, g) < 0.5 * host_rms(y - c, g)
    slope, _ = M.fit_linear(X[:, 0], y)
    assert slope == pytest.approx(0.65, abs=0.05)


def test_permutation_test_detects_signal_and_respects_null():
    X, y, g = _synthetic(host_sd=5.0)
    sig = block_permutation_test(M.ols(), M.constant(), X, y, g, n_perm=199, seed=1)
    assert sig["p_value"] < 0.02
    rng = np.random.default_rng(5)
    X0 = rng.normal(size=X.shape)  # features unrelated to the target
    null = block_permutation_test(M.ols(), M.constant(), X0, y, g, n_perm=199, seed=2)
    assert null["p_value"] > 0.05


def test_cv_residual_interval_reports_observer_and_galaxy_coverage():
    """Empirical interval: observer coverage near nominal on well-behaved synthetic data, and the
    galaxy-level summaries are internally consistent."""
    covs = []
    for seed in range(20):
        X, y, g = _synthetic(n_hosts=20, seed=seed)
        out = cv_residual_intervals(M.ols(), X, y, g, alpha=0.32)
        covs.append(out["coverage"])
        per = np.array(list(out["per_galaxy_coverage"].values()))
        assert out["galaxies_all_observers_covered"] == int(np.sum(per == 1.0))
        assert np.isclose(np.mean(per), out["coverage"])
    assert 0.6 < np.mean(covs) < 0.8


def test_nested_model_selection_never_sees_the_outer_test_galaxy():
    X, y, g = _synthetic()
    log = []

    def spy(Xtr, ytr, gtr, Xte):
        log.append(set(np.unique(gtr)))
        return M.ols()(Xtr, ytr, gtr, Xte)

    fp = M.nested({"a": spy, "b": M.constant()})
    for test in np.unique(g):
        log.clear()
        te = g == test
        fp(X[~te], y[~te], g[~te], X[te])
        assert log and all(test not in seen for seen in log)  # inner and final fits alike


def test_target_mutation_of_the_held_out_galaxy_does_not_change_its_prediction():
    """Adding a huge offset to one galaxy's targets must leave that galaxy's LOGO predictions unchanged."""
    rng = np.random.default_rng(2)
    g = np.repeat(np.arange(8), 6)
    X = rng.normal(size=(len(g), 3))
    y = X @ np.array([1.0, -0.5, 0.2]) + rng.normal(0, 0.3, len(g))
    y2 = y.copy()
    y2[g == 3] += 4000.0
    for fp in (M.ols(), M.ridge_nested(), M.constant()):
        p1 = logo_predict(fp, X, y, g)
        p2 = logo_predict(fp, X, y2, g)
        np.testing.assert_allclose(p1[g == 3], p2[g == 3], rtol=0, atol=1e-9)
