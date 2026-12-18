"""Host-grouped validation: the statistics behind every quoted error.

All mock observers of one simulated galaxy share that galaxy's assembly
history, so they are *not* independent data points. Every procedure here
treats the host galaxy as the unit of independence:

* :func:`logo_predict` - leave-one-galaxy-out (LOGO) out-of-sample predictions;
  every row (observer, epoch) of the test galaxy is withheld together.
* :func:`host_rms` - RMS error in which every galaxy has equal weight.
* :func:`grouped_bootstrap` - resamples *galaxies* with replacement; duplicated
  copies of a galaxy keep their original identity, so no copy of the test
  galaxy can leak into training (the defect found in an earlier audit).
* :func:`block_permutation_test` - shuffles the stellar features between whole
  galaxies to test the null hypothesis of no cross-galaxy relation.
* :func:`cv_residual_intervals` - empirical prediction intervals from the cross-validated
  residuals of the other galaxies, with coverage measured per observer and per galaxy.

Models enter through a *fit-predict* callable
``fp(X_train, y_train, groups_train, X_test) -> y_pred`` so that a model may run
its own nested, galaxy-grouped hyper-parameter search on the training galaxies.
"""

from __future__ import annotations

from collections.abc import Callable

import numpy as np

FitPredict = Callable[[np.ndarray, np.ndarray, np.ndarray, np.ndarray], np.ndarray]


def host_weights(groups: np.ndarray) -> np.ndarray:
    """Row weights giving every galaxy unit total weight."""
    _, inv, counts = np.unique(np.asarray(groups), return_inverse=True, return_counts=True)
    return 1.0 / counts[inv]


def host_rms(resid: np.ndarray, groups: np.ndarray) -> float:
    """sqrt(mean over galaxies of the within-galaxy mean squared residual)."""
    w = host_weights(groups)
    return float(np.sqrt(np.sum(w * np.asarray(resid) ** 2) / np.sum(w)))


def host_bias(resid: np.ndarray, groups: np.ndarray) -> float:
    """Mean residual with every galaxy weighted equally."""
    w = host_weights(groups)
    return float(np.sum(w * np.asarray(resid)) / np.sum(w))


def logo_predict(fp: FitPredict, X, y, groups) -> np.ndarray:
    """Out-of-galaxy predictions: each galaxy predicted by a model fit to all others."""
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    groups = np.asarray(groups)
    pred = np.full(len(y), np.nan)
    for g in np.unique(groups):
        te = groups == g
        pred[te] = fp(X[~te], y[~te], groups[~te], X[te])
    return pred


def grouped_bootstrap(
    fps: dict[str, FitPredict], X, y, groups, n_boot: int = 1000, seed: int = 0
) -> dict[str, np.ndarray]:
    """Bootstrap over galaxies of the LOGO RMS of one or several models.

    In each replicate H galaxies are drawn with replacement. For each distinct
    drawn galaxy g, the model is trained on every *other* drawn galaxy (rows
    replicated by multiplicity, original identities kept as groups so nested
    searches stay grouped) and g is scored with weight equal to its
    multiplicity. All models see the same draws, so differences are paired.

    A replicate holds about 63% distinct galaxies (10.9 of 17 on average), so the
    training population differs from the full sample: read the percentiles as a
    sensitivity of the LOGO error to the particular galaxies in this sample, not as
    population inference. The drawn galaxies are returned under the key ``"draws"``.
    Replicates with a single distinct galaxy cannot be scored and are redrawn.
    """
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    groups = np.asarray(groups)
    hosts = np.unique(groups)
    if len(hosts) < 2:  # every replicate would hold a single galaxy and be redrawn forever
        raise ValueError("grouped_bootstrap needs at least two galaxies")
    rows = {h: np.flatnonzero(groups == h) for h in hosts}
    rng = np.random.default_rng(seed)
    out = {k: np.empty(n_boot) for k in fps}
    draws = np.empty((n_boot, len(hosts)), dtype=hosts.dtype)
    for b in range(n_boot):
        draw = rng.choice(hosts, size=len(hosts), replace=True)
        while len(np.unique(draw)) < 2:
            draw = rng.choice(hosts, size=len(hosts), replace=True)
        draws[b] = np.sort(draw)
        uniq, mult = np.unique(draw, return_counts=True)
        sq = {k: 0.0 for k in fps}
        for h, k_h in zip(uniq, mult, strict=True):
            tr = np.concatenate([np.tile(rows[g], m) for g, m in zip(uniq, mult, strict=True) if g != h])
            te = rows[h]
            for name, fp in fps.items():
                p = fp(X[tr], y[tr], groups[tr], X[te])
                sq[name] += k_h * float(np.mean((y[te] - p) ** 2))
        for name in fps:
            out[name][b] = np.sqrt(sq[name] / mult.sum())
    out["draws"] = draws
    return out


def block_permutation_test(
    fp: FitPredict, baseline: FitPredict, X, y, groups, n_perm: int = 1000, seed: int = 1
) -> dict:
    """Permutation test of 'stars carry cross-galaxy information about DM'.

    The block of feature rows of every galaxy is reassigned to another galaxy
    (rows matched by order, so all blocks must have equal length). Statistic:
    LOGO RMS of the model minus that of the no-information baseline. The
    p-value is the fraction of permutations at least as favourable as observed
    (with the +1 correction of Phipson & Smyth 2010).
    """
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    groups = np.asarray(groups)
    hosts = np.unique(groups)
    blocks = [np.flatnonzero(groups == h) for h in hosts]
    if len({len(b) for b in blocks}) != 1:
        raise ValueError("block permutation needs an equal number of rows per galaxy")
    base_rms = host_rms(y - logo_predict(baseline, X, y, groups), groups)

    def stat(Xp):
        return host_rms(y - logo_predict(fp, Xp, y, groups), groups) - base_rms

    observed = stat(X)
    rng = np.random.default_rng(seed)
    null = np.empty(n_perm)
    for i in range(n_perm):
        perm = rng.permutation(len(hosts))
        Xp = np.empty_like(X)
        for dst, src in enumerate(perm):
            Xp[blocks[dst]] = X[blocks[src]]
        null[i] = stat(Xp)
    return {"observed": float(observed), "null": null, "p_value": float((1 + np.sum(null <= observed)) / (n_perm + 1))}


def weighted_quantile(values: np.ndarray, q: float, weights: np.ndarray) -> float:
    order = np.argsort(values)
    v = np.asarray(values)[order]
    cw = np.cumsum(np.asarray(weights)[order])
    cw = cw / cw[-1]
    return float(v[min(int(np.searchsorted(cw, q)), len(v) - 1)])


def cv_residual_intervals(fp: FitPredict, X, y, groups, alpha: float = 0.32) -> dict:
    """Empirical (1 - alpha) prediction intervals from cross-validated residuals of other galaxies.

    For each test galaxy t: (i) inside the remaining galaxies, compute LOGO absolute residuals of
    every observer; (ii) take their (1 - alpha) quantile q_t, each galaxy weighted equally;
    (iii) fit on all remaining galaxies and report prediction +- q_t for the observers of t.

    This is a grouped jackknife-residual interval, **not** a conformal interval: the model used for
    the test prediction is not the one that produced the calibration residuals, and observers of
    one galaxy are not exchangeable units, so no finite-sample coverage guarantee is claimed and no
    finite-sample inflation is applied. Coverage is *measured* on the held-out galaxies, per
    observer and per galaxy.
    """
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    groups = np.asarray(groups)
    if len(np.unique(groups)) < 3:
        raise ValueError("cv_residual_intervals needs at least three galaxies")
    if not 0.0 < alpha < 1.0:
        raise ValueError("alpha must lie in (0, 1)")
    lo = np.full(len(y), np.nan)
    hi = np.full(len(y), np.nan)
    half = np.full(len(y), np.nan)
    for t in np.unique(groups):
        te = groups == t
        tr = ~te
        inner = logo_predict(fp, X[tr], y[tr], groups[tr])
        scores = np.abs(y[tr] - inner)
        q = weighted_quantile(scores, 1.0 - alpha, host_weights(groups[tr]))
        p = fp(X[tr], y[tr], groups[tr], X[te])
        lo[te] = p - q
        hi[te] = p + q
        half[te] = q
    covered = (y >= lo) & (y <= hi)
    w = host_weights(groups)
    per_galaxy = {g: float(covered[groups == g].mean()) for g in np.unique(groups)}
    frac = np.array(list(per_galaxy.values()))
    return {
        "lower": lo,
        "upper": hi,
        "half_width": half,
        "coverage": float(np.sum(w * covered) / np.sum(w)),
        "mean_half_width": float(np.sum(w * half) / np.sum(w)),
        "half_width_range": [float(np.nanmin(half)), float(np.nanmax(half))],
        "per_galaxy_coverage": per_galaxy,
        "galaxies_all_observers_covered": int(np.sum(frac == 1.0)),
        "galaxies_no_observer_covered": int(np.sum(frac == 0.0)),
    }


def jackknife_rms_se(fp: FitPredict, X, y, groups) -> float:
    """Delete-one-galaxy jackknife standard error of the LOGO RMS."""
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    groups = np.asarray(groups)
    vals = []
    for h in np.unique(groups):
        keep = groups != h
        p = logo_predict(fp, X[keep], y[keep], groups[keep])
        vals.append(host_rms(y[keep] - p, groups[keep]))
    vals = np.array(vals)
    n = len(vals)
    return float(np.sqrt((n - 1) / n * np.sum((vals - vals.mean()) ** 2)))
