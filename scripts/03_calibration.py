"""Step 3: leave-one-galaxy-out calibration of local DM rotation from metal-poor stars.

Reads ``data/derived/*.csv`` and writes ``results/``:

* ``model_comparison.csv``  - LOGO RMS and bias of every model, with bootstrap percentiles where computed;
* ``matched_grid.csv``      - every model family on every feature set (matched ML comparison);
* ``logo_predictions.csv``  - out-of-galaxy predictions per observer (headline set);
* ``per_host.csv``          - per-galaxy LOGO errors joined with galaxy diagnostics;
* ``sensitivity.csv``       - results after deleting the most influential galaxies;
* ``robustness.csv``        - selection / frame / target-volume / epoch variants;
* ``configuration_matrix.csv`` - the same question asked of every sample definition used in the study;
* ``learning_curve.csv``    - exact error versus number of training galaxies (all subsets enumerated);
* ``bootstrap_draws.npz``   - galaxy draws and per-model RMS of every bootstrap replicate;
* ``permutation_nulls_*.npz`` - null distributions of the permutation tests;
* ``summary.json``          - every number quoted in the README.

Usage::

    python scripts/03_calibration.py [--n-boot 1000] [--n-perm 5000] [--fast]
"""

from __future__ import annotations

import argparse
import itertools
import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.exceptions import ConvergenceWarning

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from dmtracers import models as M  # noqa: E402
from dmtracers.observers import CONTROL_SELECTION  # noqa: E402
from dmtracers.report import dump_json  # noqa: E402
from dmtracers.validation import (  # noqa: E402
    cv_residual_intervals,
    grouped_bootstrap,
    host_bias,
    host_rms,
    jackknife_rms_se,
    logo_predict,
)

VEL_COLS = [
    "dm_vphi",
    "dm_vphi_median",
    "dm_vR",
    "dm_vz",
    "dm_sigR",
    "dm_sigphi",
    "dm_sigz",
    "dm_vphi_sem",
    "dm_vphi_r15",
    "dm_vphi_r40",
    "st_vphi",
    "st_vphi_sem",
    "st_vphi_median",
    "st_sigphi",
    "st_vR",
    "st_sigR",
    "st_vz",
    "st_sigz",
    "st_vphi_b1",
    "st_vphi_b2",
    "st_vphi_b3",
    "st_vphi_highz",
    "disc_vphi",
]
FEATURES = {
    "mp_mean": ["st_vphi"],
    "mp_rich": [
        "st_vphi",
        "st_vphi_median",
        "st_sigphi",
        "st_sigR",
        "st_sigz",
        "st_vR",
        "st_vz",
        "st_fprograde",
        "st_vphi_b1",
        "st_vphi_b2",
        "st_vphi_highz",
    ],
    "disc": ["vc8", "disc_vphi"],
}
#: moments of the metal-intermediate control sample (-1 <= [Fe/H]_obs < -0.5); the metallicity-bin means are
#: undefined for it, so it has the nine remaining moments
CONTROL_SOURCE = [c for c in FEATURES["mp_rich"] if c not in ("st_vphi_b1", "st_vphi_b2")]
FEATURES["ctl_mean"] = ["ctl_st_vphi"]
FEATURES["ctl_rich"] = ["ctl_" + c for c in CONTROL_SOURCE]
FEATURES["mp_rich_disc"] = FEATURES["mp_rich"] + FEATURES["disc"]
FEATURES["mp_mean_disc"] = FEATURES["mp_mean"] + FEATURES["disc"]
PERTURBED_THRESHOLD = 10.0  # km/s, azimuthal scatter of local DM rotation in 220/v_c units


# =============================================================================== data
def load(scaled: bool) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    obs = pd.read_csv(ROOT / "data" / "derived" / "observer_table.csv")
    host = pd.read_csv(ROOT / "data" / "derived" / "host_table.csv")
    cfg = json.loads((ROOT / "config" / "hosts.json").read_text())["hosts"]
    if scaled:  # the 220/v_c(8 kpc) convention: every velocity of a galaxy times 220 / v_c
        s = 220.0 / obs["vc8"]
        for c in VEL_COLS:
            if c in obs:
                obs[c] = obs[c] * s
        hs = 220.0 / host["vc8"]
        for c in (
            "dm_ball_vphi_azstd",
            "dm_ball_vphi_azrange",
            "dm_torus_vphi",
            "dm_torus_bulk_inplane",
            "offplane_dm_vphi",
            "offplane_mp_vphi",
            "vel_offset_dm10",
            "vel_offset_subhalo",
        ):
            host[c] = host[c] * hs
    return obs, host, {h["halo"]: h for h in cfg}


def primary_mask(df, cfg) -> np.ndarray:
    prim = {(h, c["primary_snap"]) for h, c in cfg.items()}
    return np.array([(h, s) in prim for h, s in zip(df.halo, df.snap, strict=True)], dtype=bool)


def attach_control(d: pd.DataFrame, obs: pd.DataFrame) -> pd.DataFrame:
    """Add the control sample's moments (same galaxy, epoch, frame and observer) as ``ctl_*`` columns."""
    c = obs[obs.selection == CONTROL_SELECTION][["halo", "snap", "frame", "obs", *CONTROL_SOURCE]]
    c = c.rename(columns={k: "ctl_" + k for k in CONTROL_SOURCE})
    return d.merge(c, on=["halo", "snap", "frame", "obs"], how="left", validate="one_to_one")


def subset(obs, cfg, selection="standard", frame="stars10", epochs="primary"):
    d = obs[(obs.selection == selection) & (obs.frame == frame)].copy()
    if epochs == "primary":
        prim = {(h, c["primary_snap"]) for h, c in cfg.items()}
        d = d[[(h, s) in prim for h, s in zip(d.halo, d.snap, strict=True)]]
    return d.sort_values(["halo", "snap", "obs"]).reset_index(drop=True)


# ====================================================== closed-form LOGO for resampling
def logo_wls_1d(x, y, g, w=None):
    """LOGO predictions of y = a + b x by (weighted) least squares, every galaxy left out in turn."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    w = np.ones(len(y)) if w is None else np.asarray(w, float)
    _, inv = np.unique(g, return_inverse=True)
    W, X, Y = np.bincount(inv, w), np.bincount(inv, w * x), np.bincount(inv, w * y)
    XX, XY = np.bincount(inv, w * x * x), np.bincount(inv, w * x * y)
    n = W.sum() - W
    mx, my = (X.sum() - X) / n, (Y.sum() - Y) / n
    b = ((XY.sum() - XY) / n - mx * my) / ((XX.sum() - XX) / n - mx * mx)
    a = my - b * mx
    return a[inv] + b[inv] * x


def logo_const(y, g, w=None):
    y = np.asarray(y, float)
    w = np.ones(len(y)) if w is None else np.asarray(w, float)
    _, inv = np.unique(g, return_inverse=True)
    W, Y = np.bincount(inv, w), np.bincount(inv, w * y)
    return ((Y.sum() - Y) / (W.sum() - W))[inv]


def logo_ols_nd(X, y, g):
    """LOGO OLS predictions for several features (numpy least squares per fold)."""
    X = np.asarray(X, float)
    pred = np.empty(len(y))
    for h in np.unique(g):
        te = g == h
        A = np.column_stack((np.ones((~te).sum()), X[~te]))
        coef, *_ = np.linalg.lstsq(A, y[~te], rcond=None)
        pred[te] = coef[0] + X[te] @ coef[1:]
    return pred


def on_columns(fp, idx):
    """Restrict a fit-predict callable to some columns of a wider feature matrix."""

    def wrapped(Xtr, ytr, gtr, Xte):
        return fp(Xtr[:, idx], ytr, gtr, Xte[:, idx])

    return wrapped


def weighted_fit(x, y, w) -> tuple[float, float, float]:
    """Weighted least-squares slope, intercept and weighted Pearson r."""
    x, y, w = (np.asarray(a, float) for a in (x, y, w))
    w = w / w.sum()
    mx, my = np.sum(w * x), np.sum(w * y)
    cxy = np.sum(w * (x - mx) * (y - my))
    vx, vy = np.sum(w * (x - mx) ** 2), np.sum(w * (y - my) ** 2)
    b = cxy / vx
    return float(b), float(my - b * mx), float(cxy / np.sqrt(vx * vy))


def pct(v, qs=(2.5, 16, 50, 84, 97.5)) -> dict:
    v = np.asarray(v, float)
    return {f"p{q:g}": float(np.percentile(v, q)) for q in qs}


# ============================================================================== models
def model_zoo(n_mp_rich_disc: int) -> dict:
    """name -> (feature set, fit-predict). Order = order in tables and figures."""
    return {
        "SHM (no rotation)": ("mp_mean", M.zero()),
        "Training mean (no stars)": ("mp_mean", M.constant()),
        "Stars = DM (identity)": ("mp_mean", M.identity(0)),
        "Disc only: OLS(v_c, disc v_phi)": ("disc", M.ols()),
        "Control: OLS(<v_phi>, -1<=[Fe/H]<-0.5)": ("ctl_mean", M.ols()),
        "Control: ridge(moments, -1<=[Fe/H]<-0.5)": ("ctl_rich", M.ridge_nested()),
        "OLS(<v_phi>_MP)": ("mp_mean", M.ols()),
        "Huber(<v_phi>_MP)": ("mp_mean", M.huber()),
        "OLS(<v_phi>_MP, disc)": ("mp_mean_disc", M.ols()),
        "Ridge(MP moments)": ("mp_rich", M.ridge_nested()),
        "Ridge(MP moments + disc)": ("mp_rich_disc", M.ridge_nested()),
        "GP(<v_phi>_MP)": ("mp_mean", M.gaussian_process(1)),
        "GP, RBF kernel only (<v_phi>_MP)": ("mp_mean", M.gaussian_process(1, linear=False)),
        "GP(MP moments + disc)": ("mp_rich_disc", M.gaussian_process(n_mp_rich_disc)),
        "Gradient boosting (MP + disc)": ("mp_rich_disc", M.gbm_nested()),
        "Random forest (MP + disc)": ("mp_rich_disc", M.rf_nested()),
    }


def matched_family(family: str, n_features: int):
    return {
        "linear (OLS / nested ridge)": M.ols() if n_features == 1 else M.ridge_nested(),
        "GP, linear + RBF": M.gaussian_process(n_features),
        "GP, RBF only": M.gaussian_process(n_features, linear=False),
        "gradient boosting (nested)": M.gbm_nested(),
        "random forest (nested)": M.rf_nested(),
    }[family]


def evaluate(d, target="dm_vphi", zoo=None, verbose=True):
    y = d[target].to_numpy(float)
    g = d.halo.to_numpy()
    zoo = zoo or model_zoo(len(FEATURES["mp_rich_disc"]))
    rows, preds = [], {}
    for name, (fs, fp) in zoo.items():
        t0 = time.time()
        p = logo_predict(fp, d[FEATURES[fs]].to_numpy(float), y, g)
        preds[name] = p
        rows.append({"model": name, "features": fs, "logo_rms": host_rms(y - p, g), "logo_bias": host_bias(y - p, g)})
        if verbose:
            print(
                f"  {name:36s} LOGO RMS {rows[-1]['logo_rms']:6.2f}  bias {rows[-1]['logo_bias']:+6.2f}"
                f"  ({time.time() - t0:.1f} s)",
                flush=True,
            )
    return pd.DataFrame(rows), preds


# ================================================================== resampling blocks
def permutation_tests(d, roles, n_perm, seed=7) -> tuple[dict, dict]:
    """Four nulls for 'the stellar mean carries information about the local DM rotation'.

    (a) whole-galaxy: stellar feature blocks reassigned between galaxies;
    (b) stratified: as (a) but only within the control / satellite-analogue strata;
    (c) phase: in every galaxy the stellar observer sequence is circularly shifted by an independent,
        uniformly drawn number of positions (0-7, the full group of rotations; a galaxy may stay in
        place), keeping each galaxy's stellar mean and azimuthal pattern but breaking the
        observer-by-observer correspondence (tests the within-galaxy alignment);
    (d) disc-kept block shuffle: MP stellar blocks permuted between galaxies while the disc
        observables (v_c, metal-rich disc rotation) stay attached to their galaxy; statistic = RMS of
        OLS(MP + disc) minus RMS of OLS(disc). The shuffle also breaks the association between the
        stellar feature and the disc observables, so this is a sensitivity test of the incremental
        value, not an exact conditional-independence test.
    Statistics are LOGO RMS values (smaller is better); p = (1 + #null <= observed) / (1 + n).
    """
    rng = np.random.default_rng(seed)
    y = d.dm_vphi.to_numpy(float)
    x = d.st_vphi.to_numpy(float)
    g = d.halo.to_numpy()
    hosts = np.unique(g)
    blocks = np.array([np.flatnonzero(g == h) for h in hosts])  # equal size: 8 observers
    base = host_rms(y - logo_const(y, g), g)
    obs_stat = host_rms(y - logo_wls_1d(x, y, g), g) - base
    disc = d[FEATURES["disc"]].to_numpy(float)
    disc_rms = host_rms(y - logo_ols_nd(disc, y, g), g)
    obs_cond = host_rms(y - logo_ols_nd(np.column_stack((x, disc)), y, g), g) - disc_rms
    role = np.array([roles[h] for h in hosts])
    nulls = {k: np.empty(n_perm) for k in ("whole_galaxy", "stratified", "phase", "conditional")}
    for i in range(n_perm):
        perm = rng.permutation(len(hosts))
        xp = np.empty_like(x)
        xp[blocks.ravel()] = x[blocks[perm].ravel()]
        nulls["whole_galaxy"][i] = host_rms(y - logo_wls_1d(xp, y, g), g) - base
        perm_s = np.arange(len(hosts))
        for r in np.unique(role):
            idx = np.flatnonzero(role == r)
            perm_s[idx] = rng.permutation(idx)
        xs = np.empty_like(x)
        xs[blocks.ravel()] = x[blocks[perm_s].ravel()]
        nulls["stratified"][i] = host_rms(y - logo_wls_1d(xs, y, g), g) - base
        xph = x.copy()
        for b in blocks:
            xph[b] = np.roll(x[b], rng.integers(0, len(b)))
        nulls["phase"][i] = host_rms(y - logo_wls_1d(xph, y, g), g) - base
        nulls["conditional"][i] = host_rms(y - logo_ols_nd(np.column_stack((xp, disc)), y, g), g) - disc_rms
    observed = {"whole_galaxy": obs_stat, "stratified": obs_stat, "phase": obs_stat, "conditional": obs_cond}
    out = {
        k: {
            "observed": float(observed[k]),
            "null_median": float(np.median(v)),
            "null_p2.5": float(np.percentile(v, 2.5)),
            "p_value": float((1 + np.sum(v <= observed[k])) / (1 + n_perm)),
            "n_perm": n_perm,
            "min_attainable_p": 1.0 / (1 + n_perm),
        }
        for k, v in nulls.items()
    }
    return out, nulls


def slope_bootstrap(d, n=20000, seed=11) -> dict:
    """Galaxy-bootstrap percentiles of the pooled OLS slope (closed form)."""
    rng = np.random.default_rng(seed)
    g = d.halo.to_numpy()
    hosts, inv = np.unique(g, return_inverse=True)
    x, y = d.st_vphi.to_numpy(float), d.dm_vphi.to_numpy(float)
    S = np.vstack([np.bincount(inv, v) for v in (np.ones_like(x), x, y, x * x, x * y)]).T  # per-galaxy sums
    draws = rng.integers(0, len(hosts), size=(n, len(hosts)))
    tot = S[draws].sum(axis=1)
    N, X, Y, XX, XY = tot.T
    slopes = (XY / N - X / N * Y / N) / (XX / N - (X / N) ** 2)
    return pct(slopes)


def delete_sensitivity(d_scaled, d_raw) -> list[dict]:
    rows = []
    for drop in ([], [7], [19], [30], [7, 19], [7, 19, 30]):
        for conv, d in (("scaled_220", d_scaled), ("raw", d_raw)):
            k = d[~d.halo.isin(drop)].reset_index(drop=True)
            y, x, g = k.dm_vphi.to_numpy(float), k.st_vphi.to_numpy(float), k.halo.to_numpy()
            dx = x - k.groupby("halo").st_vphi.transform("mean").to_numpy()
            dy = y - k.groupby("halo").dm_vphi.transform("mean").to_numpy()
            disc = k[FEATURES["disc"]].to_numpy(float)
            rows.append(
                {
                    "dropped": "+".join(f"Au-{h}" for h in drop) or "none",
                    "convention": conv,
                    "n_galaxies": int(k.halo.nunique()),
                    "slope": M.fit_linear(x, y)[0],
                    "within_galaxy_r": float(np.corrcoef(dx, dy)[0, 1]),
                    "logo_rms_ols": host_rms(y - logo_wls_1d(x, y, g), g),
                    "logo_rms_disc_only": host_rms(y - logo_ols_nd(disc, y, g), g),
                    "logo_rms_constant": host_rms(y - logo_const(y, g), g),
                }
            )
    return rows


def harmonic_decomposition(d) -> dict:
    """Remove the first azimuthal harmonic (a common bulk velocity projects onto it) from both
    the stellar feature and the DM target in every galaxy, then redo the LOGO comparison."""
    phi = 2 * np.pi * d.obs.to_numpy() / 8.0
    A_all = np.column_stack((np.cos(phi), np.sin(phi)))
    out = d.copy()
    tot_dy2 = tot_cov = tot_h2 = tot_hcov = 0.0
    for _h, idx in d.groupby("halo").indices.items():
        A = np.column_stack((np.ones(len(idx)), A_all[idx]))
        for col in ("dm_vphi", "st_vphi"):
            v = d[col].to_numpy(float)[idx]
            coef, *_ = np.linalg.lstsq(A, v, rcond=None)
            out.loc[out.index[idx], col] = v - A[:, 1:] @ coef[1:]
        dy = d.dm_vphi.to_numpy(float)[idx] - d.dm_vphi.to_numpy(float)[idx].mean()
        dx = d.st_vphi.to_numpy(float)[idx] - d.st_vphi.to_numpy(float)[idx].mean()
        hy = dy - (out.dm_vphi.to_numpy(float)[idx] - out.dm_vphi.to_numpy(float)[idx].mean())
        hx = dx - (out.st_vphi.to_numpy(float)[idx] - out.st_vphi.to_numpy(float)[idx].mean())
        tot_dy2 += np.sum(dy**2)
        tot_h2 += np.sum(hy**2)
        tot_cov += np.sum(dx * dy)
        tot_hcov += np.sum(hx * hy)
    y, x, g = out.dm_vphi.to_numpy(float), out.st_vphi.to_numpy(float), out.halo.to_numpy()
    return {
        "first_harmonic_fraction_of_within_dm_variance": float(tot_h2 / tot_dy2),
        "first_harmonic_fraction_of_within_covariance": float(tot_hcov / tot_cov),
        "logo_rms_ols_harmonic_removed": host_rms(y - logo_wls_1d(x, y, g), g),
        "logo_rms_constant_harmonic_removed": host_rms(y - logo_const(y, g), g),
    }


def exact_learning_curve(d) -> pd.DataFrame:
    """Exact mean LOGO-style error for every training-set size: all subsets enumerated.

    For test galaxy t and training size k, every k-subset of the other galaxies is used once;
    OLS and the training mean are fitted from per-galaxy sufficient statistics.
    """
    g = d.halo.to_numpy()
    hosts, inv = np.unique(g, return_inverse=True)
    x, y = d.st_vphi.to_numpy(float), d.dm_vphi.to_numpy(float)
    S = np.vstack([np.bincount(inv, v) for v in (np.ones_like(x), x, y, x * x, x * y, y * y)]).T
    rows = []
    H = len(hosts)
    for k in range(2, H):
        mse_ols = np.zeros(H)
        mse_c = np.zeros(H)
        for t in range(H):
            others = np.array([i for i in range(H) if i != t])
            combos = np.array(list(itertools.combinations(others, k)))
            tot = S[combos].sum(axis=1)
            N, X, Y, XX, XY = tot[:, 0], tot[:, 1], tot[:, 2], tot[:, 3], tot[:, 4]
            b = (XY / N - X / N * Y / N) / (XX / N - (X / N) ** 2)
            a = Y / N - b * X / N
            n_t, x_t, y_t, xx_t, xy_t, yy_t = S[t]
            sse = yy_t - 2 * a * y_t - 2 * b * xy_t + a * a * n_t + 2 * a * b * x_t + b * b * xx_t
            mse_ols[t] = np.mean(sse / n_t)  # mean over subsets of the held-out galaxy's MSE
            c = Y / N
            mse_c[t] = np.mean((yy_t - 2 * c * y_t + c * c * n_t) / n_t)
        rows.append(
            {
                "n_train": k,
                "rms_ols": float(np.sqrt(mse_ols.mean())),
                "rms_constant": float(np.sqrt(mse_c.mean())),
                "rms_ols_p16_galaxy": float(np.percentile(np.sqrt(mse_ols), 16)),  # percentiles of per-galaxy RMS
                "rms_ols_p84_galaxy": float(np.percentile(np.sqrt(mse_ols), 84)),
            }
        )
    return pd.DataFrame(rows)


def noise_floor(d: pd.DataFrame, slope: float) -> float:
    """Approximate RMS from particle sampling alone: sqrt(<slope^2 sem_star^2 + sem_dm^2>)."""
    var = slope**2 * d.st_vphi_sem.to_numpy() ** 2 + d.dm_vphi_sem.to_numpy() ** 2
    w = 1.0 / d.groupby("halo").halo.transform("count").to_numpy()
    return float(np.sqrt(np.sum(w * var) / np.sum(w)))


def structure_diagnostics(d: pd.DataFrame, host: pd.DataFrame) -> dict:
    """Between- vs within-galaxy structure, attenuation, partial correlation and the off-plane test."""
    out = {}
    x, y = d.st_vphi.to_numpy(float), d.dm_vphi.to_numpy(float)
    sx2 = float(np.mean(d.st_vphi_sem.to_numpy(float) ** 2))
    reliability = 1.0 - sx2 / float(np.var(x))
    slope, _ = M.fit_linear(x, y)
    out["attenuation"] = {
        "reliability_approx": reliability,
        "slope_ols": slope,
        "slope_corrected_classical_errors": slope / reliability,
    }
    hm = d.groupby("halo")[["st_vphi", "dm_vphi", "vc8"]].mean()
    out["between_galaxy_r"] = float(np.corrcoef(hm.st_vphi, hm.dm_vphi)[0, 1])
    out["between_galaxy_slope"] = M.fit_linear(hm.st_vphi.to_numpy(), hm.dm_vphi.to_numpy())[0]
    dx = x - d.groupby("halo").st_vphi.transform("mean").to_numpy()
    dy = y - d.groupby("halo").dm_vphi.transform("mean").to_numpy()
    out["within_galaxy_r"] = float(np.corrcoef(dx, dy)[0, 1])
    out["within_galaxy_slope"] = M.fit_linear(dx, dy)[0]
    out["target_var_between"] = float(np.var(hm.dm_vphi))
    out["target_var_within"] = float(np.mean(dy**2))
    gm = hm.index.to_numpy()
    out["galaxy_mean_logo_rms_ols"] = host_rms(hm.dm_vphi.to_numpy() - logo_wls_1d(hm.st_vphi, hm.dm_vphi, gm), gm)
    out["galaxy_mean_logo_rms_constant"] = host_rms(hm.dm_vphi.to_numpy() - logo_const(hm.dm_vphi, gm), gm)

    def resid(a, b):
        A = np.column_stack((np.ones(len(b)), b))
        return a - A @ np.linalg.lstsq(A, a, rcond=None)[0]

    out["partial_r_given_vc"] = float(
        np.corrcoef(resid(hm.st_vphi.to_numpy(), hm.vc8.to_numpy()), resid(hm.dm_vphi.to_numpy(), hm.vc8.to_numpy()))[
            0, 1
        ]
    )
    out["r_vc_dm"] = float(np.corrcoef(hm.vc8, hm.dm_vphi)[0, 1])
    hh = host.merge(d.groupby(["halo", "snap"]).agg(dm_local=("dm_vphi", "mean")).reset_index(), on=["halo", "snap"])
    ok = np.isfinite(hh.offplane_mp_vphi)
    out["offplane"] = {
        "n_galaxies": int(ok.sum()),
        "r_offplane_mp_vs_local_dm": float(np.corrcoef(hh.offplane_mp_vphi[ok], hh.dm_local[ok])[0, 1]),
        "r_offplane_dm_vs_local_dm": float(np.corrcoef(hh.offplane_dm_vphi[ok], hh.dm_local[ok])[0, 1]),
        "r_offplane_mp_vs_offplane_dm": float(np.corrcoef(hh.offplane_mp_vphi[ok], hh.offplane_dm_vphi[ok])[0, 1]),
        "slope_offplane_dm_on_mp": M.fit_linear(hh.offplane_mp_vphi[ok].to_numpy(), hh.offplane_dm_vphi[ok].to_numpy())[
            0
        ],
        "median_offplane_mp_n": float(np.median(hh.offplane_mp_n[ok])),
    }
    return out


def configuration_matrix(head: dict, cfg: dict) -> pd.DataFrame:
    """The mean-rotation relation and the distribution test for every sample definition used here.

    Bozorgnia et al. (2019) compare *distributions* in a torus; the calibration predicts *local means*
    from a noisy, luminosity-weighted sample. This table puts the definitions side by side.
    """
    der = ROOT / "data" / "derived"
    rows = []

    def add(analysis, zero, volume, stars, metals, weighting, units, n_star, rejected, x, y):
        rows.append(
            {
                "analysis": analysis,
                "velocity_zero": zero,
                "volume": volume,
                "stars": stars,
                "metallicity": metals,
                "weighting": weighting,
                "units": units,
                "median_n_star": n_star,
                "ks_vphi_rejected_p05": rejected,
                "r_of_means": float(np.corrcoef(x, y)[0, 1]),
                "slope_of_means": M.fit_linear(np.asarray(x, float), np.asarray(y, float))[0],
            }
        )

    tt = pd.read_csv(der / "torus_tests.csv")
    tt = tt[primary_mask(tt, cfg) & (tt.z_max == 2.0) & tt.v_phi_ks_p.notna()]
    for frame, label, zero in (
        ("dm10", "Fig. 2: torus distributions", "inner-DM (r<10 kpc)"),
        ("stars10", "torus distributions, stellar frame", "inner stars (r<10 kpc)"),
    ):
        for pop, metals in (("feh_lt_-1", "true [Fe/H]<-1"), ("feh_lt_-2", "true [Fe/H]<-2")):
            t = tt[(tt.frame == frame) & (tt.population == pop)]
            add(
                label,
                zero,
                "torus 7<R<9, |z|<2 kpc",
                "all particles, no membership cut",
                metals,
                "number",
                "raw",
                float(t.n_star.median()),
                f"{int((t.v_phi_ks_p < 0.05).sum())}/{len(t)}",
                t.v_phi_st_mean,
                t.v_phi_dm_mean,
            )
    rep = pd.read_csv(der / "replication_2019.csv")
    rep = rep[(rep.stars == "host_bound") & rep.v_phi_ks_p.notna()]
    for pop, metals in (
        ("[Fe/H]<-1", "true [Fe/H]<-1"),
        ("[Fe/H]<-1, [a/Fe]>0.2", "true [Fe/H]<-1, [a/Fe]>0.2"),
        ("[Fe/H]<-2, [a/Fe]>0.2", "true [Fe/H]<-2, [a/Fe]>0.2"),
    ):
        t = rep[rep.population == pop]
        add(
            "Fig. 3: Bozorgnia et al. (2019) configuration",
            "DM shrinking sphere",
            "torus 7<R<9, |z|<2 kpc",
            "host-bound (Subfind)",
            metals,
            "number",
            "raw",
            float(t.n_star.median()),
            f"{int((t.v_phi_ks_p < 0.05).sum())}/{len(t)}",
            t.st_vphi_mean,
            t.dm_vphi_mean,
        )
    dil = ROOT / "results" / "dilution_fits.csv"
    if not dil.exists():
        print("  note: results/dilution_fits.csv missing (run 06_dilution_model.py first); mixture row omitted")
    else:  # written by 06_dilution_model.py (needs particle data); shipped with the repository
        f = pd.read_csv(dil)
        add(
            "Fig. 4: mixture fits",
            "inner stars (r<10 kpc)",
            "torus 7<R<9, |z|<2 kpc",
            "all particles, no membership cut",
            "true [Fe/H]<-1",
            "V-band luminosity",
            "220/v_c",
            float(f.n_mp.median()),
            "not tested",
            f.mean_mp,
            f.mean_dm,
        )
    rows.append(
        {
            "analysis": "Fig. 5: headline calibration (per observer)",
            "velocity_zero": "inner stars (r<10 kpc)",
            "volume": "stars d<4 kpc, DM ball d<2.5 kpc",
            "stars": "all particles, no membership cut",
            "metallicity": "observed [Fe/H]<-1 (0.2 dex errors)",
            "weighting": "V-band luminosity",
            "units": "220/v_c",
            "median_n_star": head["median_n_star"],
            "ks_vphi_rejected_p05": "not tested",
            "r_of_means": head["pearson_r_rows"],
            "slope_of_means": head["slope"],
        }
    )
    return pd.DataFrame(rows)


def velocity_zero_offsets(host: pd.DataFrame, cfg: dict) -> dict:
    """How far apart plausible definitions of the galaxy's velocity zero are (raw km/s, primary epochs)."""
    hp = host[primary_mask(host, cfg)]
    return {
        k: {"median": float(hp[c].median()), "max": float(hp[c].max()), "max_host": int(hp.halo[hp[c].idxmax()])}
        for k, c in (("inner_dm_vs_inner_stars", "vel_offset_dm10"), ("subfind_vs_inner_stars", "vel_offset_subhalo"))
    }


def per_host_block(d, preds, host, cfg) -> tuple[pd.DataFrame, dict]:
    y = d.dm_vphi.to_numpy(float)
    per = d.assign(
        res_ols=y - preds["OLS(<v_phi>_MP)"],
        res_const=y - preds["Training mean (no stars)"],
        res_disc=y - preds["Disc only: OLS(v_c, disc v_phi)"],
        res_ridge_mp_rich=y - preds["Ridge(MP moments)"],
        res_ridge_mp_rich_disc=y - preds["Ridge(MP moments + disc)"],
    )

    def r(v):
        return float(np.sqrt(np.mean(v**2)))

    ph = (
        per.groupby("halo")
        .agg(
            snap=("snap", "first"),
            rms_ols=("res_ols", r),
            rms_const=("res_const", r),
            rms_disc=("res_disc", r),
            rms_ridge_mp_rich=("res_ridge_mp_rich", r),
            rms_ridge_mp_rich_disc=("res_ridge_mp_rich_disc", r),
            bias_ols=("res_ols", "mean"),
            within_sd_ols=("res_ols", "std"),
            dm_mean=("dm_vphi", "mean"),
            st_mean=("st_vphi", "mean"),
        )
        .reset_index()
    )
    ph = ph.merge(host, on=["halo", "snap"], how="left")
    ph["role"] = [cfg[h]["role"] for h in ph.halo]
    out = {
        "hosts_improved_by_stars": int(np.sum(ph.rms_ols < ph.rms_const)),
        "hosts_improved_vs_disc_baseline": int(np.sum(ph.rms_ols < ph.rms_disc)),
    }
    spear = {}
    for c in (
        "dm_ball_vphi_azstd",
        "dm_torus_bulk_inplane",
        "sat_tidal",
        "axis_tilt_5_vs_10kpc_deg",
        "vel_offset_dm10",
        "a",
    ):
        res = stats.spearmanr(ph.rms_ols, ph[c])
        spear[c] = {"rho": float(res.statistic), "p": float(res.pvalue)}
    keep = ~ph.halo.isin([7, 19, 30])
    res = stats.spearmanr(ph.rms_ols[keep], ph.dm_ball_vphi_azstd[keep])
    spear["dm_ball_vphi_azstd_without_au7_19_30"] = {"rho": float(res.statistic), "p": float(res.pvalue)}
    out["spearman_rms_ols_vs_diagnostics"] = spear
    thr = {}
    for t in (6.0, 8.0, 10.0, 12.0, 15.0):
        pert = ph.dm_ball_vphi_azstd >= t
        thr[f"{t:g}"] = {
            "n_perturbed": int(pert.sum()),
            "rms_ols_calm": float(np.sqrt(np.mean(ph.rms_ols[~pert] ** 2))),
            "rms_const_calm": float(np.sqrt(np.mean(ph.rms_const[~pert] ** 2))),
            "rms_ols_perturbed": float(np.sqrt(np.mean(ph.rms_ols[pert] ** 2))) if pert.any() else None,
            "rms_const_perturbed": float(np.sqrt(np.mean(ph.rms_const[pert] ** 2))) if pert.any() else None,
            "perturbed_hosts": [int(h) for h in ph.halo[pert]],
        }
    out["calm_vs_perturbed_by_threshold"] = thr
    sq = (ph.rms_ols**2).to_numpy()
    out["share_of_squared_error_au7_19_30"] = float(sq[ph.halo.isin([7, 19, 30]).to_numpy()].sum() / sq.sum())
    return ph, out


# ================================================================================ main
def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-boot", type=int, default=1000)
    ap.add_argument("--n-perm", type=int, default=5000)
    ap.add_argument("--fast", action="store_true", help="skip the slow nested-model bootstrap and the ML grid")
    ap.add_argument("--out", default=str(ROOT / "results"), help="output directory (CI writes to a scratch copy)")
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    summary: dict = {
        "settings": {
            "n_boot": args.n_boot,
            "n_boot_nested_ridge": 0 if args.fast else max(args.n_boot // 5, 100),
            "n_perm": args.n_perm,
            "fast": args.fast,
        }
    }
    data = {}

    for convention, scaled in (("scaled_220", True), ("raw", False)):
        obs, host, cfg = load(scaled)
        d = attach_control(subset(obs, cfg), obs)
        data[convention] = (d, host, cfg, obs)
        y, g, x = d.dm_vphi.to_numpy(float), d.halo.to_numpy(), d.st_vphi.to_numpy(float)
        print(f"\n=== {convention}: {d.halo.nunique()} galaxies, {len(d)} observers ===", flush=True)
        zoo = model_zoo(len(FEATURES["mp_rich_disc"]))
        if convention == "raw":
            zoo = {
                k: v
                for k, v in zoo.items()
                if k
                in (
                    "SHM (no rotation)",
                    "Training mean (no stars)",
                    "Stars = DM (identity)",
                    "Disc only: OLS(v_c, disc v_phi)",
                    "Control: OLS(<v_phi>, -1<=[Fe/H]<-0.5)",
                    "OLS(<v_phi>_MP)",
                    "Ridge(MP moments)",
                )
            }
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", ConvergenceWarning)
            table, preds = evaluate(d, zoo=zoo)
        n_conv = sum(issubclass(w_.category, ConvergenceWarning) for w_ in caught)
        slope, icpt = M.fit_linear(x, y)
        s = {
            "n_hosts": int(d.halo.nunique()),
            "n_rows": int(len(d)),
            "pearson_r_rows": float(np.corrcoef(x, y)[0, 1]),
            "slope": slope,
            "intercept": icpt,
            "host_mean_r": float(np.corrcoef(d.groupby("halo").st_vphi.mean(), d.groupby("halo").dm_vphi.mean())[0, 1]),
            "models": table.set_index("model")[["logo_rms", "logo_bias"]].to_dict("index"),
            "slope_bootstrap": slope_bootstrap(d),
            "median_n_star": float(d.st_n.median()),
            "convergence_warnings_model_table": int(n_conv),
        }
        s["particle_noise_floor_approx"] = noise_floor(d, slope)
        s["rms_after_quadrature_noise_subtraction_approx"] = float(
            np.sqrt(max(s["models"]["OLS(<v_phi>_MP)"]["logo_rms"] ** 2 - s["particle_noise_floor_approx"] ** 2, 0.0))
        )
        s.update(structure_diagnostics(d, host))
        Xm = d[FEATURES["mp_mean"]].to_numpy(float)
        s["jackknife_se_ols"] = jackknife_rms_se(M.ols(), Xm, y, g)
        s["jackknife_se_constant"] = jackknife_rms_se(M.constant(), Xm, y, g)
        print("  permutation tests ...", flush=True)
        roles = {h: cfg[h]["role"] for h in cfg}
        s["permutation"], nulls = permutation_tests(d, roles, args.n_perm)
        np.savez_compressed(out / f"permutation_nulls_{convention}.npz", **nulls)
        if convention == "scaled_220":
            s["harmonic_decomposition"] = harmonic_decomposition(d)
            pd.DataFrame(
                {
                    "halo": d.halo,
                    "snap": d.snap,
                    "obs": d.obs,
                    "y_true": y,
                    "x_star": x,
                    **{f"pred::{k}": v for k, v in preds.items()},
                }
            ).to_csv(out / "logo_predictions.csv", index=False, float_format="%.5g")
            # ---- paired galaxy bootstrap with saved draws
            print("  galaxy bootstrap ...", flush=True)
            cols = FEATURES["mp_mean"] + FEATURES["disc"] + FEATURES["mp_rich"][1:] + FEATURES["ctl_rich"]
            Xa = d[cols].to_numpy(float)
            i_mp, i_disc, i_ctl = [0], [1, 2], [cols.index("ctl_st_vphi")]
            i_rich = [cols.index(c) for c in FEATURES["mp_rich"]]
            i_ctl_rich = [cols.index(c) for c in FEATURES["ctl_rich"]]
            fps = {
                "zero": on_columns(M.zero(), i_mp),
                "constant": on_columns(M.constant(), i_mp),
                "identity": on_columns(M.identity(0), i_mp),
                "disc_ols": on_columns(M.ols(), i_disc),
                "control_ols": on_columns(M.ols(), i_ctl),
                "ols": on_columns(M.ols(), i_mp),
            }
            bs = grouped_bootstrap(fps, Xa, y, g, n_boot=args.n_boot, seed=20261212)
            boot_save = {f"rms_{k}": v for k, v in bs.items() if k != "draws"} | {"draws": bs["draws"]}
            s["bootstrap"] = {k: pct(v) for k, v in bs.items() if k != "draws"}
            s["bootstrap_paired_differences"] = {
                "constant_minus_ols": pct(bs["constant"] - bs["ols"])
                | {"fraction_positive": float(np.mean(bs["constant"] > bs["ols"]))},
                "disc_minus_ols": pct(bs["disc_ols"] - bs["ols"])
                | {"fraction_positive": float(np.mean(bs["disc_ols"] > bs["ols"]))},
                "control_minus_ols": pct(bs["control_ols"] - bs["ols"])
                | {"fraction_positive": float(np.mean(bs["control_ols"] > bs["ols"]))},
            }
            if not args.fast:
                nb = max(args.n_boot // 5, 100)
                bs2 = grouped_bootstrap(
                    {
                        "ols": on_columns(M.ols(), i_mp),
                        "ridge_mp_rich": on_columns(M.ridge_nested(), i_rich),
                        "control_ridge": on_columns(M.ridge_nested(), i_ctl_rich),
                    },
                    Xa,
                    y,
                    g,
                    n_boot=nb,
                    seed=20261213,
                )
                s["bootstrap"]["ridge_mp_rich"] = pct(bs2["ridge_mp_rich"])
                s["bootstrap"]["control_ridge"] = pct(bs2["control_ridge"])
                s["bootstrap_paired_differences"]["ridge_minus_ols"] = pct(bs2["ridge_mp_rich"] - bs2["ols"]) | {
                    "fraction_ridge_better": float(np.mean(bs2["ridge_mp_rich"] < bs2["ols"])),
                    "n_boot": nb,
                }
                s["bootstrap_paired_differences"]["control_ridge_minus_ols"] = pct(
                    bs2["control_ridge"] - bs2["ols"]
                ) | {"fraction_positive": float(np.mean(bs2["control_ridge"] > bs2["ols"])), "n_boot": nb}
                s["bootstrap_paired_differences"]["control_ridge_minus_ridge_mp_rich"] = pct(
                    bs2["control_ridge"] - bs2["ridge_mp_rich"]
                ) | {"fraction_positive": float(np.mean(bs2["control_ridge"] > bs2["ridge_mp_rich"])), "n_boot": nb}
                boot_save |= {
                    "rms_ridge_mp_rich_nested": bs2["ridge_mp_rich"],
                    "rms_control_ridge_nested": bs2["control_ridge"],
                    "rms_ols_nested": bs2["ols"],
                    "draws_nested": bs2["draws"],
                }
            np.savez_compressed(out / "bootstrap_draws.npz", **boot_save)
            # ---- empirical cross-validated residual intervals
            print("  cross-validated residual intervals ...", flush=True)
            s["intervals"] = {}
            for name, fs, fp in (
                ("ols", "mp_mean", M.ols()),
                ("constant", "mp_mean", M.constant()),
                ("disc_ols", "disc", M.ols()),
                ("ridge_mp_rich", "mp_rich", M.ridge_nested()),
            ):
                for alpha in (0.32, 0.10):
                    ci = cv_residual_intervals(fp, d[FEATURES[fs]].to_numpy(float), y, g, alpha=alpha)
                    s["intervals"][f"{name}_{int(round(100 * (1 - alpha)))}"] = {
                        k: ci[k]
                        for k in (
                            "coverage",
                            "mean_half_width",
                            "half_width_range",
                            "galaxies_all_observers_covered",
                            "galaxies_no_observer_covered",
                        )
                    } | {"per_galaxy_coverage": {str(k): v for k, v in ci["per_galaxy_coverage"].items()}}
            # ---- per galaxy, sensitivity
            ph, ph_summ = per_host_block(d, preds, host, cfg)
            ph.to_csv(out / "per_host.csv", index=False, float_format="%.5g")
            s.update(ph_summ)
            # ---- model comparison table with bootstrap percentiles
            boot_names = {
                "SHM (no rotation)": "zero",
                "Training mean (no stars)": "constant",
                "Stars = DM (identity)": "identity",
                "Disc only: OLS(v_c, disc v_phi)": "disc_ols",
                "Control: OLS(<v_phi>, -1<=[Fe/H]<-0.5)": "control_ols",
                "Control: ridge(moments, -1<=[Fe/H]<-0.5)": "control_ridge",
                "OLS(<v_phi>_MP)": "ols",
                "Ridge(MP moments)": "ridge_mp_rich",
            }
            mc = table.copy()
            for q in ("p2.5", "p16", "p84", "p97.5"):
                mc[f"boot_{q}"] = [s["bootstrap"].get(boot_names.get(m, ""), {}).get(q, np.nan) for m in mc.model]
            mc.to_csv(out / "model_comparison.csv", index=False, float_format="%.5g")
            configuration_matrix(s, cfg).to_csv(out / "configuration_matrix.csv", index=False, float_format="%.4g")
            summary["velocity_zero_offsets_raw_kms"] = velocity_zero_offsets(
                pd.read_csv(ROOT / "data" / "derived" / "host_table.csv"), cfg
            )
        summary[convention] = s
        print(
            json.dumps(
                {k: v for k, v in s.items() if k in ("slope", "pearson_r_rows", "permutation")}, indent=1, default=float
            )[:2000],
            flush=True,
        )

    d_s, host_s, cfg, obs_s = data["scaled_220"]
    d_r = data["raw"][0]
    pd.DataFrame(delete_sensitivity(d_s, d_r)).to_csv(out / "sensitivity.csv", index=False, float_format="%.5g")

    # ------------------------------------------------------------------ matched ML grid
    if not args.fast:
        print("\n=== matched ML grid ===", flush=True)
        y, g = d_s.dm_vphi.to_numpy(float), d_s.halo.to_numpy()
        grid = []
        with warnings.catch_warnings(record=True) as caught_grid:
            warnings.simplefilter("always", ConvergenceWarning)
            for fam in (
                "linear (OLS / nested ridge)",
                "GP, linear + RBF",
                "GP, RBF only",
                "gradient boosting (nested)",
                "random forest (nested)",
            ):
                for fs in ("mp_mean", "mp_rich", "mp_rich_disc"):
                    X = d_s[FEATURES[fs]].to_numpy(float)
                    p = logo_predict(matched_family(fam, X.shape[1]), X, y, g)
                    keep = ~d_s.halo.isin([7, 19]).to_numpy()
                    yk, gk = y[keep], g[keep]
                    pk = logo_predict(matched_family(fam, X.shape[1]), X[keep], yk, gk)
                    grid.append(
                        {
                            "family": fam,
                            "features": fs,
                            "n_features": X.shape[1],
                            "logo_rms": host_rms(y - p, g),
                            "logo_rms_without_au7_au19": host_rms(yk - pk, gk),
                        }
                    )
                    print(
                        f"  {fam:30s} {fs:13s} {grid[-1]['logo_rms']:6.2f}  (without Au-7/19: "
                        f"{grid[-1]['logo_rms_without_au7_au19']:6.2f})",
                        flush=True,
                    )
        summary["convergence_warnings_matched_grid"] = int(
            sum(issubclass(w_.category, ConvergenceWarning) for w_ in caught_grid)
        )
        pd.DataFrame(grid).to_csv(out / "matched_grid.csv", index=False, float_format="%.4g")

    # ------------------------------------------------------------------ robustness grid
    print("\n=== robustness ===", flush=True)
    rob = []
    variants = [("selection", s_, "stars10", "primary", "dm_vphi") for s_ in sorted(obs_s.selection.unique())]
    variants += [
        ("frame", "standard", f_, "primary", "dm_vphi") for f_ in sorted(obs_s.frame.unique()) if f_ != "stars10"
    ]
    variants += [
        ("target", "standard", "stars10", "primary", t_) for t_ in ("dm_vphi_r15", "dm_vphi_r40", "dm_vphi_median")
    ]
    variants += [("epochs", "standard", "stars10", "all", "dm_vphi")]
    for kind, sel, fr, ep, tgt in variants:
        d = subset(obs_s, cfg, sel, fr, ep).dropna(subset=["st_vphi", tgt])
        if ep == "primary" and (d.halo.nunique() != len(cfg) or len(d) != 8 * len(cfg)):
            raise RuntimeError(f"variant {kind}/{sel}/{fr}/{tgt}: incomplete primary sample ({len(d)} rows)")
        y, g, x = d[tgt].to_numpy(float), d.halo.to_numpy(), d.st_vphi.to_numpy(float)
        w = 1.0 / d.groupby("halo").halo.transform("count").to_numpy()  # equal total weight per galaxy
        sl, ic, rw = weighted_fit(x, y, w)
        rob.append(
            {
                "kind": kind,
                "selection": sel,
                "frame": fr,
                "epochs": ep,
                "target": tgt,
                "n_hosts": int(d.halo.nunique()),
                "n_rows": int(len(d)),
                "min_rows_per_host": int(d.groupby("halo").size().min()),
                "slope": sl,
                "intercept": ic,
                "pearson_r": rw,
                "logo_rms_ols": host_rms(y - logo_wls_1d(x, y, g, w), g),
                "logo_rms_constant": host_rms(y - logo_const(y, g, w), g),
                "logo_rms_ols_row_weighted": host_rms(y - logo_wls_1d(x, y, g), g),
                "median_n_star": float(d.st_n.median()),
            }
        )
        print(
            f"  {kind:9s} {sel:22s} {fr:14s} {ep:7s} {tgt:15s} slope={sl:.2f} "
            f"LOGO {rob[-1]['logo_rms_ols']:.2f} vs {rob[-1]['logo_rms_constant']:.2f}",
            flush=True,
        )
    pd.DataFrame(rob).to_csv(out / "robustness.csv", index=False, float_format="%.5g")

    # --------------------------------------------- epoch transfer (train primary, test others)
    d_all = subset(obs_s, cfg, epochs="all")
    prim = {(h, c["primary_snap"]) for h, c in cfg.items()}
    is_p = np.array([(h, s_) in prim for h, s_ in zip(d_all.halo, d_all.snap, strict=True)])
    y, g, X = d_all.dm_vphi.to_numpy(float), d_all.halo.to_numpy(), d_all[["st_vphi"]].to_numpy(float)
    pred, predc = np.full(len(y), np.nan), np.full(len(y), np.nan)
    for h in np.unique(g):
        tr, te = is_p & (g != h), (~is_p) & (g == h)
        if te.any():
            pred[te] = M.ols()(X[tr], y[tr], g[tr], X[te])
            predc[te] = M.constant()(X[tr], y[tr], g[tr], X[te])
    te = ~is_p
    summary["epoch_transfer"] = {
        "n_hosts": int(len(np.unique(g[te]))),
        "n_rows": int(te.sum()),
        "logo_rms_ols": host_rms(y[te] - pred[te], g[te]),
        "logo_rms_constant": host_rms(y[te] - predc[te], g[te]),
        "max_redshift": float(1 / d_all.a.min() - 1),
    }

    # --------------------------------------------------------- exact learning curve
    print("\n=== exact learning curve ===", flush=True)
    exact_learning_curve(d_s).to_csv(out / "learning_curve.csv", index=False, float_format="%.5g")

    dump_json(out / "summary.json", summary)
    print(f"\nwrote {out}", flush=True)


if __name__ == "__main__":
    main()
