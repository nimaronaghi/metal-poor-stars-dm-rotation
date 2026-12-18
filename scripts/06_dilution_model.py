"""Step 6: a two-parameter phenomenological mixture for the local DM v_phi distribution.

Model ("co-moving fraction"): in the Solar torus of every galaxy,

    p_DM(v_phi) = f * p_MP(v_phi) + (1 - f) * N(v_phi | 0, sigma_0),

i.e. a fraction f of material distributed like the metal-poor stars plus a non-rotating Gaussian.
Both f and sigma_0 are fitted to the *true* DM distribution of each galaxy (two parameters per
galaxy), so this is a descriptive decomposition, not a prediction and not an identification of
accreted material (no particle-origin information enters). It is compared on equal terms with a
single Gaussian whose mean and dispersion are fitted (also two parameters), using

* the log-likelihood of held-out DM particles (fit on even, evaluate on odd particle indices),
* the Wasserstein-1 distance between the empirical DM distribution and each fitted CDF.

If f < 1 the full distributions must differ (the Bozorgnia et al. 2019 result) while the means
scale as <v_phi>_DM = f <v_phi>_MP; note that the cross-galaxy OLS slope of <v_phi>_DM on
<v_phi>_MP is not in general equal to the typical f.

    python scripts/06_dilution_model.py --catalogues cache/catalogues
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from dmtracers.catalogue import check_catalogues, load_catalogue  # noqa: E402
from dmtracers.distributions import torus_mask  # noqa: E402
from dmtracers.observers import HostKinematics  # noqa: E402
from dmtracers.report import dump_json  # noqa: E402

GRID = np.linspace(-800.0, 800.0, 3201)
DG = GRID[1] - GRID[0]


def weighted_kde(x: np.ndarray, w: np.ndarray, grid: np.ndarray) -> tuple[np.ndarray, float]:
    """Gaussian KDE of weighted samples, bandwidth from Silverman's normal-reference rule (1.06 sd n^-1/5)."""
    neff = w.sum() ** 2 / np.sum(w**2)
    mu = np.average(x, weights=w)
    sd = np.sqrt(np.average((x - mu) ** 2, weights=w))
    bw = 1.06 * sd * neff ** (-0.2)
    dens = np.zeros_like(grid)
    for xi, wi in zip(x, w, strict=True):
        dens += wi * np.exp(-0.5 * ((grid - xi) / bw) ** 2)
    dens /= w.sum() * bw * np.sqrt(2 * np.pi)
    return dens, float(bw)


def mixture_nll(theta, v, p_mp_grid):
    f = 1 / (1 + np.exp(-theta[0]))
    s0 = np.exp(theta[1])
    p = f * (np.interp(v, GRID, p_mp_grid) + 1e-12) + (1 - f) * stats.norm.pdf(v, 0.0, s0)
    return -np.sum(np.log(p))


def fit_mixture(v: np.ndarray, p_mp_grid: np.ndarray) -> dict:
    res = optimize.minimize(
        mixture_nll,
        x0=[0.0, np.log(np.std(v))],
        args=(v, p_mp_grid),
        method="Nelder-Mead",
        options={"xatol": 1e-7, "fatol": 1e-7, "maxiter": 6000},
    )
    f = float(1 / (1 + np.exp(-res.x[0])))
    # joint Hessian in (logit f, log sigma_0) by central differences; delta method for f
    h = 1e-3
    H = np.zeros((2, 2))
    for i in range(2):
        for j in range(2):
            e_i, e_j = np.eye(2)[i] * h, np.eye(2)[j] * h
            H[i, j] = (
                mixture_nll(res.x + e_i + e_j, v, p_mp_grid)
                - mixture_nll(res.x + e_i - e_j, v, p_mp_grid)
                - mixture_nll(res.x - e_i + e_j, v, p_mp_grid)
                + mixture_nll(res.x - e_i - e_j, v, p_mp_grid)
            ) / (4 * h * h)
    cov = np.linalg.inv(H)
    return {
        "f": f,
        "sigma0": float(np.exp(res.x[1])),
        "f_se_joint": float(f * (1 - f) * np.sqrt(cov[0, 0])),
        "f_se_conditional": float(f * (1 - f) / np.sqrt(H[0, 0])),
        "converged": bool(res.success),
    }


def w1_to_cdf(samples: np.ndarray, cdf_on_grid: np.ndarray) -> float:
    """Wasserstein-1 distance between an empirical sample and a CDF tabulated on GRID."""
    emp = np.searchsorted(np.sort(samples), GRID, side="right") / len(samples)
    return float(np.sum(np.abs(emp - cdf_on_grid)) * DG)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--catalogues", default=str(ROOT / "cache" / "catalogues"))
    args = ap.parse_args()
    cfg = json.loads((ROOT / "config" / "hosts.json").read_text())["hosts"]
    check_catalogues(sorted(Path(args.catalogues).glob("au*_s*.npz")), cfg, primary_only=True)
    rows, curves = [], {"grid": GRID, "hist_edges": np.arange(-600.0, 620.0, 20.0)}
    for h in cfg:
        hk = HostKinematics.from_catalogue(
            load_catalogue(Path(args.catalogues) / f"au{h['halo']:02d}_s{h['primary_snap']:03d}.npz")
        )
        s = 220.0 / hk.vc8
        dm = hk.dm_cyl[torus_mask(hk.dm_pos, z_max=2.0), 1] * s
        mp = torus_mask(hk.st_pos, z_max=2.0) & (hk.st_feh < -1.0)
        v_mp, w_mp = hk.st_cyl[mp, 1] * s, hk.st_lum_v[mp]
        p_mp, bw = weighted_kde(v_mp, w_mp, GRID)
        fit = fit_mixture(dm, p_mp)
        # held-out comparison with an equally flexible single Gaussian
        train, test = dm[0::2], dm[1::2]
        fit_tr = fit_mixture(train, p_mp)
        ll_mix = -mixture_nll([np.log(fit_tr["f"] / (1 - fit_tr["f"])), np.log(fit_tr["sigma0"])], test, p_mp) / len(
            test
        )
        ll_gau = float(np.mean(stats.norm.logpdf(test, train.mean(), train.std())))
        # Wasserstein-1 from the fitted CDFs (full sample)
        cdf_mp = np.cumsum(p_mp) * DG
        cdf_mix = fit["f"] * cdf_mp + (1 - fit["f"]) * stats.norm.cdf(GRID, 0.0, fit["sigma0"])
        cdf_gau = stats.norm.cdf(GRID, dm.mean(), dm.std())
        key = f"au{h['halo']:02d}"
        curves[f"{key}_dm_hist"] = np.histogram(dm, curves["hist_edges"], density=True)[0]
        curves[f"{key}_mp_kde"] = p_mp
        curves[f"{key}_f_sigma0"] = np.array([fit["f"], fit["sigma0"]])
        curves[f"{key}_gauss"] = np.array([dm.mean(), dm.std()])
        rows.append(
            {
                "halo": h["halo"],
                "snap": h["primary_snap"],
                "role": h["role"],
                "n_dm": len(dm),
                "n_mp": int(mp.sum()),
                "kde_bandwidth": bw,
                "mean_dm": float(dm.mean()),
                "mean_mp": float(np.average(v_mp, weights=w_mp)),
                **fit,
                "ratio_of_means": float(dm.mean() / np.average(v_mp, weights=w_mp)),
                "w1_dm_vs_stars": w1_to_cdf(dm, cdf_mp),
                "w1_dm_vs_mixture": w1_to_cdf(dm, cdf_mix),
                "w1_dm_vs_gaussian": w1_to_cdf(dm, cdf_gau),
                "heldout_loglike_mixture": float(ll_mix),
                "heldout_loglike_gaussian": ll_gau,
            }
        )
        r = rows[-1]
        print(
            f"Au-{h['halo']:2d}: f = {r['f']:.2f} +- {r['f_se_joint']:.2f} (conv {r['converged']}), "
            f"W1 stars {r['w1_dm_vs_stars']:.1f} / mixture {r['w1_dm_vs_mixture']:.1f} / Gaussian "
            f"{r['w1_dm_vs_gaussian']:.1f}; held-out logL/particle mixture - Gaussian "
            f"{r['heldout_loglike_mixture'] - r['heldout_loglike_gaussian']:+.4f}",
            flush=True,
        )
    df = pd.DataFrame(rows)
    df.to_csv(ROOT / "results" / "dilution_fits.csv", index=False, float_format="%.5g")
    np.savez_compressed(ROOT / "results" / "dilution_curves.npz", **curves)
    dll = df.heldout_loglike_mixture - df.heldout_loglike_gaussian
    summ = {
        "median_f": float(df.f.median()),
        "f_p16": float(df.f.quantile(0.16)),
        "f_p84": float(df.f.quantile(0.84)),
        "torus_regression_slope": float(np.polyfit(df.mean_mp, df.mean_dm, 1)[0]),
        "median_w1_stars": float(df.w1_dm_vs_stars.median()),
        "median_w1_mixture": float(df.w1_dm_vs_mixture.median()),
        "median_w1_gaussian": float(df.w1_dm_vs_gaussian.median()),
        "galaxies_mixture_better_w1": int(np.sum(df.w1_dm_vs_mixture < df.w1_dm_vs_gaussian)),
        "galaxies_mixture_better_heldout_loglike": int(np.sum(dll > 0)),
        "median_heldout_loglike_difference_per_particle": float(dll.median()),
        "spearman_f_vs_ratio_of_means": float(stats.spearmanr(df.f, df.ratio_of_means).statistic),
        "all_converged": bool(df.converged.all()),
        "median_f_se_joint_over_conditional": float((df.f_se_joint / df.f_se_conditional).median()),
    }
    dump_json(ROOT / "results" / "dilution_summary.json", summ)
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
