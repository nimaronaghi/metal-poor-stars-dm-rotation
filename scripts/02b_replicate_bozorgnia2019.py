"""Step 2b: the distribution-level test of Bozorgnia et al. (2019) applied to our 17 galaxies.

Configuration of that paper (arXiv:1811.11763 v2, Secs. 2-4) and how it is followed here:

* Solar region: torus 7 <= R <= 9 kpc, |z| <= 2 kpc, for stars and dark matter alike  -> same.
* Velocity zero: dark-matter shrinking-sphere centre (5 per cent steps down to 1000 particles)
  -> same algorithm, but started at 25 kpc around the potential minimum instead of at R200,
  because the compact catalogues only keep particles within 25 kpc (the converged centre is
  reported alongside its offset from the potential minimum).
* Disc axis: angular momentum of the host's stars within 10 kpc -> same (host-bound stars).
* Stars: only those bound to the host (satellite stars excluded); dark matter: all particles
  -> same, membership from the Subfind ordering (``scripts/01b_host_membership.py``).
* Populations: [Fe/H] < -1, -2, -3 with [alpha/Fe] > 0.2, where [alpha/Fe] is the mean of
  [O/Fe], [Mg/Fe] and [Si/Fe] (their Eq. 3.1); the same without the alpha cut (their App. A);
  stars formed within 1 and 3 Gyr of the Big Bang -> same.
* Statistic: two-sample KS tests of v_R, v_phi and v_z, rejected at p < 0.05; no rescaling -> same.

Differences that remain: level-4 instead of level-3 resolution, 17 galaxies at the epochs of
``config/hosts.json`` instead of six at z = 0 (four host identities overlap: Au-6, 21, 23, 27).

What that paper did not compute is added for the same samples: mean v_phi of stars and dark
matter and their relation across galaxies. A sample-size sensitivity study records how often the
KS test rejects when stars are drawn, in smaller numbers, from the [Fe/H] < -1 population, whose
distribution is rejected in every galaxy at full size (a specified alternative, not the power
against each population's own alternative).

Writes ``data/derived/replication_2019*.csv`` and ``results/replication_2019_summary.json``.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from dmtracers.catalogue import check_catalogues, load_catalogue  # noqa: E402
from dmtracers.chemistry import alpha_fe, fe_h  # noqa: E402
from dmtracers.frames import (  # noqa: E402
    GalaxyFrame,
    _orthonormal_basis,
    circular_speed_profile,
    cylindrical,
    shrinking_sphere,
)
from dmtracers.observers import _seed  # noqa: E402
from dmtracers.report import dump_json  # noqa: E402
from dmtracers.units import cosmic_time_gyr  # noqa: E402

N_GRID = (10, 20, 40, 80, 160, 320, 640)


def frame_2019(cat: dict, bound: np.ndarray) -> tuple[GalaxyFrame, np.ndarray, dict]:
    """Galaxy frame with the DM shrinking-sphere velocity zero and the host-star spin axis."""
    c, v0, r_fin, n_fin = shrinking_sphere(cat["dm_pos"].astype(float), cat["dm_vel"].astype(float))
    real = cat["star_a_form"] > 0
    spos = cat["star_pos"][real].astype(float) - c
    inner = (np.linalg.norm(spos, axis=1) < 10.0) & bound
    m = cat["star_mass"][real].astype(float)
    L = np.sum(np.cross(spos[inner], cat["star_vel"][real][inner].astype(float) - v0) * m[inner, None], axis=0)
    r, vc = circular_speed_profile(cat)
    info = {"centre_offset_kpc": float(np.linalg.norm(c)), "final_radius_kpc": r_fin, "final_n": n_fin}
    return GalaxyFrame(origin_vel=v0, basis=_orthonormal_basis(L), vc_profile_r=r, vc_profile=vc), c, info


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--catalogues", default=str(ROOT / "cache" / "catalogues"))
    ap.add_argument("--membership", default=str(ROOT / "cache" / "membership"))
    args = ap.parse_args()
    cfg = json.loads((ROOT / "config" / "hosts.json").read_text())["hosts"]
    check_catalogues(sorted(Path(args.catalogues).glob("au*_s*.npz")), cfg, primary_only=True)
    rows, power, frames = [], [], []
    for h in cfg:
        key = f"au{h['halo']:02d}_s{h['primary_snap']:03d}"
        cat = load_catalogue(Path(args.catalogues) / f"{key}.npz")
        meta = cat["meta"]
        real = cat["star_a_form"] > 0
        host_ids = np.load(Path(args.membership) / f"{key}_host_star_ids.npy")
        bound = np.isin(cat["star_ids"][real], host_ids)
        fr, c, info = frame_2019(cat, bound)
        dpos, dvel = fr.to_galaxy(cat["dm_pos"].astype(float) - c, cat["dm_vel"].astype(float))
        spos, svel = fr.to_galaxy(cat["star_pos"][real].astype(float) - c, cat["star_vel"][real].astype(float))
        Rd, _, vd = cylindrical(dpos, dvel)
        Rs, _, vs = cylindrical(spos, svel)
        dmm = (Rd >= 7) & (Rd <= 9) & (np.abs(dpos[:, 2]) <= 2)
        torus = (Rs >= 7) & (Rs <= 9) & (np.abs(spos[:, 2]) <= 2)
        metals = cat["star_metals"][real]
        feh, afe = fe_h(metals), alpha_fe(metals)
        t_form = cosmic_time_gyr(cat["star_a_form"][real].astype(float), meta["omega_m"], meta["h"])
        pops = {
            "[Fe/H]<-1, [a/Fe]>0.2": (feh < -1) & (afe > 0.2),
            "[Fe/H]<-2, [a/Fe]>0.2": (feh < -2) & (afe > 0.2),
            "[Fe/H]<-3, [a/Fe]>0.2": (feh < -3) & (afe > 0.2),
            "[Fe/H]<-1": feh < -1,
            "[Fe/H]<-2": feh < -2,
            "[Fe/H]<-3": feh < -3,
            "T_form<1 Gyr": t_form < 1.0,
            "T_form<3 Gyr": t_form < 3.0,
        }
        frames.append({"halo": h["halo"], **info, "torus_bound_fraction": float(bound[torus].mean())})
        for stars, member in (("host_bound", bound), ("all", np.ones_like(bound))):
            pool = np.flatnonzero(torus & member & (feh < -1))  # known to differ from the DM (17/17)
            for name, msk in pops.items():
                s = torus & member & msk
                row = {
                    "halo": h["halo"],
                    "snap": h["primary_snap"],
                    "a": meta["a"],
                    "role": h["role"],
                    "stars": stars,
                    "population": name,
                    "n_star": int(s.sum()),
                    "n_dm": int(dmm.sum()),
                    "dm_vphi_mean": float(vd[dmm, 1].mean()),
                }
                for j, comp in enumerate(("v_R", "v_phi", "v_z")):
                    if s.sum() >= 5:
                        ks = stats.ks_2samp(vd[dmm, j], vs[s, j])
                        row[f"{comp}_ks_p"], row[f"{comp}_ks_D"] = float(ks.pvalue), float(ks.statistic)
                    else:
                        row[f"{comp}_ks_p"], row[f"{comp}_ks_D"] = np.nan, np.nan
                # sample-size sensitivity under the specified alternative "stars drawn from the
                # [Fe/H] < -1 population": rejection rate of KS(v_phi) at this n
                if 5 <= s.sum() < len(pool):
                    rng = np.random.default_rng(_seed(h["halo"], stars, name))
                    rej = [
                        stats.ks_2samp(vd[dmm, 1], vs[rng.choice(pool, s.sum(), replace=False), 1]).pvalue < 0.05
                        for _ in range(200)
                    ]
                    row["v_phi_rejection_rate_mp_alternative"] = float(np.mean(rej))
                else:
                    row["v_phi_rejection_rate_mp_alternative"] = np.nan
                row["st_vphi_mean"] = float(vs[s, 1].mean()) if s.sum() else np.nan
                row["st_vphi_sem"] = float(vs[s, 1].std() / np.sqrt(s.sum())) if s.sum() > 1 else np.nan
                rows.append(row)
            if stars == "host_bound":
                rng = np.random.default_rng(_seed(h["halo"], "sample-size grid"))
                for n in N_GRID:
                    if n < len(pool):
                        rej = [
                            stats.ks_2samp(vd[dmm, 1], vs[rng.choice(pool, n, replace=False), 1]).pvalue < 0.05
                            for _ in range(200)
                        ]
                        power.append(
                            {"halo": h["halo"], "n": n, "pool_size": len(pool), "rejection_rate": float(np.mean(rej))}
                        )
        print(
            f"Au-{h['halo']:2d}: shrinking-sphere centre {info['centre_offset_kpc']:.2f} kpc from the potential "
            f"minimum (final r = {info['final_radius_kpc']:.2f} kpc); host-bound fraction of torus stars "
            f"{frames[-1]['torus_bound_fraction']:.3f}",
            flush=True,
        )
    df = pd.DataFrame(rows)
    df.to_csv(ROOT / "data" / "derived" / "replication_2019.csv", index=False, float_format="%.6g")
    pd.DataFrame(power).to_csv(
        ROOT / "data" / "derived" / "replication_2019_power.csv", index=False, float_format="%.4g"
    )
    pd.DataFrame(frames).to_csv(
        ROOT / "data" / "derived" / "replication_2019_frames.csv", index=False, float_format="%.4g"
    )
    summ = {}
    for (stars, name), g in df.groupby(["stars", "population"], sort=False):
        ok = g.st_vphi_mean.notna() & (g.n_star >= 5)
        rej = {
            c: f"{int((g[f'{c}_ks_p'] < 0.05).sum())}/{int(g[f'{c}_ks_p'].notna().sum())}"
            for c in ("v_R", "v_phi", "v_z")
        }
        x, y = g.st_vphi_mean[ok].to_numpy(), g.dm_vphi_mean[ok].to_numpy()
        sem2 = float(np.nanmean(g.st_vphi_sem[ok].to_numpy() ** 2)) if ok.sum() > 3 else np.nan
        reliability = 1.0 - sem2 / float(np.var(x)) if ok.sum() > 3 else np.nan
        rr = g.v_phi_rejection_rate_mp_alternative.dropna()
        ov = g[g.halo.isin([6, 21, 23, 27]) & g.v_phi_ks_p.notna()]
        summ.setdefault(stars, {})[name] = {
            "rejected": rej,
            "n_galaxies_with_5_stars": int(ok.sum()),
            "median_n_star": float(g.n_star.median()),
            "n_star_range": [int(g.n_star.min()), int(g.n_star.max())],
            "median_v_phi_ks_D": float(g.v_phi_ks_D.median()),
            "rejection_rate_mp_alternative": {
                "n_galaxies": int(len(rr)),
                "median": float(rr.median()) if len(rr) >= 5 else None,
                "p16": float(rr.quantile(0.16)) if len(rr) >= 5 else None,
                "p84": float(rr.quantile(0.84)) if len(rr) >= 5 else None,
            },
            "faster_than_dm": f"{int((x > y).sum())}/{int(ok.sum())}",
            "cross_galaxy_r_of_means": float(np.corrcoef(x, y)[0, 1]) if ok.sum() > 3 else None,
            "cross_galaxy_slope": float(np.polyfit(x, y, 1)[0]) if ok.sum() > 3 else None,
            # classical errors-in-variables check: share of the stellar-mean variance that is sampling noise
            "reliability_of_stellar_means_approx": reliability if ok.sum() > 3 else None,
            "slope_corrected_for_sampling_noise_approx": float(np.polyfit(x, y, 1)[0]) / reliability
            if ok.sum() > 3 and reliability > 0
            else None,
            "overlap_hosts_v_phi_rejected": f"{int((ov.v_phi_ks_p < 0.05).sum())}/{len(ov)}",
        }
        s_ = summ[stars][name]
        print(
            f"  {stars:10s} {name:22s} N*~{s_['median_n_star']:6.0f} v_R {rej['v_R']:>6s} v_phi {rej['v_phi']:>6s} "
            f"v_z {rej['v_z']:>6s} | overlap hosts {s_['overlap_hosts_v_phi_rejected']} | stars faster "
            f"{s_['faster_than_dm']:>6s} | r={s_['cross_galaxy_r_of_means']} slope={s_['cross_galaxy_slope']}"
        )
    (ROOT / "results").mkdir(exist_ok=True)
    dump_json(ROOT / "results" / "replication_2019_summary.json", summ)


if __name__ == "__main__":
    main()
