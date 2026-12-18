"""Step 4: what does a better rotation estimate buy a xenon experiment?

For every mock observer (primary epochs, 220/v_c convention) the DM particles in the 2.5 kpc ball
are rotated into the observer's own Cartesian basis (radial, azimuthal, vertical at the observer).
All targets of this step are defined in that common basis, so every shifted distribution has
exactly the intended mean. The true halo integral eta(v_min) is compared with:

Oracle-shape sensitivity experiment (needs the true local distribution; not deployable):
* ``true shape, no rotation``            - mean azimuthal velocity set to zero;
* ``true shape, training-mean rotation`` - set to the leave-one-galaxy-out (LOGO) training mean;
* ``true shape, stellar rotation``       - set to the LOGO prediction from metal-poor stars.

Deployable model distributions:
* ``SHM``                                - Standard Halo Model (v0 = 220, v_esc = 544 km/s);
* ``stars as DM``                        - the observed metal-poor sample itself (identity hypothesis),
  with the same metallicity and velocity errors as the stellar features (``stars as DM (no errors)``:
  the same without errors);
* ``Gaussian: ...`` - an anisotropic Gaussian with rotation, truncated at 544 km/s (its parameters are
  therefore *pre-truncation* parameters), whose mean v_phi and three dispersions are LOGO predictions:
  ``training mean`` (all four from the training-galaxy average), ``disc only`` (from v_c and the
  metal-rich disc rotation), ``stellar rotation, training-mean dispersions`` (only the mean v_phi from
  the metal-poor stars: isolates the rotation calibration), ``stars only`` (all four from metal-poor
  stellar moments) and ``stars + disc`` (from stellar moments and disc observables);
* ``Gaussian: true moments`` / ``true mean vector and covariance`` - references for the family.
All Gaussian variants of one observer share the same standard-normal draws (common random numbers).

Figure of merit: the integrated spin-independent rate in a 5-40 keV xenon window (Helm form
factor) for m_chi = 10-1000 GeV, summarised by the galaxy-weighted RMS of the fractional error
R_model / R_true - 1, the median absolute fractional error and the number of zero-rate predictions.
Paired intervals resample galaxies' out-of-fold errors with the predictions held fixed; they do not
include the variance from refitting the moment models.

    python scripts/04_direct_detection.py --catalogues cache/catalogues
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from dmtracers import models as M  # noqa: E402
from dmtracers.catalogue import check_catalogues, load_catalogue  # noqa: E402
from dmtracers.halo_integral import eta_from_samples, rate_proxy, shm_eta, vmin_of_er  # noqa: E402
from dmtracers.observers import SELECTIONS, HostKinematics, observer_positions, selection_draws  # noqa: E402
from dmtracers.report import dump_json  # noqa: E402
from dmtracers.validation import host_rms, logo_predict  # noqa: E402

VMIN = np.arange(0.0, 1805.0, 5.0)  # covers every observer-frame DM speed (max ~1000 km/s)
MASSES = (10.0, 20.0, 30.0, 50.0, 100.0, 200.0, 500.0, 1000.0)
V_SUN_PEC = np.array([-11.1, 12.24, 7.25])  # (v_R, v_phi, v_z), Schoenrich et al. 2010, v_R outward-positive
V_C = 220.0
V_ESC = 544.0
STELLAR = ["st_vphi", "st_sigR", "st_sigphi", "st_sigz", "st_vphi_median"]
DISC = ["vc8", "disc_vphi"]


def observer_basis(pos: np.ndarray, cyl: np.ndarray, sun_phi: float) -> np.ndarray:
    """(v_R, v_phi, v_z) of particles in the observer's own Cartesian basis."""
    phi = np.arctan2(pos[:, 1], pos[:, 0])
    vx = cyl[:, 0] * np.cos(phi) - cyl[:, 1] * np.sin(phi)
    vy = cyl[:, 0] * np.sin(phi) + cyl[:, 1] * np.cos(phi)
    c, s = np.cos(sun_phi), np.sin(sun_phi)
    return np.column_stack((vx * c + vy * s, -vx * s + vy * c, cyl[:, 2]))


def shifted(v: np.ndarray, mean: np.ndarray, new_vphi: float) -> np.ndarray:
    """The same particles with their mean azimuthal velocity moved to ``new_vphi``."""
    return v + np.array([0.0, new_vphi - mean[1], 0.0])


def gaussian_samples(z: np.ndarray, mean: np.ndarray, cov: np.ndarray, vesc: float | None = V_ESC) -> np.ndarray:
    """Truncated Gaussian velocities from shared standard-normal draws ``z`` (common random numbers)."""
    v = mean + z @ np.linalg.cholesky(cov).T
    return v if vesc is None else v[np.linalg.norm(v, axis=1) < vesc]


GAUSSIANS = {  # name -> (source of the mean v_phi, source of the three dispersions)
    "Gaussian: training mean": ("training_mean", "training_mean"),
    "Gaussian: disc only": ("disc_only", "disc_only"),
    "Gaussian: stellar rotation, training-mean dispersions": ("stars_only", "training_mean"),
    "Gaussian: training-mean rotation, stellar dispersions": ("training_mean", "stars_only"),
    "Gaussian: stars only": ("stars_only", "stars_only"),
    "Gaussian: stars + disc": ("stars_plus_disc", "stars_plus_disc"),
}


def load_features() -> pd.DataFrame:
    obs = pd.read_csv(ROOT / "data" / "derived" / "observer_table.csv")
    cfg = json.loads((ROOT / "config" / "hosts.json").read_text())["hosts"]
    prim = {(h["halo"], h["primary_snap"]) for h in cfg}
    d = obs[(obs.selection == "standard") & (obs.frame == "stars10")]
    d = d[[(h, sn) in prim for h, sn in zip(d.halo, d.snap, strict=True)]].sort_values(["halo", "obs"])
    d = d.reset_index(drop=True)
    fac = 220.0 / d.vc8
    for c in STELLAR + ["disc_vphi"]:
        d[c] = d[c] * fac
    return d


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--catalogues", default=str(ROOT / "cache" / "catalogues"))
    ap.add_argument("--n-boot", type=int, default=5000)
    args = ap.parse_args()
    cfg = json.loads((ROOT / "config" / "hosts.json").read_text())["hosts"]
    check_catalogues(sorted(Path(args.catalogues).glob("au*_s*.npz")), cfg, primary_only=True)
    feats = load_features()
    v_obs = np.array([0.0, V_C, 0.0]) + V_SUN_PEC

    # ---- pass 1: observer-basis DM and stellar velocities of every mock observer
    dm_v, st_v, st_w, st_v0, st_w0, rows = {}, {}, {}, {}, {}, []
    for h in cfg:
        hk = HostKinematics.from_catalogue(
            load_catalogue(Path(args.catalogues) / f"au{h['halo']:02d}_s{h['primary_snap']:03d}.npz")
        )
        scale = V_C / hk.vc8
        for k, sun in enumerate(observer_positions()):
            sun_phi = np.arctan2(sun[1], sun[0])
            ball = np.linalg.norm(hk.dm_pos - sun, axis=1) < 2.5
            near = (np.linalg.norm(hk.st_pos - sun, axis=1) < 4.0) & (hk.st_feh < -1.0)
            v = observer_basis(hk.dm_pos[ball], hk.dm_cyl[ball], sun_phi) * scale
            dm_v[(h["halo"], k)] = v
            st_v0[(h["halo"], k)] = observer_basis(hk.st_pos[near], hk.st_cyl[near], sun_phi) * scale
            st_w0[(h["halo"], k)] = hk.st_lum_v[near]
            # the observed sample of the stellar features (same noise stream), each realisation weighted equally
            vv, ww = [], []
            for idx, sel_, _feh, v_noisy, w_near in selection_draws(hk, sun, SELECTIONS["standard"], k):
                vv.append(observer_basis(hk.st_pos[idx][sel_], v_noisy[sel_], sun_phi) * scale)
                ww.append(w_near[sel_] / w_near[sel_].sum())
            st_v[(h["halo"], k)], st_w[(h["halo"], k)] = np.vstack(vv), np.concatenate(ww)
            u = np.linalg.norm(v - v_obs, axis=1)
            rows.append(
                {
                    "halo": h["halo"],
                    "obs": k,
                    "n_dm": int(ball.sum()),
                    "t_vR": v[:, 0].mean(),
                    "t_vphi": v[:, 1].mean(),
                    "t_vz": v[:, 2].mean(),
                    "t_sigR": v[:, 0].std(),
                    "t_sigphi": v[:, 1].std(),
                    "t_sigz": v[:, 2].std(),
                    "n_dm_above_vmin_10gev_5kev": int(np.sum(u > vmin_of_er(np.array([5.0]), 10.0)[0])),
                    "max_speed_observer_frame": float(u.max()),
                }
            )
        print(f"Au-{h['halo']:2d} read", flush=True)
    tgt = pd.DataFrame(rows).merge(feats[["halo", "obs"] + STELLAR + DISC], on=["halo", "obs"], validate="one_to_one")
    if len(tgt) != 8 * len(cfg):
        raise RuntimeError(f"expected {8 * len(cfg)} observers with stellar features, found {len(tgt)}")
    g = tgt.halo.to_numpy()

    # ---- LOGO predictions of the observer-basis moments (with ablations)
    preds, mom_score = {}, {}
    for t in ("t_vphi", "t_sigR", "t_sigphi", "t_sigz"):
        y = tgt[t].to_numpy(float)
        cand = {
            "training_mean": logo_predict(M.constant(), tgt[["st_vphi"]].to_numpy(float), y, g),
            "disc_only": logo_predict(M.ols(), tgt[DISC].to_numpy(float), y, g),
            "stars_only": (
                logo_predict(M.ols(), tgt[["st_vphi"]].to_numpy(float), y, g)
                if t == "t_vphi"
                else logo_predict(M.ridge_nested(), tgt[STELLAR].to_numpy(float), y, g)
            ),
            "stars_plus_disc": logo_predict(M.ridge_nested(), tgt[STELLAR + DISC].to_numpy(float), y, g),
        }
        preds[t] = cand
        mom_score[t] = {k: host_rms(y - v, g) for k, v in cand.items()}
        print(t, {k: round(v, 2) for k, v in mom_score[t].items()}, flush=True)

    # ---- pass 2: halo integrals and rates
    rng = np.random.default_rng(20261212)
    cut_rows = []  # sensitivity of the Gaussian models to the imposed escape speed
    eta_shm = shm_eta(VMIN, v0=V_C, vesc=V_ESC, vobs=float(np.linalg.norm(v_obs)))
    out_rows, curves = [], {"vmin": VMIN, "shm": eta_shm}
    for i, r in tgt.iterrows():
        key = (r.halo, r.obs)
        v = dm_v[key]
        mean = v.mean(axis=0)

        etas = {
            "truth": eta_from_samples(v - v_obs, VMIN),
            "true shape, no rotation": eta_from_samples(shifted(v, mean, 0.0) - v_obs, VMIN),
            "true shape, training-mean rotation": eta_from_samples(
                shifted(v, mean, preds["t_vphi"]["training_mean"][i]) - v_obs, VMIN
            ),
            "true shape, stellar rotation": eta_from_samples(
                shifted(v, mean, preds["t_vphi"]["stars_only"][i]) - v_obs, VMIN
            ),
            "stars as DM": eta_from_samples(st_v[key] - v_obs, VMIN, st_w[key]),
            "stars as DM (no errors)": eta_from_samples(st_v0[key] - v_obs, VMIN, st_w0[key]),
            "SHM": eta_shm,
        }
        z = rng.standard_normal((200_000, 3))  # shared by every Gaussian variant of this observer
        for name, (rot_src, disp_src) in GAUSSIANS.items():
            m_ = np.array([0.0, preds["t_vphi"][rot_src][i], 0.0])
            sig = [max(float(preds[t][disp_src][i]), 20.0) for t in ("t_sigR", "t_sigphi", "t_sigz")]
            etas[name] = eta_from_samples(gaussian_samples(z, m_, np.diag(np.square(sig))) - v_obs, VMIN)
            if name in ("Gaussian: training mean", "Gaussian: stars only"):
                r_true_cut = {m: rate_proxy(VMIN, etas["truth"], m) for m in (10.0, 50.0)}
                for vesc in (500.0, 600.0):
                    e = eta_from_samples(gaussian_samples(z, m_, np.diag(np.square(sig)), vesc) - v_obs, VMIN)
                    cut_rows.append(
                        {"halo": r.halo, "model": name, "vesc": vesc}
                        | {f"{m:g}": float(rate_proxy(VMIN, e, m) / r_true_cut[m] - 1.0) for m in (10.0, 50.0)}
                    )
        etas["Gaussian: true moments"] = eta_from_samples(
            gaussian_samples(z, np.array([0.0, r.t_vphi, 0.0]), np.diag([r.t_sigR**2, r.t_sigphi**2, r.t_sigz**2]))
            - v_obs,
            VMIN,
        )
        full = gaussian_samples(z, mean, np.cov(v.T))
        etas["Gaussian: true mean vector and covariance"] = eta_from_samples(full - v_obs, VMIN)
        row = {"halo": r.halo, "obs": r.obs}
        for m in MASSES:
            r_true = rate_proxy(VMIN, etas["truth"], m)
            for name, e in etas.items():
                if name != "truth":
                    row[f"{name}|{m:g}"] = float(rate_proxy(VMIN, e, m) / r_true - 1.0)
        out_rows.append(row)
        for name, e in etas.items():
            curves[f"au{int(r.halo):02d}_o{int(r.obs)}|{name}"] = e
    df = pd.DataFrame(out_rows)
    out = ROOT / "results"
    df.to_csv(out / "rate_errors.csv", index=False, float_format="%.5g")
    tgt.to_csv(out / "detection_targets.csv", index=False, float_format="%.5g")
    np.savez_compressed(out / "eta_curves.npz", **curves)

    # ---- summaries: RMS, median |error|, zero-rate counts, influence, paired bootstrap
    w = (1.0 / df.groupby("halo").halo.transform("count")).to_numpy()
    hosts, inv = np.unique(df.halo, return_inverse=True)
    rng_b = np.random.default_rng(99)
    draws = rng_b.integers(0, len(hosts), size=(args.n_boot, len(hosts)))
    summ = {
        "_moment_logo_rms": mom_score,
        "_contributing_dm_particles_10gev": {
            "min": int(tgt.n_dm_above_vmin_10gev_5kev.min()),
            "median": float(tgt.n_dm_above_vmin_10gev_5kev.median()),
            "max": int(tgt.n_dm_above_vmin_10gev_5kev.max()),
        },
        "_max_observer_frame_speed": float(tgt.max_speed_observer_frame.max()),
    }
    per_host_sq = {}
    for col in df.columns:
        if "|" not in col:
            continue
        name, m = col.split("|")
        e = df[col].to_numpy(float)
        sq = np.bincount(inv, e**2) / np.bincount(inv)  # per-galaxy mean squared error
        per_host_sq[col] = sq
        top = int(np.argmax(e**2))
        summ.setdefault(name, {})[m] = {
            "rms": float(np.sqrt(np.sum(w * e**2) / np.sum(w))),
            "median_abs": float(np.median(np.abs(e))),
            "n_zero_rate": int(np.sum(e <= -1.0 + 1e-12)),
            "share_of_squared_error_top_observer": float(e[top] ** 2 / np.sum(e**2)),
            "top_observer": f"Au-{int(df.halo.iloc[top])} obs {int(df.obs.iloc[top])}",
            "rms_without_au7": float(np.sqrt(np.mean(sq[hosts != 7]))),
        }
    paired = {}
    for a, b in (
        ("true shape, training-mean rotation", "true shape, stellar rotation"),
        ("Gaussian: training mean", "Gaussian: stellar rotation, training-mean dispersions"),
        ("Gaussian: training mean", "Gaussian: stars only"),
        ("Gaussian: disc only", "Gaussian: stars only"),
        ("Gaussian: training mean", "Gaussian: stars + disc"),
        ("Gaussian: training mean", "Gaussian: training-mean rotation, stellar dispersions"),
        ("SHM", "Gaussian: stars only"),
    ):
        for m in MASSES:
            da = np.sqrt(per_host_sq[f"{a}|{m:g}"][draws].mean(axis=1))
            db = np.sqrt(per_host_sq[f"{b}|{m:g}"][draws].mean(axis=1))
            diff = 100 * (da - db)
            paired[f"{a} minus {b}|{m:g}"] = {
                "p2.5": float(np.percentile(diff, 2.5)),
                "p50": float(np.percentile(diff, 50)),
                "p97.5": float(np.percentile(diff, 97.5)),
                "fraction_b_better": float(np.mean(diff > 0)),
                "galaxies_b_better": int(np.sum(per_host_sq[f"{b}|{m:g}"] < per_host_sq[f"{a}|{m:g}"])),
            }
    summ["_paired_score_resampling_percentage_points"] = paired
    summ["_note"] = (
        f"Paired intervals resample galaxies ({args.n_boot} draws, seed 99) with every model's out-of-fold "
        "predictions held fixed; they do not refit the moment models and so omit their estimation variance. "
        "They are pointwise, per mass, without simultaneous coverage."
    )
    cut = pd.DataFrame(cut_rows)
    wc = 1.0 / cut.groupby(["model", "vesc"]).halo.transform(lambda h: h.map(h.value_counts()))
    sens = {}
    for (model, vesc), grp in cut.assign(w=wc).groupby(["model", "vesc"]):
        sens.setdefault(model, {})[f"{vesc:g}"] = {
            m: float(np.sqrt(np.sum(grp.w * grp[m] ** 2) / np.sum(grp.w))) for m in ("10", "50")
        }
    for model in sens:
        sens[model]["544"] = {m: summ[model][m]["rms"] for m in ("10", "50")}
    summ["_escape_speed_sensitivity_rms"] = sens
    dump_json(out / "rate_summary.json", summ)
    show = {k: {m: round(100 * v[m]["rms"], 1) for m in v} for k, v in summ.items() if not k.startswith("_")}
    print(pd.DataFrame(show).T.to_string())


if __name__ == "__main__":
    main()
