"""Step 2: compact catalogues -> analysis tables (the project's derived data).

Writes to ``data/derived``:

* ``observer_table.csv`` - one row per (host, epoch, frame, observer, selection):
  local dark-matter targets, metal-poor stellar features and baseline observables;
* ``host_table.csv``     - one row per (host, epoch): circular speed, frame
  offsets, azimuthal variation of local DM rotation, satellite diagnostics;
* ``torus_tests.csv``    - Bozorgnia et al. (2019)-style distribution tests of
  DM versus stellar populations in the Solar torus;
* ``torus_histograms.npz`` - normalised velocity distributions for figures.

Usage::

    python scripts/02_build_tables.py --catalogues cache/catalogues --workers 3
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from dmtracers.catalogue import check_catalogues, load_catalogue  # noqa: E402
from dmtracers.distributions import POPULATIONS, compare_torus, histograms  # noqa: E402
from dmtracers.observers import SELECTIONS, HostKinematics, observer_positions, observer_table  # noqa: E402
from dmtracers.units import G_KPC  # noqa: E402

FRAMES = {  # name -> HostKinematics.from_catalogue keyword arguments
    "stars10": dict(velocity_origin="stars", r_aperture=10.0),
    "dm10": dict(velocity_origin="dm", r_aperture=10.0),
    "subhalo": dict(velocity_origin="subhalo", r_aperture=10.0),
    "stars10_axis5": dict(velocity_origin="stars", r_aperture=10.0, axis_aperture=5.0),
}
ALT_FRAME_SELECTIONS = ("standard", "no_errors")
HIST_EDGES = np.arange(-600.0, 600.0 + 10.0, 10.0)


def satellite_diagnostics(cat: dict, hk: HostKinematics, r0: float = 8.0) -> dict:
    """Most perturbing satellite (largest tidal acceleration at R0 relative to the disc's).

    Subhaloes more massive than half the host's M200c are companion haloes, not satellites: when the
    host is not the central of FoF group 0 (host overrides), Subfind assigns the smooth background
    halo of another group to that group's central, which would otherwise dominate this diagnostic.
    """
    pos = cat["sat_pos"].astype(float)
    mass = cat["sat_mass"].astype(float)
    d = np.linalg.norm(pos, axis=1)
    ok = (d > 5.0) & (d < 300.0) & (mass > 1e9) & (mass < 0.5 * float(cat["meta"]["m200c"]))
    if not ok.any():
        return {"sat_tidal": 0.0, "sat_mass": 0.0, "sat_dist": np.nan, "sat_mstar": 0.0}
    tidal = G_KPC * mass * 2.0 * r0 / d**3 / (hk.vc8**2 / r0)
    tidal[~ok] = -1
    i = int(np.argmax(tidal))
    big = ok & (mass > 1e10)
    j = int(np.argmin(np.where(big, d, np.inf))) if big.any() else None
    return {
        "sat_tidal": float(tidal[i]),
        "sat_mass": float(mass[i]),
        "sat_dist": float(d[i]),
        "sat_mstar": float(cat["sat_mstar"][i]),
        "nearest_massive_sat_dist": float(d[j]) if j is not None else np.nan,
        "nearest_massive_sat_mass": float(mass[j]) if j is not None else np.nan,
    }


def host_diagnostics(cat: dict, hk: HostKinematics, frames: dict[str, HostKinematics]) -> dict:
    meta = cat["meta"]
    R = np.hypot(hk.dm_pos[:, 0], hk.dm_pos[:, 1])
    torus = (R > 6) & (R < 10) & (np.abs(hk.dm_pos[:, 2]) < 2)
    # in-plane magnitude of the torus DM mean Cartesian velocity (bulk flow diagnostic)
    vcart = hk.dm_cyl[torus]  # cylindrical; convert to Cartesian for the bulk vector
    phi = np.arctan2(hk.dm_pos[torus, 1], hk.dm_pos[torus, 0])
    vx = vcart[:, 0] * np.cos(phi) - vcart[:, 1] * np.sin(phi)
    vy = vcart[:, 0] * np.sin(phi) + vcart[:, 1] * np.cos(phi)
    ball = []
    for sun in observer_positions():
        sel = np.linalg.norm(hk.dm_pos - sun, axis=1) < 2.5
        ball.append(hk.dm_cyl[sel, 1].mean())
    offs = {
        f"vel_offset_{k}": float(np.linalg.norm(f.frame.origin_vel - hk.frame.origin_vel))
        for k, f in frames.items()
        if k in ("dm10", "subhalo")
    }
    axis_tilt = float(
        np.degrees(np.arccos(np.clip(np.dot(frames["stars10_axis5"].frame.basis[:, 2], hk.frame.basis[:, 2]), -1, 1)))
    )
    # Mechanism test: rotation of the off-plane halo (no disc contamination possible)
    rd = np.linalg.norm(hk.dm_pos, axis=1)
    rs = np.linalg.norm(hk.st_pos, axis=1)
    halo_dm = (rd > 10) & (rd < 25) & (np.abs(hk.dm_pos[:, 2]) > 4)
    halo_st = (rs > 10) & (rs < 25) & (np.abs(hk.st_pos[:, 2]) > 4) & (hk.st_feh < -1)
    shell = {
        "offplane_dm_vphi": float(hk.dm_cyl[halo_dm, 1].mean()),
        "offplane_mp_vphi": float(np.average(hk.st_cyl[halo_st, 1], weights=hk.st_lum_v[halo_st]))
        if halo_st.sum()
        else np.nan,
        "offplane_mp_n": int(halo_st.sum()),
    }
    return {
        "halo": meta["halo"],
        "snap": meta["snap"],
        "a": meta["a"],
        "redshift": meta["redshift"],
        "host_subhalo": meta["host_subhalo"],
        "m200c": meta["m200c"],
        "r200c": meta["r200c"],
        "host_mstar": meta["host_mstar"],
        "vc8": hk.vc8,
        "dm_torus_vphi": float(hk.dm_cyl[torus, 1].mean()),
        "dm_torus_bulk_inplane": float(np.hypot(vx.mean(), vy.mean())),
        "dm_ball_vphi_azstd": float(np.std(ball)),
        "dm_ball_vphi_azrange": float(np.ptp(ball)),
        "axis_tilt_5_vs_10kpc_deg": axis_tilt,
        **offs,
        **shell,
        **satellite_diagnostics(cat, hk),
    }


def process(path: str, membership: str | None = None) -> tuple[list[dict], dict, list[dict], dict]:
    t0 = time.time()
    cat = load_catalogue(path)
    frames = {name: HostKinematics.from_catalogue(cat, **kw) for name, kw in FRAMES.items()}
    hk = frames["stars10"]
    ids = Path(membership) / f"{Path(path).stem}_host_star_ids.npy" if membership else None
    if ids is not None and ids.exists():  # host membership (primary epochs): enables the host_bound selection
        hk.st_bound = np.isin(cat["star_ids"][cat["star_a_form"] > 0], np.load(ids))
    rows = []
    for fname, f in frames.items():
        sels = SELECTIONS if fname == "stars10" else {k: SELECTIONS[k] for k in ALT_FRAME_SELECTIONS}
        sels = {k: v for k, v in sels.items() if not v.host_bound or f.st_bound is not None}
        for r in observer_table(f, sels):
            r["frame"] = fname
            rows.append(r)
    # Fixed-geometry velocity-zero tests: positions and disc axis of the default frame, velocities
    # measured from another origin for both populations ("both") or for the stars only ("stars_only").
    for alt in ("dm10", "subhalo"):
        delta = (frames[alt].frame.origin_vel - hk.frame.origin_vel) @ hk.frame.basis
        for mode, kw in (("both", dict(dm=True, stars=True)), ("stars_only", dict(dm=False, stars=True))):
            shifted = hk.with_velocity_shift(delta, **kw)
            for r in observer_table(shifted, {k: SELECTIONS[k] for k in ALT_FRAME_SELECTIONS}):
                r["frame"] = f"vzero_{alt}_{mode}"
                rows.append(r)
    # DM target-radius sensitivity in the default frame
    extra = {}
    for k, sun in enumerate(observer_positions()):
        d = np.linalg.norm(hk.dm_pos - sun, axis=1)
        extra[k] = {f"dm_vphi_r{int(10 * rb):02d}": float(hk.dm_cyl[d < rb, 1].mean()) for rb in (1.5, 4.0)}
    for r in rows:
        if r["frame"] == "stars10":
            r.update(extra[r["obs"]])
    host = host_diagnostics(cat, hk, frames)
    # Bozorgnia et al. (2019)-style tests: their region is 7-9 kpc with |z| <= 2 kpc and their
    # velocity zero is set by the dark matter, so the DM-based frame is evaluated as well.
    tests = []
    for fname in ("stars10", "dm10"):
        for zmax in (1.0, 2.0):
            for pop in POPULATIONS.values():
                t = compare_torus(frames[fname], pop, z_max=zmax)
                t["z_max"] = zmax
                t["frame"] = fname
                tests.append(t)
    hists = {}
    for fname in ("stars10", "dm10"):
        for pname in ("feh_lt_-1", "feh_lt_-2"):
            h = histograms(frames[fname], POPULATIONS[pname], HIST_EDGES, z_max=2.0)
            for k, v in h.items():
                hists[f"{fname}_au{hk.halo:02d}_s{hk.snap:03d}_{pname}_{k}"] = np.asarray(v)
    host["seconds"] = time.time() - t0
    return rows, host, tests, hists


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--catalogues", default=str(ROOT / "cache" / "catalogues"))
    ap.add_argument("--out", default=str(ROOT / "data" / "derived"))
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--membership", default=str(ROOT / "cache" / "membership"), help="host-membership files (01b)")
    ap.add_argument("--check-only", action="store_true", help="validate the catalogues and stop")
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    hosts_cfg = json.loads((ROOT / "config" / "hosts.json").read_text())["hosts"]
    paths = check_catalogues(sorted(Path(args.catalogues).glob("au*_s*.npz")), hosts_cfg)
    print(f"{len(paths)} catalogues, all present and built with the configured hosts", flush=True)
    if args.check_only:
        return
    all_rows, hosts, tests, hists = [], [], [], {"edges": HIST_EDGES}
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(process, p, args.membership): p for p in paths}
        for fut in as_completed(futs):
            rows, host, tst, hst = fut.result()
            all_rows += rows
            hosts.append(host)
            tests += tst
            hists.update(hst)
            print(
                f"Au-{host['halo']:2d} snap {host['snap']:3d}: vc8 {host['vc8']:.1f} "
                f"DM-ball az-std {host['dm_ball_vphi_azstd']:.1f} ({host['seconds']:.0f} s; "
                f"{time.time() - t0:.0f} s elapsed)",
                flush=True,
            )
    obs = pd.DataFrame(all_rows).sort_values(["halo", "snap", "frame", "selection", "obs"])
    obs.to_csv(out / "observer_table.csv", index=False, float_format="%.6g")
    pd.DataFrame(hosts).sort_values(["halo", "snap"]).to_csv(out / "host_table.csv", index=False, float_format="%.6g")
    pd.DataFrame(tests).sort_values(["halo", "snap", "frame", "z_max", "population"]).to_csv(
        out / "torus_tests.csv", index=False, float_format="%.6g"
    )
    np.savez_compressed(out / "torus_histograms.npz", **dict(sorted(hists.items())))  # stable member order
    print(f"wrote {len(obs)} observer rows, {len(hosts)} host epochs", flush=True)


if __name__ == "__main__":
    main()
