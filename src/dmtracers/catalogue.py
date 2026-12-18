"""Reduce one Auriga snapshot to a compact, analysis-ready particle catalogue.

A level-4 Auriga snapshot is 2.5-7 GB. Everything this project needs fits in a
few tens of MB per galaxy and epoch:

* dark-matter and star particles within ``r_keep`` of the host centre
  (positions, velocities, potential, IDs; stars also carry mass, birth time,
  element abundances and V-band magnitude),
* the enclosed-mass profile of every particle type (for circular speeds),
* the Subfind satellite list around the host.

Positions are physical kpc relative to the host's potential minimum
(``SubhaloPos``) and velocities are peculiar km/s in the simulation frame;
the galaxy rest frame and disc orientation are applied later
(:mod:`dmtracers.frames`) so that frame conventions can be varied cheaply.
"""

from __future__ import annotations

import time
from pathlib import Path

import numpy as np

from . import units
from .io import read_group_catalogue, read_header

#: Radial bin edges (kpc) for the enclosed-mass profiles.
PROFILE_EDGES = np.concatenate(([0.0], np.logspace(-1.0, np.log10(500.0), 160)))

#: Radii (kpc) at which the enclosed mass is accumulated exactly.
ENCLOSED_RADII = np.array(
    [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 17.5, 20, 25, 30, 40, 50, 75, 100, 150, 200, 300], dtype=float
)


def choose_host(cat: dict[str, np.ndarray], override: int | None = None) -> int:
    """Index of the host subhalo.

    Default: the central subhalo of FoF group 0. Overrides (``config/hosts.json``)
    encode the main-branch identifications of the Auriga merger trees where the
    host is not that subhalo (all Au-1 epochs used here, where the main
    progenitor is the central of FoF group 1, and Au-30 at snapshot 88, which is
    mid-merger). A "largest stellar mass" rule is *not* used: zoom volumes can
    contain heavy star particles in poorly resolved outskirts (e.g. Au-25 at
    snapshot 122), which would masquerade as the main galaxy.
    """
    if override is not None:
        return int(override)
    return int(cat["GroupFirstSub"][0])


def _minimum_image(x: np.ndarray, box: float) -> np.ndarray:
    return (x + 0.5 * box) % box - 0.5 * box


def extract_catalogue(
    src,
    halo: int,
    snap: int,
    r_keep: float = 25.0,
    host_subhalo: int | None = None,
    sat_min_mass: float = 1e8,
    sat_max_dist: float = 1000.0,
) -> dict:
    """Build the compact catalogue of one host at one snapshot.

    Parameters
    ----------
    src : DirectorySource or ZipSource
        Where the Auriga files live.
    halo, snap : int
        Auriga halo number and snapshot number.
    r_keep : float
        Radius (physical kpc) within which DM and star particles are kept.
    host_subhalo : int, optional
        Override the automatic host choice.
    sat_min_mass, sat_max_dist : float
        Satellite list cuts: total Subfind mass (Msun) and distance (kpc).
    """
    t0 = time.time()
    hdr = read_header(src, halo, snap)
    a = float(hdr["Time"])
    h = float(hdr["HubbleParam"])
    lfac = units.length_to_kpc(a, h)
    mfac = units.mass_to_msun(h)
    vfac = units.velocity_to_kms(a)
    pfac = units.potential_to_kms2(a)
    box = float(hdr["BoxSize"]) * lfac
    mass_table = np.asarray(hdr["MassTable"], dtype=float) * mfac

    cat = read_group_catalogue(src, halo, snap)
    host = choose_host(cat, host_subhalo)
    centre = cat["SubhaloPos"][host].astype(float) * lfac
    host_vel = cat["SubhaloVel"][host].astype(float)

    nb = len(PROFILE_EDGES) - 1
    profile = np.zeros((6, nb))
    enclosed = np.zeros((6, len(ENCLOSED_RADII)))
    enc_edges = np.concatenate(([0.0], ENCLOSED_RADII))
    keep: dict[int, dict[str, list[np.ndarray]]] = {1: {}, 4: {}}

    for name in src.snapshot_chunks(halo, snap):
        with src.open(name) as f:
            for pt in range(6):
                key = f"PartType{pt}"
                if key not in f or "Coordinates" not in f[key]:
                    continue
                g = f[key]
                x = _minimum_image(g["Coordinates"][:].astype(float) * lfac - centre, box)
                r = np.sqrt(np.einsum("ij,ij->i", x, x))
                if "Masses" in g:
                    m = g["Masses"][:].astype(float) * mfac
                else:
                    m = np.full(len(r), mass_table[pt])
                profile[pt] += np.histogram(r, bins=PROFILE_EDGES, weights=m)[0]
                enclosed[pt] += np.cumsum(np.histogram(r, bins=enc_edges, weights=m)[0])
                if pt not in keep:
                    continue
                sel = r < r_keep
                if not sel.any():
                    continue
                d = keep[pt]
                d.setdefault("pos", []).append(x[sel].astype(np.float32))
                d.setdefault("vel", []).append((g["Velocities"][:][sel].astype(float) * vfac).astype(np.float32))
                d.setdefault("pot", []).append((g["Potential"][:][sel].astype(float) * pfac).astype(np.float32))
                d.setdefault("ids", []).append(g["ParticleIDs"][:][sel].astype(np.uint64))
                if pt == 1:
                    d.setdefault("mass", []).append(m[sel].astype(np.float32))
                if pt == 4:
                    d.setdefault("mass", []).append(m[sel].astype(np.float32))
                    d.setdefault("mass_init", []).append(
                        (g["GFM_InitialMass"][:][sel].astype(float) * mfac).astype(np.float32)
                    )
                    d.setdefault("a_form", []).append(g["GFM_StellarFormationTime"][:][sel].astype(np.float32))
                    d.setdefault("metals", []).append(g["GFM_Metals"][:][sel].astype(np.float32))
                    d.setdefault("z_metal", []).append(g["GFM_Metallicity"][:][sel].astype(np.float32))
                    d.setdefault("mag", []).append(g["GFM_StellarPhotometrics"][:][sel].astype(np.float32))

    out: dict[str, np.ndarray] = {}
    for pt, prefix in ((1, "dm_"), (4, "star_")):
        for k, v in keep[pt].items():
            out[prefix + k] = np.concatenate(v)

    # Satellites: every other subhalo above the mass cut within sat_max_dist.
    sub_pos = _minimum_image(cat["SubhaloPos"].astype(float) * lfac - centre, box)
    sub_dist = np.linalg.norm(sub_pos, axis=1)
    sub_mass = cat["SubhaloMass"].astype(float) * mfac
    sat = (sub_mass > sat_min_mass) & (sub_dist < sat_max_dist)
    sat[host] = False
    idx = np.flatnonzero(sat)
    out["sat_index"] = idx.astype(np.int64)
    out["sat_pos"] = sub_pos[idx].astype(np.float32)
    out["sat_vel"] = (cat["SubhaloVel"][idx].astype(float) - host_vel).astype(np.float32)
    out["sat_mass"] = sub_mass[idx].astype(np.float32)
    out["sat_mstar"] = (cat["SubhaloMassType"][idx, 4].astype(float) * mfac).astype(np.float32)
    out["sat_grnr"] = cat["SubhaloGrNr"][idx].astype(np.int64)

    out["profile_edges"] = PROFILE_EDGES
    out["profile_mass"] = profile  # [part type, radial bin] Msun
    out["enclosed_radii"] = ENCLOSED_RADII
    out["enclosed_mass"] = enclosed  # [part type, radius] Msun within ENCLOSED_RADII
    grp = int(cat["SubhaloGrNr"][host])
    meta = dict(
        halo=halo,
        snap=snap,
        a=a,
        redshift=float(hdr["Redshift"]),
        h=h,
        omega_m=float(hdr["Omega0"]),
        host_subhalo=host,
        group_first_sub0=int(cat["GroupFirstSub"][0]),
        host_group=grp,
        m200c=float(cat["Group_M_Crit200"][grp] * mfac),
        r200c=float(cat["Group_R_Crit200"][grp] * lfac),
        host_mstar=float(cat["SubhaloMassType"][host, 4] * mfac),
        host_subhalo_vel=host_vel.tolist(),
        centre_sim_kpc=centre.tolist(),
        r_keep=r_keep,
        dm_particle_mass=float(mass_table[1]),
        seconds=time.time() - t0,
    )
    out["meta_json"] = np.array(__import__("json").dumps(meta))
    return out


def save_catalogue(cat: dict, path: str | Path) -> None:
    """Write a catalogue as a compressed ``.npz`` file (atomic rename)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp.npz")
    np.savez_compressed(tmp, **cat)
    tmp.replace(path)


def catalogue_meta(path: str | Path) -> dict:
    """Read only the metadata of a catalogue (cheap: the particle arrays are not inflated)."""
    import json

    with np.load(path, allow_pickle=False) as z:
        return json.loads(str(z["meta_json"]))


def check_catalogues(
    paths: list[str | Path], hosts: list[dict], r_keep: float = 25.0, primary_only: bool = False
) -> list[str]:
    """Refuse missing or stale catalogues before any analysis.

    Every epoch listed in ``config/hosts.json`` (or only the primary epochs) must be present, and each
    catalogue must have been built with the configured host (the override where one exists, else the
    central of FoF group 0) and aperture. Returns the paths of the configured epochs, in sorted order;
    other files are ignored.
    """
    import re

    by_key = {}
    for p in paths:
        m = re.fullmatch(r"au(\d{2})_s(\d{3})\.npz", Path(p).name)  # canonical names only (not *.tmp.npz)
        if m:
            by_key[(int(m[1]), int(m[2]))] = Path(p)
    problems = []
    keep = []
    for h in hosts:
        over = h.get("host_subhalo_override", {})
        for snap in [h["primary_snap"]] if primary_only else h["snapshots"]:
            path = by_key.get((h["halo"], snap))
            if path is None:
                problems.append(f"Au-{h['halo']} snapshot {snap}: catalogue missing")
                continue
            meta = catalogue_meta(path)
            if (int(meta["halo"]), int(meta["snap"])) != (h["halo"], snap):
                problems.append(f"{path.name}: metadata says Au-{meta['halo']} snapshot {meta['snap']}")
            want = int(over[str(snap)]) if str(snap) in over else int(meta["group_first_sub0"])
            if int(meta["host_subhalo"]) != want:
                problems.append(f"{path.name}: host subhalo {meta['host_subhalo']}, configuration says {want}")
            if abs(float(meta["r_keep"]) - r_keep) > 1e-9:
                problems.append(f"{path.name}: aperture {meta['r_keep']} kpc, expected {r_keep}")
            keep.append(str(path))
    if problems:
        raise RuntimeError(
            "stale or missing catalogues (rebuild with scripts/01_extract_catalogues.py):\n  " + "\n  ".join(problems)
        )
    return sorted(keep)


def load_catalogue(path: str | Path) -> dict:
    """Load a catalogue written by :func:`save_catalogue`; ``meta`` is parsed."""
    import json

    with np.load(path, allow_pickle=False) as z:
        out = {k: z[k] for k in z.files}
    out["meta"] = json.loads(str(out.pop("meta_json")))
    return out
