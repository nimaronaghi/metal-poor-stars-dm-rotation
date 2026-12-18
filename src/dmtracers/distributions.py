"""Distribution-level comparison of dark matter and stellar tracers.

This reproduces the *type* of test in Bozorgnia et al. (2019, JCAP 06, 045):
in a Solar-neighbourhood region, compare the one-dimensional distributions of
the velocity components (and the speed) of dark matter with those of a stellar
population, using two-sample tests. We additionally report effect sizes
(difference of means, ratio of dispersions, Wasserstein-1 distance), because
with thousands of particles a two-sample test rejects even small differences,
while a small sample (e.g. [Fe/H] < -2) can fail to reject large ones.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import stats

from .observers import HostKinematics

COMPONENTS = ("v_R", "v_phi", "v_z", "speed")


@dataclass(frozen=True)
class Population:
    name: str
    feh_max: float = np.inf
    alpha_min: float | None = None
    aform_max: float | None = None  # formation scale-factor ceiling


POPULATIONS = {
    p.name: p
    for p in [
        Population("feh_lt_-1", feh_max=-1.0),
        Population("feh_lt_-2", feh_max=-2.0),
        Population("feh_lt_-2_alpha", feh_max=-2.0, alpha_min=0.2),
        Population("feh_lt_-3", feh_max=-3.0),
        Population("old_zform_gt_1.8", aform_max=0.357),  # older than ~10 Gyr at z = 0
    ]
}


def torus_mask(pos: np.ndarray, r_min: float = 7.0, r_max: float = 9.0, z_max: float = 1.0) -> np.ndarray:
    R = np.hypot(pos[:, 0], pos[:, 1])
    return (R >= r_min) & (R <= r_max) & (np.abs(pos[:, 2]) <= z_max)


def _components(cyl: np.ndarray) -> dict[str, np.ndarray]:
    return {"v_R": cyl[:, 0], "v_phi": cyl[:, 1], "v_z": cyl[:, 2], "speed": np.linalg.norm(cyl, axis=1)}


def population_mask(hk: HostKinematics, pop: Population) -> np.ndarray:
    m = np.isfinite(hk.st_feh) & (hk.st_feh < pop.feh_max)
    if pop.alpha_min is not None:
        m &= hk.st_alpha > pop.alpha_min
    if pop.aform_max is not None:
        m &= hk.st_aform < pop.aform_max
    return m


def compare_torus(hk: HostKinematics, pop: Population, r_min=7.0, r_max=9.0, z_max=1.0, scale: float = 1.0) -> dict:
    """Two-sample comparison of DM and a stellar population in a torus.

    ``scale`` multiplies all velocities (e.g. 220 / v_c for the scaled convention).
    """
    dmm = torus_mask(hk.dm_pos, r_min, r_max, z_max)
    stm = torus_mask(hk.st_pos, r_min, r_max, z_max) & population_mask(hk, pop)
    out = {"halo": hk.halo, "snap": hk.snap, "population": pop.name, "n_dm": int(dmm.sum()), "n_star": int(stm.sum())}
    if stm.sum() < 10 or dmm.sum() < 10:
        return out
    cd = _components(hk.dm_cyl[dmm] * scale)
    cs = _components(hk.st_cyl[stm] * scale)
    for c in COMPONENTS:
        a, b = cd[c], cs[c]
        ks = stats.ks_2samp(a, b)
        out[f"{c}_ks_D"] = float(ks.statistic)
        out[f"{c}_ks_p"] = float(ks.pvalue)
        out[f"{c}_dm_mean"] = float(a.mean())
        out[f"{c}_st_mean"] = float(b.mean())
        out[f"{c}_dm_sd"] = float(a.std())
        out[f"{c}_st_sd"] = float(b.std())
        out[f"{c}_w1"] = float(stats.wasserstein_distance(a, b))
    return out


def histograms(
    hk: HostKinematics, pop: Population, edges: np.ndarray, r_min=7.0, r_max=9.0, z_max=1.0, scale: float = 1.0
) -> dict[str, np.ndarray]:
    """Normalised histograms (per km/s) of each component for DM and stars."""
    dmm = torus_mask(hk.dm_pos, r_min, r_max, z_max)
    stm = torus_mask(hk.st_pos, r_min, r_max, z_max) & population_mask(hk, pop)
    cd = _components(hk.dm_cyl[dmm] * scale)
    cs = _components(hk.st_cyl[stm] * scale)
    out = {}
    for c in COMPONENTS:
        out[f"dm_{c}"] = np.histogram(cd[c], edges, density=True)[0]
        out[f"st_{c}"] = np.histogram(cs[c], edges, density=True)[0] if stm.sum() else np.zeros(len(edges) - 1)
    out["n_dm"] = int(dmm.sum())
    out["n_star"] = int(stm.sum())
    return out
