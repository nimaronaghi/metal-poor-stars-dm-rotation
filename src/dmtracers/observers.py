"""Mock Solar observers, idealised metal-poor stellar samples and local dark-matter targets.

For every host we place ``n_az`` observers on the circle R = R0 in the disc
mid-plane. Around each observer we measure

* **targets** - moments of the dark-matter velocity field inside a ball of
  radius ``r_ball`` (what a direct-detection experiment at that position sees),
* **features** - moments of a metal-poor stellar sample inside a heliocentric
  sphere of radius ``d_max``, built with an idealised observing model:
  Gaussian metallicity errors before the [Fe/H] cut, Gaussian velocity errors
  and a particle weighting by V-band luminosity (a stand-in for a
  luminosity-limited giant sample) or by mass. It is a luminosity-weighted
  stellar-particle proxy, not a forward model of a survey.

One Auriga star particle (~5e4 Msun) stands for thousands of stars, so the
tracer weight is a statistical weight, not a star count.
"""

from __future__ import annotations

import hashlib
from dataclasses import asdict, dataclass, replace

import numpy as np

from .chemistry import alpha_fe, fe_h
from .frames import GalaxyFrame, cylindrical, define_frame
from .units import cosmic_time_gyr


@dataclass(frozen=True)
class Selection:
    """Survey model for the stellar tracer sample around one observer."""

    name: str = "standard"
    d_max: float = 4.0  # heliocentric radius, kpc
    feh_max: float = -1.0  # cut on *observed* [Fe/H]
    feh_min: float = -np.inf
    feh_err: float = 0.2  # Gaussian [Fe/H] error, dex
    v_err: float = 5.0  # Gaussian error per velocity component, km/s
    weight: str = "giant"  # 'giant' (V luminosity), 'dwarf' (mass) or 'number'
    n_real: int = 3  # metallicity-noise realisations averaged
    alpha_min: float | None = None  # optional [alpha/Fe] floor
    aform_max: float | None = None  # optional formation scale-factor ceiling
    abs_z_min: float | None = None  # optional |z| floor, kpc
    halo_lag: float | None = None  # optional |v - v_LSR| > halo_lag kinematic cut, km/s
    host_bound: bool = False  # keep only star particles bound to the host (Subfind membership)

    def key(self) -> str:
        """Seed key of the selection's noise stream.

        Fields added after the first release are left out while they have their default value, so
        that existing selections keep their random streams (and results) unchanged.
        """
        d = asdict(self)
        if not d["host_bound"]:
            d.pop("host_bound")
        return hashlib.sha1(repr(sorted(d.items())).encode()).hexdigest()[:8]


#: The headline selection and the variants used for the robustness study.
SELECTIONS: dict[str, Selection] = {
    s.name: s
    for s in [
        Selection(name="standard"),
        Selection(name="no_errors", feh_err=0.0, v_err=0.0, n_real=1),
        Selection(name="feh_lt_-1.5", feh_max=-1.5),
        Selection(name="feh_lt_-2", feh_max=-2.0),
        Selection(name="feh_err_0.3", feh_err=0.3),
        Selection(name="d_2.5kpc", d_max=2.5),
        Selection(name="d_1.5kpc", d_max=1.5),
        Selection(name="dwarf_weighted", weight="dwarf"),
        Selection(name="number_weighted", weight="number", feh_err=0.0, v_err=0.0, n_real=1),
        Selection(name="number_weighted_noisy", weight="number"),
        Selection(name="halo_lag_180", halo_lag=180.0),
        Selection(name="high_z_1kpc", abs_z_min=1.0),
        Selection(name="alpha_rich", alpha_min=0.2),
        # formed before z = 1.8 (a < 0.357): older than ~10 Gyr at z = 0, but only 3.2-9.4 Gyr at the primary epochs
        Selection(name="zform_gt_1.8", aform_max=0.357),
        # control: a stellar population that is *not* metal-poor, observed with the same errors and weighting
        Selection(name="control_feh_-1_-0.5", feh_min=-1.0, feh_max=-0.5),
        # satellites masked: star particles not bound to the host (Subfind) removed; primary epochs only
        Selection(name="host_bound", host_bound=True),
    ]
}
CONTROL_SELECTION = "control_feh_-1_-0.5"


@dataclass
class HostKinematics:
    """Galaxy-frame kinematics of one host at one epoch."""

    halo: int
    snap: int
    a: float
    frame: GalaxyFrame
    vc8: float
    dm_pos: np.ndarray
    dm_cyl: np.ndarray
    st_pos: np.ndarray
    st_cyl: np.ndarray
    st_feh: np.ndarray
    st_alpha: np.ndarray
    st_age: np.ndarray
    st_aform: np.ndarray
    st_mass: np.ndarray
    st_lum_v: np.ndarray
    meta: dict
    st_bound: np.ndarray | None = None  # host membership of each star particle, where known

    @classmethod
    def from_catalogue(
        cls, cat: dict, velocity_origin: str = "stars", r_aperture: float = 10.0, axis_aperture: float | None = None
    ) -> HostKinematics:
        meta = cat["meta"]
        fr = define_frame(cat, velocity_origin=velocity_origin, r_aperture=r_aperture, axis_aperture=axis_aperture)
        dpos, dvel = fr.to_galaxy(cat["dm_pos"].astype(float), cat["dm_vel"].astype(float))
        real = cat["star_a_form"] > 0
        spos, svel = fr.to_galaxy(cat["star_pos"][real].astype(float), cat["star_vel"][real].astype(float))
        _, _, dcyl = cylindrical(dpos, dvel)
        _, _, scyl = cylindrical(spos, svel)
        metals = cat["star_metals"][real]
        t_now = cosmic_time_gyr(meta["a"], meta["omega_m"], meta["h"])
        age = t_now - cosmic_time_gyr(cat["star_a_form"][real].astype(float), meta["omega_m"], meta["h"])
        mag_v = cat["star_mag"][real][:, 2].astype(float)  # GFM_StellarPhotometrics: U B V K g r i z
        return cls(
            halo=meta["halo"],
            snap=meta["snap"],
            a=meta["a"],
            frame=fr,
            vc8=fr.vc(8.0),
            dm_pos=dpos,
            dm_cyl=dcyl,
            st_pos=spos,
            st_cyl=scyl,
            st_feh=fe_h(metals),
            st_alpha=alpha_fe(metals),
            st_age=age,
            st_aform=cat["star_a_form"][real].astype(float),
            st_mass=cat["star_mass"][real].astype(float),
            st_lum_v=10 ** (-0.4 * mag_v),
            meta=meta,
        )

    def with_velocity_shift(self, delta: np.ndarray, dm: bool = True, stars: bool = True) -> HostKinematics:
        """Same positions and disc axis, velocities measured from an origin moving at ``delta``.

        ``delta`` is the velocity of the new origin relative to the current one, in galaxy axes
        (km/s). Shifting only the stars (``dm=False``) is a deliberately inconsistent, one-sided
        change used to measure the sensitivity to the relative velocity zero of the two populations.
        """
        delta = np.asarray(delta, float)

        def shift(pos: np.ndarray, cyl: np.ndarray) -> np.ndarray:
            phi = np.arctan2(pos[:, 1], pos[:, 0])
            c, s = np.cos(phi), np.sin(phi)
            vx = cyl[:, 0] * c - cyl[:, 1] * s - delta[0]
            vy = cyl[:, 0] * s + cyl[:, 1] * c - delta[1]
            return np.column_stack((vx * c + vy * s, -vx * s + vy * c, cyl[:, 2] - delta[2]))

        return replace(
            self,
            dm_cyl=shift(self.dm_pos, self.dm_cyl) if dm else self.dm_cyl,
            st_cyl=shift(self.st_pos, self.st_cyl) if stars else self.st_cyl,
        )


def observer_positions(r0: float = 8.0, n_az: int = 8, phase: float = 0.0) -> np.ndarray:
    """Mid-plane observer positions on the circle R = r0."""
    phi = phase + 2 * np.pi * np.arange(n_az) / n_az
    return np.column_stack((r0 * np.cos(phi), r0 * np.sin(phi), np.zeros(n_az)))


def _wstats(v: np.ndarray, w: np.ndarray) -> dict:
    """Weighted mean, dispersion, standard error, median and Kish effective N."""
    sw = w.sum()
    if len(v) == 0 or sw <= 0:
        return {"mean": np.nan, "sd": np.nan, "sem": np.nan, "median": np.nan, "neff": 0.0}
    mu = float(np.sum(w * v) / sw)
    sd = float(np.sqrt(np.sum(w * (v - mu) ** 2) / sw))
    neff = float(sw**2 / np.sum(w**2))
    order = np.argsort(v)
    cw = np.cumsum(w[order]) / sw
    med = float(v[order][np.searchsorted(cw, 0.5)])
    return {"mean": mu, "sd": sd, "sem": sd / np.sqrt(max(neff, 1.0)), "median": med, "neff": neff}


def dm_targets(hk: HostKinematics, sun: np.ndarray, r_ball: float = 2.5) -> dict:
    """Moments of the dark-matter velocity field in a ball around the observer."""
    d = np.linalg.norm(hk.dm_pos - sun, axis=1)
    sel = d < r_ball
    v = hk.dm_cyl[sel]
    out = {"dm_n": int(sel.sum())}
    if sel.sum() < 2:
        return out | {
            k: np.nan
            for k in ("dm_vphi", "dm_vphi_sem", "dm_vR", "dm_vz", "dm_sigR", "dm_sigphi", "dm_sigz", "dm_vphi_median")
        }
    out.update(
        dm_vphi=float(v[:, 1].mean()),
        dm_vphi_sem=float(v[:, 1].std() / np.sqrt(sel.sum())),
        dm_vR=float(v[:, 0].mean()),
        dm_vz=float(v[:, 2].mean()),
        dm_sigR=float(v[:, 0].std()),
        dm_sigphi=float(v[:, 1].std()),
        dm_sigz=float(v[:, 2].std()),
        dm_vphi_median=float(np.median(v[:, 1])),
    )
    return out


def _seed(*parts) -> int:
    return int(hashlib.sha1("|".join(map(str, parts)).encode()).hexdigest()[:8], 16)


def selection_draws(hk: HostKinematics, sun: np.ndarray, sel: Selection, obs_index: int):
    """The observed stellar sample of one observer, once per noise realisation.

    Yields ``(near, selected, feh_obs, v_obs, w_near)``: indices of the particles inside the sphere,
    the boolean selection among them, their observed [Fe/H] and (v_R, v_phi, v_z), and their tracer
    weights. Features and halo integrals both draw from this generator, so they share one noise
    stream, seeded by (halo, snapshot, observer, selection).
    """
    d = np.linalg.norm(hk.st_pos - sun, axis=1)
    near = np.flatnonzero((d < sel.d_max) & np.isfinite(hk.st_feh))
    weights = {"giant": hk.st_lum_v, "dwarf": hk.st_mass, "number": np.ones(len(hk.st_mass))}[sel.weight]
    base = np.ones(len(near), bool)
    if sel.alpha_min is not None:
        base &= hk.st_alpha[near] > sel.alpha_min
    if sel.aform_max is not None:
        base &= hk.st_aform[near] < sel.aform_max
    if sel.abs_z_min is not None:
        base &= np.abs(hk.st_pos[near, 2]) > sel.abs_z_min
    if sel.host_bound:
        if hk.st_bound is None:
            raise ValueError(f"selection {sel.name!r} needs host membership, which is unknown for this epoch")
        base &= hk.st_bound[near]
    rng = np.random.default_rng(_seed(hk.halo, hk.snap, obs_index, sel.key()))
    lsr = np.array([0.0, hk.vc8, 0.0])
    for _ in range(max(sel.n_real, 1)):
        feh_obs = hk.st_feh[near] + (rng.normal(0.0, sel.feh_err, len(near)) if sel.feh_err > 0 else 0.0)
        v_obs = hk.st_cyl[near] + (rng.normal(0.0, sel.v_err, (len(near), 3)) if sel.v_err > 0 else 0.0)
        s = base & (feh_obs < sel.feh_max) & (feh_obs >= sel.feh_min)
        if sel.halo_lag is not None:
            # kinematic halo selection on *observed* velocities, in the 220/v_c(8 kpc) convention
            s &= np.linalg.norm(v_obs - lsr, axis=1) * (220.0 / hk.vc8) > sel.halo_lag
        yield near, s, feh_obs, v_obs, weights[near]


def star_features(hk: HostKinematics, sun: np.ndarray, sel: Selection, obs_index: int, min_particles: int = 1) -> dict:
    """Moments of the stellar sample around one observer, averaged over the noise realisations.

    ``st_vphi_sem`` is the mean of the single-realisation Kish standard errors (an approximation: the
    realisations share particles, and correlated particles such as streams are ignored).
    """
    acc: dict[str, list[float]] = {}
    for near, s, feh_obs, v_obs, w_near in selection_draws(hk, sun, sel, obs_index):
        w = w_near[s]
        v = v_obs[s]
        res = {"st_n": float(s.sum())}
        if s.sum() >= min_particles:
            ph = _wstats(v[:, 1], w)
            res.update(
                st_vphi=ph["mean"],
                st_vphi_sem=ph["sem"],
                st_vphi_median=ph["median"],
                st_neff=ph["neff"],
                st_sigphi=ph["sd"],
                st_vR=_wstats(v[:, 0], w)["mean"],
                st_sigR=_wstats(v[:, 0], w)["sd"],
                st_vz=_wstats(v[:, 2], w)["mean"],
                st_sigz=_wstats(v[:, 2], w)["sd"],
                st_fprograde=float(np.sum(w * (v[:, 1] > 0)) / w.sum()),
                st_feh_mean=float(np.sum(w * feh_obs[s]) / w.sum()),
            )
            fo = feh_obs[s]
            for lab, lo, hi in (("b1", -1.5, -1.0), ("b2", -2.0, -1.5), ("b3", -np.inf, -2.0)):
                m = (fo >= lo) & (fo < hi)
                res[f"st_vphi_{lab}"] = _wstats(v[m, 1], w[m])["mean"] if m.sum() >= 5 else np.nan
                res[f"st_n_{lab}"] = float(m.sum())
            hz = np.abs(hk.st_pos[near][s, 2]) > 1.0
            res["st_vphi_highz"] = _wstats(v[hz, 1], w[hz])["mean"] if hz.sum() >= 5 else np.nan
        for k, val in res.items():
            acc.setdefault(k, []).append(val)
    return {k: float(np.nanmean(v)) if np.any(np.isfinite(v)) else np.nan for k, v in acc.items()}


def disc_observables(hk: HostKinematics, sun: np.ndarray, d_max: float = 2.0) -> dict:
    """Quantities an observer measures without metal-poor stars (baselines)."""
    d = np.linalg.norm(hk.st_pos - sun, axis=1)
    rich = (d < d_max) & (hk.st_feh > -0.5) & (np.abs(hk.st_pos[:, 2]) < 0.5)
    w = hk.st_lum_v[rich]
    vphi = float(np.sum(w * hk.st_cyl[rich, 1]) / w.sum()) if rich.sum() else np.nan
    return {"vc8": hk.vc8, "disc_vphi": vphi}


def observer_table(
    hk: HostKinematics,
    selections: dict[str, Selection] | None = None,
    r0: float = 8.0,
    n_az: int = 8,
    r_ball: float = 2.5,
) -> list[dict]:
    """One row per (observer, selection) with targets, features and baselines."""
    selections = selections or SELECTIONS
    rows = []
    for k, sun in enumerate(observer_positions(r0, n_az)):
        tgt = dm_targets(hk, sun, r_ball)
        base = disc_observables(hk, sun)
        for name, sel in selections.items():
            feats = star_features(hk, sun, sel, k)
            rows.append(
                {"halo": hk.halo, "snap": hk.snap, "a": hk.a, "obs": k, "selection": name, **base, **tgt, **feats}
            )
    return rows
