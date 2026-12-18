"""Galaxy rest frame, disc orientation and cylindrical kinematics.

Default convention (used for all headline numbers):

* origin in position: the host's potential minimum (Subfind ``SubhaloPos``),
* origin in velocity: mass-weighted mean velocity of star particles within
  ``r_aperture`` = 10 kpc (taken as the analogue of the Galactocentric rest frame
  an observer in the disc would use; its equivalence to the Sgr A* frame of the
  Milky Way is an assumption, not a result),
* z axis: total angular momentum of those stars, so that disc rotation has
  v_phi > 0.

Alternatives (``velocity_origin='dm'`` or ``'subhalo'``) are provided for the
frame-sensitivity tests; they matter in hosts whose inner dark halo is moving
relative to the disc during a satellite pericentre.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .units import G_KPC


@dataclass(frozen=True)
class GalaxyFrame:
    origin_vel: np.ndarray  # (3,) km/s, simulation axes
    basis: np.ndarray  # (3, 3) columns = galaxy x, y, z axes in simulation axes
    vc_profile_r: np.ndarray
    vc_profile: np.ndarray

    def to_galaxy(self, pos: np.ndarray, vel: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Rotate positions and shift+rotate velocities into the galaxy frame."""
        return pos @ self.basis, (vel - self.origin_vel) @ self.basis

    def vc(self, r: float) -> float:
        """Spherical circular speed sqrt(G M(<r)/r) interpolated in log r."""
        return float(np.interp(np.log(r), np.log(self.vc_profile_r), self.vc_profile))


def _orthonormal_basis(axis: np.ndarray) -> np.ndarray:
    norm = np.linalg.norm(axis)
    if not np.isfinite(norm) or norm == 0:
        raise ValueError("cannot define a disc axis from a zero or non-finite angular momentum")
    z = axis / norm
    trial = np.array([1.0, 0.0, 0.0]) if abs(z[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    x = trial - z * np.dot(trial, z)
    x /= np.linalg.norm(x)
    y = np.cross(z, x)
    basis = np.column_stack((x, y, z))
    assert abs(np.linalg.det(basis) - 1.0) < 1e-10
    return basis


def circular_speed_profile(cat: dict) -> tuple[np.ndarray, np.ndarray]:
    """sqrt(G M(<r) / r) from the exact enclosed masses of all particle types."""
    r = cat["enclosed_radii"].astype(float)
    m = cat["enclosed_mass"].sum(axis=0)
    return r, np.sqrt(G_KPC * m / r)


def define_frame(
    cat: dict, velocity_origin: str = "stars", r_aperture: float = 10.0, axis_aperture: float | None = None
) -> GalaxyFrame:
    """Construct the galaxy frame of one catalogue.

    Parameters
    ----------
    velocity_origin : {'stars', 'dm', 'subhalo'}
        Zero of velocity: stars within ``r_aperture`` (default), dark matter
        within ``r_aperture``, or the Subfind bulk velocity of the host.
    axis_aperture : float, optional
        Radius of the star sample defining the spin axis (default ``r_aperture``).
    """
    real = cat["star_a_form"] > 0  # wind particles have a_form <= 0
    rs = np.linalg.norm(cat["star_pos"], axis=1)
    m = cat["star_mass"].astype(float)
    sel = real & (rs < r_aperture)
    if velocity_origin == "stars":
        v0 = np.average(cat["star_vel"][sel].astype(float), axis=0, weights=m[sel])
    elif velocity_origin == "dm":
        rd = np.linalg.norm(cat["dm_pos"], axis=1) < r_aperture
        v0 = cat["dm_vel"][rd].astype(float).mean(axis=0)
    elif velocity_origin == "subhalo":
        v0 = np.asarray(cat["meta"]["host_subhalo_vel"], dtype=float)
    else:
        raise ValueError(f"unknown velocity_origin {velocity_origin!r}")
    sel_ax = real & (rs < (axis_aperture or r_aperture))
    xa = cat["star_pos"][sel_ax].astype(float)
    va = cat["star_vel"][sel_ax].astype(float) - v0
    L = np.sum(np.cross(xa, va) * m[sel_ax, None], axis=0)
    r, vc = circular_speed_profile(cat)
    return GalaxyFrame(origin_vel=v0, basis=_orthonormal_basis(L), vc_profile_r=r, vc_profile=vc)


def cylindrical(pos: np.ndarray, vel: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Cylindrical radius, azimuth and (v_R, v_phi, v_z) of galaxy-frame particles.

    v_phi > 0 is prograde (same sense as the disc).
    """
    R = np.hypot(pos[:, 0], pos[:, 1])
    phi = np.arctan2(pos[:, 1], pos[:, 0])
    c, s = np.cos(phi), np.sin(phi)
    v_r = vel[:, 0] * c + vel[:, 1] * s
    v_phi = -vel[:, 0] * s + vel[:, 1] * c
    return R, phi, np.column_stack((v_r, v_phi, vel[:, 2]))


def shrinking_sphere(
    pos: np.ndarray, vel: np.ndarray, r0: float = 25.0, shrink: float = 0.95, n_min: int = 1000
) -> tuple[np.ndarray, np.ndarray, float, int]:
    """Shrinking-sphere centre (Power et al. 2003) and the mean velocity of the same particles.

    Returns the centre and velocity of the last sphere that still holds at least ``n_min``
    particles, its radius and its particle count.
    """
    r = r0
    sel = np.linalg.norm(pos, axis=1) < r
    if sel.sum() < n_min:
        raise ValueError("too few particles inside the starting sphere")
    while True:
        c = pos[sel].mean(axis=0)
        v = vel[sel].mean(axis=0)
        nxt = np.linalg.norm(pos - c, axis=1) < r * shrink
        if nxt.sum() < n_min:
            return c, v, r, int(sel.sum())
        r *= shrink
        sel = nxt
