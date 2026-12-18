"""Tests of the mock-observer targets and the idealised stellar selection."""

import json

import numpy as np
import pytest

from dmtracers.frames import GalaxyFrame, cylindrical
from dmtracers.observers import HostKinematics, Selection, dm_targets, star_features
from dmtracers.report import dump_json


def _host(rng, n_dm=20000, n_st=20000):
    """Uniform particles in a 6 kpc box around the observer at (8, 0, 0)."""
    sun = np.array([8.0, 0.0, 0.0])
    dm_pos = sun + rng.uniform(-6, 6, (n_dm, 3))
    st_pos = sun + rng.uniform(-6, 6, (n_st, 3))
    dm_cyl = np.column_stack((np.zeros(n_dm), np.full(n_dm, 30.0), np.zeros(n_dm)))
    # two stellar populations: metal-poor (v_phi = 60) and metal-rich (v_phi = 200)
    feh = np.where(np.arange(n_st) % 2 == 0, -1.8, -0.2)
    v_phi = np.where(feh < -1, 60.0, 200.0)
    st_cyl = np.column_stack((np.zeros(n_st), v_phi, np.zeros(n_st)))
    lum = np.where(np.arange(n_st) % 4 == 0, 3.0, 1.0)  # half the metal-poor stars are 3x brighter
    frame = GalaxyFrame(np.zeros(3), np.eye(3), np.array([1.0, 8.0, 20.0]), np.full(3, 220.0))
    return HostKinematics(
        halo=0,
        snap=0,
        a=1.0,
        frame=frame,
        vc8=220.0,
        dm_pos=dm_pos,
        dm_cyl=dm_cyl,
        st_pos=st_pos,
        st_cyl=st_cyl,
        st_feh=feh,
        st_alpha=np.full(n_st, 0.3),
        st_age=np.full(n_st, 12.0),
        st_aform=np.full(n_st, 0.2),
        st_mass=np.ones(n_st),
        st_lum_v=lum,
        meta={},
    ), sun


def test_dm_target_uses_only_the_ball():
    rng = np.random.default_rng(0)
    hk, sun = _host(rng)
    hk.dm_cyl[np.linalg.norm(hk.dm_pos - sun, axis=1) >= 2.5, 1] = 999.0  # contaminate outside the ball
    out = dm_targets(hk, sun, r_ball=2.5)
    assert out["dm_vphi"] == pytest.approx(30.0)
    assert out["dm_n"] == int(np.sum(np.linalg.norm(hk.dm_pos - sun, axis=1) < 2.5))


def test_metallicity_cut_and_weights_without_errors():
    rng = np.random.default_rng(1)
    hk, sun = _host(rng)
    sel = Selection(name="t", feh_err=0.0, v_err=0.0, n_real=1, weight="giant")
    f = star_features(hk, sun, sel, obs_index=0)
    assert f["st_vphi"] == pytest.approx(60.0)  # only metal-poor stars pass
    # Kish effective N with luminosity weights 3 and 1 in equal numbers: (sum w)^2 / sum w^2 = n * 16 / 20
    n_mp = int(np.sum((np.linalg.norm(hk.st_pos - sun, axis=1) < 4.0) & (hk.st_feh < -1)))
    assert f["st_neff"] == pytest.approx(n_mp * 16 / 20, rel=0.02)


def test_metallicity_errors_leak_metal_rich_stars():
    rng = np.random.default_rng(2)
    hk, sun = _host(rng)
    hk.st_feh[:] = np.where(hk.st_feh < -1, -1.1, -0.9)  # both populations close to the cut
    clean = star_features(hk, sun, Selection(name="c", feh_err=0.0, v_err=0.0, n_real=1), 0)
    noisy = star_features(hk, sun, Selection(name="n", feh_err=0.3, v_err=0.0, n_real=3), 0)
    assert clean["st_vphi"] == pytest.approx(60.0)
    assert noisy["st_vphi"] > 80.0  # contamination by faster, metal-rich stars


def test_strict_json_has_no_nan(tmp_path):
    p = tmp_path / "x.json"
    dump_json(p, {"a": float("nan"), "b": np.float64(1.5), "c": [np.inf, 2]})
    assert json.loads(p.read_text()) == {"a": None, "b": 1.5, "c": [None, 2]}


def test_velocity_shift_matches_recomputed_cylindrical_velocities():
    """A shifted velocity origin equals recomputing (v_R, v_phi, v_z) from shifted Cartesian velocities."""
    rng = np.random.default_rng(3)
    hk, _sun = _host(rng, n_dm=500, n_st=500)
    hk.dm_cyl = rng.normal(0, 100, hk.dm_cyl.shape)
    phi = np.arctan2(hk.dm_pos[:, 1], hk.dm_pos[:, 0])
    c, s = np.cos(phi), np.sin(phi)
    vel = np.column_stack(
        (hk.dm_cyl[:, 0] * c - hk.dm_cyl[:, 1] * s, hk.dm_cyl[:, 0] * s + hk.dm_cyl[:, 1] * c, hk.dm_cyl[:, 2])
    )
    delta = np.array([10.0, -20.0, 5.0])
    out = hk.with_velocity_shift(delta, dm=True, stars=False)
    _, _, expect = cylindrical(hk.dm_pos, vel - delta)
    np.testing.assert_allclose(out.dm_cyl, expect, atol=1e-9)
    np.testing.assert_array_equal(out.st_cyl, hk.st_cyl)


def test_selection_keys_stay_stable_when_new_fields_keep_their_defaults():
    """Adding a field must not change the noise stream (and so the results) of existing selections."""
    import hashlib
    from dataclasses import asdict

    sel = Selection(name="standard")
    legacy = asdict(sel)
    legacy.pop("host_bound")
    assert sel.key() == hashlib.sha1(repr(sorted(legacy.items())).encode()).hexdigest()[:8]
    assert Selection(name="standard", host_bound=True).key() != sel.key()


def test_host_bound_selection_drops_unbound_particles():
    rng = np.random.default_rng(1)
    hk, sun = _host(rng)
    sel = Selection(name="bound", feh_err=0.0, v_err=0.0, n_real=1, host_bound=True)
    with pytest.raises(ValueError, match="membership"):
        star_features(hk, sun, sel, 0)
    hk.st_bound = np.arange(len(hk.st_feh)) % 3 != 0
    out = star_features(hk, sun, sel, 0)
    near = np.linalg.norm(hk.st_pos - sun, axis=1) < sel.d_max
    assert out["st_n"] == np.sum(near & (hk.st_feh < -1.0) & hk.st_bound)
