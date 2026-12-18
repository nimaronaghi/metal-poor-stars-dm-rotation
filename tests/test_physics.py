"""Unit tests for units, abundances and galaxy-frame kinematics."""

import numpy as np
import pytest

from dmtracers import chemistry, units
from dmtracers.frames import _orthonormal_basis, cylindrical, define_frame


def _solar_metals(n=5, scale_fe=1.0, scale_alpha=1.0):
    """Mass fractions with Asplund (2009) number ratios (H mass fraction 0.7)."""
    m = np.zeros((n, 9))
    xh = 0.7
    for el, col in chemistry.ELEMENT_COLUMN.items():
        if el == "H":
            m[:, col] = xh
            continue
        n_ratio = 10 ** (chemistry.ASPLUND09_LOGEPS[el] - 12.0)
        frac = xh * n_ratio * chemistry.ATOMIC_MASS[el] / chemistry.ATOMIC_MASS["H"]
        if el == "Fe":
            frac *= scale_fe
        if el in ("O", "Mg", "Si"):
            frac *= scale_alpha
        m[:, col] = frac
    return m


def test_solar_mixture_is_zero():
    m = _solar_metals()
    assert np.allclose(chemistry.fe_h(m), 0.0, atol=1e-12)
    assert np.allclose(chemistry.alpha_fe(m), 0.0, atol=1e-12)


def test_iron_and_alpha_scaling():
    m = _solar_metals(scale_fe=0.01, scale_alpha=0.01 * 10**0.4)
    assert np.allclose(chemistry.fe_h(m), -2.0, atol=1e-12)
    assert np.allclose(chemistry.alpha_fe(m), 0.4, atol=1e-12)


def test_alpha_definition_is_the_mean_of_three_brackets():
    """Unequal O, Mg, Si enhancements distinguish the published mean-of-brackets definition."""
    m = _solar_metals()
    m[:, chemistry.ELEMENT_COLUMN["O"]] *= 10**0.6  # [O/Fe] = +0.6
    m[:, chemistry.ELEMENT_COLUMN["Mg"]] *= 10**0.0  # [Mg/Fe] = 0
    m[:, chemistry.ELEMENT_COLUMN["Si"]] *= 10**-0.3  # [Si/Fe] = -0.3
    assert np.allclose(chemistry.alpha_fe(m), (0.6 + 0.0 - 0.3) / 3, atol=1e-12)
    # the summed-abundance variant is dominated by oxygen and gives a different answer
    assert np.all(chemistry.alpha_fe_summed(m) > 0.4)


def test_missing_elements_give_nan():
    m = _solar_metals(n=2)
    m[0, chemistry.ELEMENT_COLUMN["Fe"]] = 0.0
    out = chemistry.fe_h(m)
    assert np.isnan(out[0]) and np.isfinite(out[1])


def test_cosmic_time_closed_form_matches_integral():
    for a in (0.3, 0.6, 1.0):
        assert units.cosmic_time_gyr(a) == pytest.approx(units.lookback_check(a), rel=1e-6)
    assert units.cosmic_time_gyr(1.0) == pytest.approx(13.80, abs=0.05)  # Planck-2013 age


def test_cylindrical_sign_convention():
    pos = np.array([[8.0, 0.0, 0.0], [0.0, 8.0, 0.0]])
    vel = np.array([[0.0, 200.0, 0.0], [-200.0, 0.0, 10.0]])  # counter-clockwise = prograde
    R, phi, cyl = cylindrical(pos, vel)
    assert np.allclose(R, 8.0)
    assert np.allclose(cyl[:, 1], 200.0)
    assert np.allclose(cyl[:, 0], 0.0)
    assert np.allclose(cyl[:, 2], [0.0, 10.0])


def _synthetic_catalogue(rng, n=20000, vrot=200.0, bulk=(30.0, -50.0, 80.0), axis=(0.3, -0.5, 0.8)):
    """A cold rotating disc, randomly oriented and boosted, in the catalogue format."""
    R = rng.uniform(1.0, 12.0, n)
    ph = rng.uniform(0, 2 * np.pi, n)
    z = rng.normal(0, 0.2, n)
    pos_g = np.column_stack((R * np.cos(ph), R * np.sin(ph), z))
    vel_g = np.column_stack((-vrot * np.sin(ph), vrot * np.cos(ph), np.zeros(n))) + rng.normal(0, 5, (n, 3))
    basis = _orthonormal_basis(np.asarray(axis, float))
    pos = pos_g @ basis.T
    vel = vel_g @ basis.T + np.asarray(bulk)
    radii = np.array([1.0, 8.0, 10.0])
    return {
        "star_pos": pos.astype(np.float32),
        "star_vel": vel.astype(np.float32),
        "star_mass": np.ones(n, np.float32),
        "star_a_form": np.full(n, 0.5, np.float32),
        "dm_pos": pos.astype(np.float32),
        "dm_vel": vel.astype(np.float32),
        "enclosed_radii": radii,
        "enclosed_mass": np.vstack([np.zeros(3)] + [radii * 1e10] + [np.zeros(3)] * 4),
        "meta": {"host_subhalo_vel": list(bulk)},
    }, np.asarray(axis, float) / np.linalg.norm(axis)


def test_frame_recovers_axis_bulk_velocity_and_rotation():
    rng = np.random.default_rng(1)
    cat, axis = _synthetic_catalogue(rng)
    fr = define_frame(cat)
    assert np.dot(fr.basis[:, 2], axis) == pytest.approx(1.0, abs=1e-4)
    assert np.allclose(fr.origin_vel, [30.0, -50.0, 80.0], atol=4.0)
    pos, vel = fr.to_galaxy(cat["star_pos"].astype(float), cat["star_vel"].astype(float))
    _, _, cyl = cylindrical(pos, vel)
    assert np.mean(cyl[:, 1]) == pytest.approx(200.0, abs=1.0)
    # circular speed from the enclosed-mass table: sqrt(G * 8e10 / 8)
    assert fr.vc(8.0) == pytest.approx(np.sqrt(units.G_KPC * 8e10 / 8.0), rel=1e-6)


def test_shrinking_sphere_finds_an_offset_centre_and_its_velocity():
    """A dense clump offset from the starting centre and moving in bulk is recovered."""
    from dmtracers.frames import shrinking_sphere

    rng = np.random.default_rng(5)
    centre, bulk = np.array([3.0, -2.0, 1.0]), np.array([40.0, -15.0, 5.0])
    clump = centre + rng.normal(0, 0.8, (20000, 3))
    background = rng.uniform(-25, 25, (20000, 3))
    pos = np.vstack((clump, background))
    vel = np.vstack((bulk + rng.normal(0, 30, (20000, 3)), rng.normal(0, 150, (20000, 3))))
    c, v, r_fin, n_fin = shrinking_sphere(pos, vel, r0=25.0, n_min=1000)
    assert np.linalg.norm(c - centre) < 0.1
    assert np.linalg.norm(v - bulk) < 5.0
    assert n_fin >= 1000 and r_fin < 5.0
