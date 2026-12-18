"""Physical constants, Auriga/Arepo unit conversions and a flat LCDM clock."""

from __future__ import annotations

import numpy as np
from scipy import integrate

#: Gravitational constant in kpc (km/s)^2 / Msun.
G_KPC = 4.30091727e-6

#: Seconds per Gyr and kpc per km, used for the cosmic clock.
_KM_PER_KPC = 3.0856775814913673e16
_S_PER_GYR = 3.15576e16


def length_to_kpc(a: float, h: float) -> float:
    """Factor converting Arepo comoving Mpc/h to physical kpc."""
    return 1000.0 * a / h


def mass_to_msun(h: float) -> float:
    """Factor converting Arepo 1e10 Msun/h to Msun."""
    return 1.0e10 / h


def velocity_to_kms(a: float) -> float:
    """Factor converting Arepo snapshot velocities to peculiar km/s."""
    return float(np.sqrt(a))


def potential_to_kms2(a: float) -> float:
    """Factor converting the Arepo snapshot potential to physical (km/s)^2."""
    return 1.0 / a


def cosmic_time_gyr(a, omega_m: float = 0.307, h: float = 0.6777):
    """Age of a flat LCDM universe at scale factor(s) ``a`` in Gyr.

    Uses the closed form for matter + Lambda, which is exact for the Planck-2013
    parameters adopted by Auriga (radiation is negligible at the epochs used).
    """
    a = np.asarray(a, dtype=float)
    omega_l = 1.0 - omega_m
    h0 = 100.0 * h / _KM_PER_KPC * 1e-3  # 1/s  (km/s/Mpc -> 1/s)
    x = np.sqrt(omega_l / omega_m) * np.power(np.clip(a, 0.0, None), 1.5)
    t = 2.0 / (3.0 * np.sqrt(omega_l) * h0) * np.arcsinh(x)
    return t / _S_PER_GYR


def lookback_check(a: float, omega_m: float = 0.307, h: float = 0.6777) -> float:
    """Numerical cross-check of :func:`cosmic_time_gyr` (used by the tests)."""
    omega_l = 1.0 - omega_m
    h0 = 100.0 * h / _KM_PER_KPC * 1e-3

    def integrand(x):
        return 1.0 / (x * h0 * np.sqrt(omega_m / x**3 + omega_l))

    val, _ = integrate.quad(integrand, 1e-8, a, limit=200)
    return val / _S_PER_GYR
