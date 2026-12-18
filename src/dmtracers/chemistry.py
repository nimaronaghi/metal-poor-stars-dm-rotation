"""Stellar abundance ratios from Auriga ``GFM_Metals`` mass fractions.

Auriga tracks nine elements per star particle in the order
H, He, C, N, O, Ne, Mg, Si, Fe (Grand et al. 2017). Abundance ratios are
expressed relative to the Asplund et al. (2009) photospheric solar values.
"""

from __future__ import annotations

import numpy as np

#: Column of each element in ``GFM_Metals``.
ELEMENT_COLUMN = {"H": 0, "He": 1, "C": 2, "N": 3, "O": 4, "Ne": 5, "Mg": 6, "Si": 7, "Fe": 8}

#: Standard atomic weights (u).
ATOMIC_MASS = {
    "H": 1.008,
    "He": 4.0026,
    "C": 12.011,
    "N": 14.007,
    "O": 15.999,
    "Ne": 20.180,
    "Mg": 24.305,
    "Si": 28.085,
    "Fe": 55.845,
}

#: Asplund et al. (2009) solar photospheric abundances, log eps = log10(N_X/N_H) + 12.
ASPLUND09_LOGEPS = {
    "H": 12.00,
    "He": 10.93,
    "C": 8.43,
    "N": 7.83,
    "O": 8.69,
    "Ne": 7.93,
    "Mg": 7.60,
    "Si": 7.51,
    "Fe": 7.50,
}


def _log_number_ratio(metals: np.ndarray, x: str, y: str) -> np.ndarray:
    """log10(N_x / N_y) from mass fractions; NaN where either fraction is <= 0."""
    mx = metals[:, ELEMENT_COLUMN[x]].astype(float)
    my = metals[:, ELEMENT_COLUMN[y]].astype(float)
    out = np.full(len(metals), np.nan)
    ok = (mx > 0) & (my > 0)
    out[ok] = np.log10((mx[ok] / ATOMIC_MASS[x]) / (my[ok] / ATOMIC_MASS[y]))
    return out


def bracket(metals: np.ndarray, x: str, y: str) -> np.ndarray:
    """Solar-scaled abundance ratio [X/Y] = log10(N_X/N_Y) - log10(N_X/N_Y)_sun."""
    solar = ASPLUND09_LOGEPS[x] - ASPLUND09_LOGEPS[y]
    return _log_number_ratio(metals, x, y) - solar


def fe_h(metals: np.ndarray) -> np.ndarray:
    """[Fe/H] of each star particle."""
    return bracket(metals, "Fe", "H")


def alpha_fe(metals: np.ndarray) -> np.ndarray:
    """[alpha/Fe] as defined by Bozorgnia et al. (2019, Eq. 3.1): the mean of [O/Fe], [Mg/Fe], [Si/Fe].

    This is the definition used for every alpha selection in this project.
    """
    return (bracket(metals, "O", "Fe") + bracket(metals, "Mg", "Fe") + bracket(metals, "Si", "Fe")) / 3.0


def alpha_fe_summed(metals: np.ndarray) -> np.ndarray:
    """Alternative [alpha/Fe] from the summed number abundance of O, Mg and Si (not used in the analysis).

    [alpha/Fe] = log10(sum N_alpha / N_Fe) - log10(sum N_alpha / N_Fe)_sun. Because oxygen dominates the
    sum by number, this selects a very different population from :func:`alpha_fe`; it is kept only to
    document the effect of the definition (an earlier version of this project used it by mistake).
    """
    n_alpha = np.zeros(len(metals))
    for el in ("O", "Mg", "Si"):
        n_alpha += metals[:, ELEMENT_COLUMN[el]].astype(float) / ATOMIC_MASS[el]
    n_fe = metals[:, ELEMENT_COLUMN["Fe"]].astype(float) / ATOMIC_MASS["Fe"]
    sun_alpha = sum(10 ** (ASPLUND09_LOGEPS[el] - 12.0) for el in ("O", "Mg", "Si"))
    sun_fe = 10 ** (ASPLUND09_LOGEPS["Fe"] - 12.0)
    out = np.full(len(metals), np.nan)
    ok = (n_alpha > 0) & (n_fe > 0)
    out[ok] = np.log10(n_alpha[ok] / n_fe[ok]) - np.log10(sun_alpha / sun_fe)
    return out
