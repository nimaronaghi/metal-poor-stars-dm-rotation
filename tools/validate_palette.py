"""Colour-vision-deficiency check for the figure palette.

Python port of the core checks of a categorical-palette validator: chroma floor
(OKLCH C >= 0.10), CVD separation (OKLab Delta E x100 >= 8 between every pair
under the Machado, Oliveira & Fernandes 2009 protan/deutan simulations at
severity 1.0; tritan reported) and the normal-vision floor (Delta E >= 15).

    python tools/validate_palette.py "#D55E00,#0072B2,#009E73"
"""

from __future__ import annotations

import itertools
import sys

import numpy as np

MACHADO = {
    "protan": np.array(
        [[0.152286, 1.052583, -0.204868], [0.114503, 0.786281, 0.099216], [-0.003882, -0.048116, 1.051998]]
    ),
    "deutan": np.array(
        [[0.367322, 0.860646, -0.227968], [0.280085, 0.672501, 0.047413], [-0.011820, 0.042940, 0.968881]]
    ),
    "tritan": np.array(
        [[1.255528, -0.076749, -0.178779], [-0.078411, 0.930809, 0.147602], [0.004733, 0.691367, 0.303900]]
    ),
}


def _lin(hexcol: str) -> np.ndarray:
    h = hexcol.strip().lstrip("#")
    c = np.array([int(h[i : i + 2], 16) / 255 for i in (0, 2, 4)])
    return np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)


def _oklab(rgb_lin: np.ndarray) -> np.ndarray:
    r, g, b = rgb_lin
    l_ = np.cbrt(0.4122214708 * r + 0.5363325363 * g + 0.0514459929 * b)
    m_ = np.cbrt(0.2119034982 * r + 0.6806995451 * g + 0.1073969566 * b)
    s_ = np.cbrt(0.0883024619 * r + 0.2817188376 * g + 0.6299787005 * b)
    return np.array(
        [
            0.2104542553 * l_ + 0.7936177850 * m_ - 0.0040720468 * s_,
            1.9779984951 * l_ - 2.4285922050 * m_ + 0.4505937099 * s_,
            0.0259040371 * l_ + 0.7827717662 * m_ - 0.8086757660 * s_,
        ]
    )


def delta_e(h1: str, h2: str, kind: str | None = None) -> float:
    a, b = _lin(h1), _lin(h2)
    if kind:
        a = np.clip(MACHADO[kind] @ a, 0, 1)
        b = np.clip(MACHADO[kind] @ b, 0, 1)
    return float(100 * np.linalg.norm(_oklab(a) - _oklab(b)))


def report(palette: list[str]) -> bool:
    ok = True
    for c in palette:
        L, A, B = _oklab(_lin(c))
        chroma = float(np.hypot(A, B))
        flag = "PASS" if chroma >= 0.10 else "WARN (reads grey)"
        print(f"{c}: OKLCH L={L:.2f} C={chroma:.3f}  {flag}")
    for i, j in itertools.combinations(range(len(palette)), 2):
        p, q = palette[i], palette[j]
        cvd = min(delta_e(p, q, "protan"), delta_e(p, q, "deutan"))
        nor = delta_e(p, q)
        tri = delta_e(p, q, "tritan")
        state = "PASS" if cvd >= 8 and nor >= 15 else ("WARN" if cvd >= 6 and nor >= 15 else "FAIL")
        ok &= state != "FAIL"
        print(f"{p} vs {q}: CVD dE {cvd:5.1f}  normal dE {nor:5.1f}  tritan dE {tri:5.1f}  {state}")
    return ok


if __name__ == "__main__":
    pal = sys.argv[1].split(",") if len(sys.argv) > 1 else ["#D55E00", "#0072B2", "#009E73", "#CC79A7"]
    sys.exit(0 if report(pal) else 1)
