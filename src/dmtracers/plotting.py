"""Journal-style figure defaults (JCAP / PRD / MNRAS conventions).

* Computer-Modern text and mathematics without a LaTeX installation,
* inward ticks on all four sides with minor ticks, thin frames, no grid,
* single-column (3.4 in) and double-column (7.0 in) widths,
* an Okabe-Ito palette checked for colour-vision deficiency
  (``tools/validate_palette.py``); dark matter is always drawn in black.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt

SINGLE = 3.4  # inches, one journal column
DOUBLE = 7.0  # inches, full page width

#: Role-based colours (fixed assignment; never cycled).
DM = "#000000"
MP = "#D55E00"  # metal-poor stars, [Fe/H] < -1
VMP = "#0072B2"  # very metal-poor stars, [Fe/H] < -2
ACCENT = "#E69F00"  # third series
ACCENT2 = "#009E73"  # fourth series (not adjacent to PURPLE)
PURPLE = "#CC79A7"
GREY = "#7F7F7F"


def use_style() -> None:
    mpl.rcParams.update(
        {
            "font.family": "serif",
            "font.serif": ["cmr10", "Computer Modern Roman", "DejaVu Serif"],
            "mathtext.fontset": "cm",
            "axes.formatter.use_mathtext": True,
            "axes.unicode_minus": True,
            "font.size": 8.5,
            "axes.labelsize": 9,
            "axes.titlesize": 9,
            "legend.fontsize": 7.5,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "axes.linewidth": 0.7,
            "lines.linewidth": 1.1,
            "lines.markersize": 3.5,
            "xtick.direction": "in",
            "ytick.direction": "in",
            "xtick.top": True,
            "ytick.right": True,
            "xtick.minor.visible": True,
            "ytick.minor.visible": True,
            "xtick.major.size": 3.5,
            "ytick.major.size": 3.5,
            "xtick.minor.size": 1.8,
            "ytick.minor.size": 1.8,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
            "xtick.minor.width": 0.5,
            "ytick.minor.width": 0.5,
            "legend.frameon": False,
            "legend.handlelength": 1.8,
            "axes.grid": False,
            "figure.dpi": 150,
            "savefig.dpi": 300,
            "savefig.bbox": "tight",
            "savefig.pad_inches": 0.02,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def save(fig, path: str | Path, formats=("pdf", "png")) -> None:
    """Save a figure as vector PDF (for papers) and 300-dpi PNG (for the README)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    for fmt in formats:
        fig.savefig(path.with_suffix(f".{fmt}"))
    plt.close(fig)


def panel_label(ax, text: str, loc: str = "upper left") -> None:
    """Small in-axes label such as 'Au-6' or '(a)'."""
    from matplotlib.offsetbox import AnchoredText

    at = AnchoredText(text, loc=loc, frameon=False, prop={"size": 8}, pad=0.2, borderpad=0.3)
    ax.add_artist(at)
