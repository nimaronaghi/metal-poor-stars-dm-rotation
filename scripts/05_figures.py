"""Step 5: publication figures (PDF + PNG) from the derived tables and results.

    python scripts/05_figures.py [--catalogues cache/catalogues] [--only fig05 fig06]

fig01 needs one compact particle catalogue (for the face-on map); every
other figure uses only files under ``data/derived`` and ``results``.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from dmtracers import plotting as P  # noqa: E402

FIG = ROOT / "figures"
RES = ROOT / "results"
DER = ROOT / "data" / "derived"


def _hosts():
    return {h["halo"]: h for h in json.loads((ROOT / "config" / "hosts.json").read_text())["hosts"]}


# --------------------------------------------------------------------------- Fig. 0
def fig0_geometry(catalogues: Path, halo: int = 6) -> None:
    """Face-on and edge-on stellar surface density with the mock-observer geometry."""
    from matplotlib.colors import LogNorm
    from matplotlib.patches import Circle

    from dmtracers.catalogue import check_catalogues, load_catalogue
    from dmtracers.observers import HostKinematics, observer_positions

    hosts = json.loads((ROOT / "config" / "hosts.json").read_text())["hosts"]
    check_catalogues(sorted(catalogues.glob("au*_s*.npz")), [h for h in hosts if h["halo"] == halo], primary_only=True)
    cfg = _hosts()[halo]
    hk = HostKinematics.from_catalogue(load_catalogue(catalogues / f"au{halo:02d}_s{cfg['primary_snap']:03d}.npz"))
    x, y, z = hk.st_pos.T
    m = hk.st_mass
    ext, zext, dpix = 14.0, 5.0, 0.2
    W, Hh = P.SINGLE, P.SINGLE * 1.2
    fig = plt.figure(figsize=(W, Hh))
    side = 0.64  # map width as a fraction of the figure width
    hmap = side * W / Hh  # equal-aspect map height in figure fraction
    top = 0.90  # leave room for a two-row legend above the map
    ax = fig.add_axes([0.15, top - hmap, side, hmap])
    hz = hmap * zext / ext
    ax2 = fig.add_axes([0.15, top - hmap - 0.035 - hz, side, hz])
    cax = fig.add_axes([0.15 + side + 0.02, top - hmap, 0.03, hmap])
    norm = LogNorm(1.0, 2e3)
    for a, (u, v, ylim) in ((ax, (x, y, ext)), (ax2, (x, z, zext))):
        bx = np.arange(-ext, ext + dpix, dpix)
        by = np.arange(-ylim, ylim + dpix, dpix)
        h, _, _ = np.histogram2d(u, v, bins=(bx, by), weights=m)
        img = a.imshow(
            (h / (dpix * 1e3) ** 2).T,
            origin="lower",
            cmap="Greys",
            norm=norm,
            extent=(bx[0], bx[-1], by[0], by[-1]),
            interpolation="nearest",
            rasterized=True,
            aspect="equal",
        )
    for sun in observer_positions():
        ax.add_patch(Circle(sun[:2], 4.0, fill=False, lw=0.6, ls=(0, (3, 2)), color=P.MP))
        ax.add_patch(Circle(sun[:2], 2.5, fill=False, lw=0.9, color=P.VMP))
        ax.plot(*sun[:2], marker="*", ms=6, color=P.ACCENT, mec="k", mew=0.35, zorder=5)
    for x0 in (8.0, -8.0):  # the two observers on the x axis, with their selection volumes cut at y = 0
        ax2.add_patch(Circle((x0, 0.0), 4.0, fill=False, lw=0.6, ls=(0, (3, 2)), color=P.MP))
        ax2.add_patch(Circle((x0, 0.0), 2.5, fill=False, lw=0.9, color=P.VMP))
    ax2.plot([8, -8], [0, 0], ls="", marker="*", ms=6, color=P.ACCENT, mec="k", mew=0.35, zorder=5)
    ax.set_xlim(-ext, ext)
    ax.set_ylim(-ext, ext)
    ax.set_ylabel(r"$y\ [\mathrm{kpc}]$")
    ax.tick_params(labelbottom=False)
    ax2.set_xlim(-ext, ext)
    ax2.set_ylim(-zext, zext)
    ax2.set_xlabel(r"$x\ [\mathrm{kpc}]$")
    ax2.set_ylabel(r"$z\ [\mathrm{kpc}]$")
    handles = [
        Line2D([], [], marker="*", ls="", color=P.ACCENT, mec="k", mew=0.35, ms=6.5, label=r"mock Sun, $R_0=8$ kpc"),
        Line2D([], [], color=P.MP, ls=(0, (3, 2)), lw=0.8, label=r"stars: $d<4$ kpc"),
        Line2D([], [], color=P.VMP, lw=0.9, label=r"DM ball: $d<2.5$ kpc"),
    ]
    fig.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.995),
        ncol=2,
        fontsize=6.4,
        handletextpad=0.3,
        columnspacing=1.0,
        handlelength=1.6,
    )
    P.panel_label(ax, f"Au-{halo}, $z={hk.meta['redshift']:.2f}$", loc="lower left")
    cb = fig.colorbar(img, cax=cax)
    cb.set_label(r"$\Sigma_\star\ [\mathrm{M_\odot\,pc^{-2}}]$")
    P.save(fig, FIG / "fig01_geometry")


# --------------------------------------------------------------------------- Fig. 1
def _rebin(h: np.ndarray, k: int) -> np.ndarray:
    n = len(h) // k
    return h[: n * k].reshape(n, k).mean(axis=1)


def fig1_distributions(examples=(6, 25, 7), frame: str = "dm10", z_max: float = 2.0, rebin: int = 4) -> None:
    """Bozorgnia et al. (2019)-style velocity distributions in the Solar torus.

    Default configuration follows that paper: 7 < R < 9 kpc, |z| < 2 kpc, velocity zero set by
    the dark matter (here: DM within 10 kpc), disc axis from the stars; 40 km/s bins.
    Upward triangles near the bottom of the v_phi panels mark the sample means.
    """
    H = np.load(DER / "torus_histograms.npz")
    edges = H["edges"][::rebin]
    c = 0.5 * (edges[1:] + edges[:-1])
    tests = pd.read_csv(DER / "torus_tests.csv")
    cfg = _hosts()
    comps = [("v_R", r"$v_R$"), ("v_phi", r"$v_\phi$"), ("v_z", r"$v_z$"), ("speed", r"$|\mathbf{v}|$")]
    fig, axes = plt.subplots(len(examples), 4, figsize=(P.DOUBLE, 1.6 * len(examples) + 0.4), sharey="row")
    for i, halo in enumerate(examples):
        snap = cfg[halo]["primary_snap"]
        key = f"{frame}_au{halo:02d}_s{snap:03d}"
        t = tests[(tests.halo == halo) & (tests.snap == snap) & (tests.z_max == z_max) & (tests.frame == frame)]
        for j, (comp, lab) in enumerate(comps):
            ax = axes[i, j]
            series = [
                (H[f"{key}_feh_lt_-1_dm_{comp}"], P.DM, "-", 1.3, "Dark matter"),
                (H[f"{key}_feh_lt_-1_st_{comp}"], P.MP, "-", 1.0, r"Stars, $[\mathrm{Fe/H}]<-1$"),
                (H[f"{key}_feh_lt_-2_st_{comp}"], P.VMP, "--", 0.9, r"Stars, $[\mathrm{Fe/H}]<-2$"),
            ]
            for hist, col, ls, lw, lab_s in series:
                ax.plot(c, _rebin(hist, rebin) * 1e3, color=col, ls=ls, lw=lw, label=lab_s, drawstyle="steps-mid")
            if comp == "speed":
                ax.set_xlim(0, 600)
                ax.set_xticks([0, 200, 400])
            else:
                ax.set_xlim(-480, 480)
                ax.set_xticks([-300, 0, 300])
            ax.set_ylim(0, None)
            for row_name, col, ypos in (("feh_lt_-1", P.MP, 0.95), ("feh_lt_-2", P.VMP, 0.82)):
                pval = t[t.population == row_name][f"{comp}_ks_p"].iloc[0]
                ax.text(
                    0.97,
                    ypos,
                    _fmt_p(pval),
                    transform=ax.transAxes,
                    ha="right",
                    va="top",
                    fontsize=6.2,
                    color=col,
                    bbox=dict(boxstyle="square,pad=0.05", fc="white", ec="none", alpha=0.75),
                )
            if comp == "v_phi":  # sample means, at separate heights in the empty strip above the axis
                for row_name, col, yy in (
                    ("feh_lt_-1", P.DM, 0.045),
                    ("feh_lt_-1", P.MP, 0.105),
                    ("feh_lt_-2", P.VMP, 0.165),
                ):
                    tr = t[t.population == row_name].iloc[0]
                    mean = tr["v_phi_dm_mean"] if col == P.DM else tr["v_phi_st_mean"]
                    ax.plot(
                        mean,
                        yy,
                        marker="^",
                        ms=4.0,
                        color=col,
                        mec="k" if col != P.DM else P.DM,
                        mew=0.3,
                        transform=ax.get_xaxis_transform(),
                        zorder=6,
                    )
            if i == len(examples) - 1:
                ax.set_xlabel(lab + r"$\ [\mathrm{km\,s^{-1}}]$")
            if j == 0:
                ax.set_ylabel(r"$f(v)\ [10^{-3}\,\mathrm{s\,km^{-1}}]$")
                P.panel_label(ax, f"Au-{halo}", loc="upper left")
    for i in range(len(examples)):  # common y-range per row, with head-room for the labels
        top = max(line.get_ydata().max() for ax in axes[i] for line in ax.get_lines() if len(line.get_ydata()) > 2)
        axes[i, 0].set_ylim(0, 1.3 * top)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    handles.append(Line2D([], [], marker="^", ls="", color="0.3", ms=4.5))
    labels.append(r"sample mean $\langle v_\phi\rangle$")
    fig.legend(
        handles, labels, loc="lower center", bbox_to_anchor=(0.5, 0.965), ncol=4, fontsize=7.2, columnspacing=1.6
    )
    fig.text(
        0.5,
        0.94,
        r"Solar torus $7<R<9$ kpc, $|z|<2$ kpc; velocity zero from the DM within 10 kpc; all star particles; "
        r"no $\alpha$ cut",
        ha="center",
        va="bottom",
        fontsize=6.4,
        color="0.3",
    )
    fig.subplots_adjust(wspace=0.08, hspace=0.16, top=0.92)
    P.save(fig, FIG / "fig02_velocity_distributions")


def _fmt_p(p: float) -> str:
    """KS p-value label: three significant figures from 10^-3 upwards (e.g. 0.0487), two below
    (e.g. 2.1 x 10^-11, 3.0 x 10^-30), with the mantissa carried correctly (9.96e-5 -> 1.0 x 10^-4)."""
    if not np.isfinite(p):
        return r"$p_{\rm KS}$ n/a"
    if p <= 0:
        return r"$p_{\rm KS}<10^{-300}$"
    if p >= 1e-3:
        return rf"$p_{{\rm KS}}={float(f'{p:.3g}')}$"
    e = int(np.floor(np.log10(p)))
    m = round(p / 10**e, 1)
    if m >= 10:
        m, e = m / 10, e + 1
    return rf"$p_{{\rm KS}}={m:.1f}\times10^{{{e}}}$"


# --------------------------------------------------------------------------- Fig. 3
#: Bozorgnia et al. (2019), Table 1 (level 3, |z| <= 2 kpc, [alpha/Fe] > 0.2): v_phi KS p-values and the
#: published range of star-particle numbers per halo (their Sec. 4).
B19_VPHI_P = {
    "[Fe/H]<-2": [3.8e-3, 1.4e-2, 1.6e-2, 1.4e-3, 0.045, 1.6e-5],
    "[Fe/H]<-3": [0.14, 0.92, 0.92, 0.11, 0.40, 0.020],
}
B19_N_RANGE = {"[Fe/H]<-2": (200, 420), "[Fe/H]<-3": (48, 130)}
REP_POPS = [  # (population label in replication_2019.csv, colour, marker, filled, legend label)
    ("[Fe/H]<-1", P.MP, "o", True, r"$[\mathrm{Fe/H}]<-1$"),
    ("[Fe/H]<-1, [a/Fe]>0.2", P.MP, "o", False, r"$[\mathrm{Fe/H}]<-1$, $[\alpha/\mathrm{Fe}]>0.2$"),
    ("[Fe/H]<-2, [a/Fe]>0.2", P.VMP, "s", True, r"$[\mathrm{Fe/H}]<-2$, $[\alpha/\mathrm{Fe}]>0.2$"),
    ("[Fe/H]<-3, [a/Fe]>0.2", P.ACCENT, "^", True, r"$[\mathrm{Fe/H}]<-3$, $[\alpha/\mathrm{Fe}]>0.2$"),
]


def fig_reconciliation() -> None:
    """Distributions differ (KS) where samples are large; means co-vary across galaxies."""
    rep = pd.read_csv(DER / "replication_2019.csv")
    rep = rep[rep.stars == "host_bound"]
    powr = pd.read_csv(DER / "replication_2019_power.csv")
    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(P.DOUBLE, 2.55))
    # (a) KS p-value of v_phi against sample size (log-log, nothing clipped)
    shown = rep[rep.population.isin([r[0] for r in REP_POPS])]
    pmin = shown.v_phi_ks_p[shown.v_phi_ks_p > 0].min()
    lo = 10 ** (np.floor(np.log10(pmin)) - 1)
    for name, col, mk, filled, lab in REP_POPS:
        g = rep[(rep.population == name) & rep.v_phi_ks_p.notna()]
        a1.scatter(
            g.n_star,
            g.v_phi_ks_p,
            s=13,
            marker=mk,
            facecolor=col if filled else "white",
            edgecolor=col,
            lw=0.8,
            label=lab,
            zorder=3,
        )
    for (key, (nlo, nhi)), mk in zip(B19_N_RANGE.items(), ("s", "^"), strict=True):
        for pv in B19_VPHI_P[key]:
            a1.plot([nlo, nhi], [pv, pv], color="0.55", lw=0.6, zorder=2)
            a1.plot(np.sqrt(nlo * nhi), pv, marker=mk, mfc="white", mec="k", mew=0.6, ms=3.6, ls="", zorder=4)
    for mk, cut in (("s", "-2"), ("^", "-3")):
        a1.plot(
            [],
            [],
            marker=mk,
            mfc="white",
            mec="k",
            ls="-",
            color="0.55",
            lw=0.6,
            ms=3.6,
            label=rf"B19, level 3, $<{cut}$, $\alpha$-rich",
        )
    a1.axhline(0.05, color="0.3", ls="--", lw=0.8)
    a1.text(3.5e3, 0.09, r"$p=0.05$", fontsize=6.3, color="0.3", ha="right")
    a1.set_xscale("log")
    a1.set_yscale("log")
    a1.set_xlim(3, 4e3)
    a1.set_ylim(lo, 30)
    a1.set_xlabel(r"star particles in the torus, $N_\star$")
    a1.set_ylabel(r"KS $p$-value of $v_\phi$ (DM vs stars)")
    a1.legend(loc="center left", fontsize=6.0, handletextpad=0.2, borderaxespad=0.2, labelspacing=0.25)
    # (b) sample-size sensitivity under a specified alternative
    q = (
        powr.groupby("n")
        .rejection_rate.agg(med="median", lo=lambda v: v.quantile(0.16), hi=lambda v: v.quantile(0.84), ngal="count")
        .reset_index()
    )
    a2.fill_between(q.n, q.lo, q.hi, color=P.MP, alpha=0.2, lw=0)
    a2.plot(q.n, q.med, "o-", color=P.MP, mec="k", mew=0.3, ms=3.4, lw=1.0)
    for name, col, _mk, _f, _lab in REP_POPS[1:]:
        n_typ = rep[rep.population == name].n_star.median()
        a2.axvline(n_typ, color=col, ls=":", lw=1.0)
    for key, (nlo, nhi) in B19_N_RANGE.items():
        a2.axvspan(nlo, nhi, color="0.88", lw=0, zorder=0)
        low = "-2" in key  # the curve is high inside the [Fe/H] < -2 band: label it at the bottom
        a2.text(
            np.sqrt(nlo * nhi),
            0.03 if low else 0.97,
            "L3\n" + ("$<-2$" if low else "$<-3$"),
            fontsize=6.0,
            ha="center",
            va="bottom" if low else "top",
            color="0.35",
        )
    a2.set_xscale("log")
    a2.set_xlim(5, 900)
    a2.set_ylim(0, 1.02)
    a2.set_xlabel(r"stars drawn from $[\mathrm{Fe/H}]<-1$, $N_\star$" + "\n(15 galaxies at 640)")
    a2.set_ylabel(r"KS rejection rate ($p<0.05$)")
    a2.text(
        0.04,
        0.55,
        "dotted: median level-4\nsample sizes of the\n" + r"$\alpha$-rich cuts",
        fontsize=6.0,
        transform=a2.transAxes,
        color="0.3",
        bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none", alpha=0.85),
    )
    # (c) first moments of the same samples across galaxies
    for name, col, mk, filled, lab in (REP_POPS[0], REP_POPS[2]):
        g = rep[(rep.population == name) & (rep.n_star >= 5)]
        a3.errorbar(
            g.st_vphi_mean,
            g.dm_vphi_mean,
            xerr=g.st_vphi_sem,
            fmt=mk,
            mfc=col if filled else "white",
            color=col,
            mec=col,
            ms=3.6,
            elinewidth=0.6,
            capsize=0,
            label=lab,
            zorder=3,
        )
        b, c0 = np.polyfit(g.st_vphi_mean, g.dm_vphi_mean, 1)
        xx = np.linspace(-100, 280, 10)
        a3.plot(xx, b * xx + c0, color=col, lw=0.9)
        r = np.corrcoef(g.st_vphi_mean, g.dm_vphi_mean)[0, 1]
        a3.text(
            0.04,
            0.95 if name == REP_POPS[0][0] else 0.86,
            rf"slope ${b:.2f}$, $r={r:.2f}$",
            transform=a3.transAxes,
            fontsize=6.3,
            color=col,
            va="top",
        )
    a3.plot([-100, 280], [-100, 280], color=P.GREY, ls=":", lw=0.8)
    a3.set_xlim(-100, 280)
    a3.set_ylim(-60, 220)
    a3.set_xlabel(r"$\langle v_\phi\rangle_\star$, torus $[\mathrm{km\,s^{-1}}]$")
    a3.set_ylabel(r"$\langle v_\phi\rangle_{\rm DM}$, torus $[\mathrm{km\,s^{-1}}]$")
    a3.legend(loc="lower right", fontsize=6.0)
    for ax, lab in zip((a1, a2, a3), "abc", strict=True):
        ax.set_title(f"({lab})", fontsize=7.5, pad=2, loc="left")
    fig.subplots_adjust(wspace=0.45)
    P.save(fig, FIG / "fig03_reconciliation")


# --------------------------------------------------------------------------- Fig. 4
def fig_dilution(example: int = 6) -> None:
    """Two-parameter mixture versus an equally flexible Gaussian (descriptive only)."""
    from scipy import stats

    C = np.load(RES / "dilution_curves.npz")
    fits = pd.read_csv(RES / "dilution_fits.csv").sort_values("w1_dm_vs_mixture").reset_index(drop=True)
    grid = C["grid"]
    e = C["hist_edges"]
    cen = 0.5 * (e[1:] + e[:-1])
    key = f"au{example:02d}"
    f, s0 = C[f"{key}_f_sigma0"]
    mu_g, sd_g = C[f"{key}_gauss"]
    pm = C[f"{key}_mp_kde"]
    gauss0 = stats.norm.pdf(grid, 0, s0)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(P.DOUBLE, 2.6), gridspec_kw={"width_ratios": [1.25, 1]})
    a1.plot(cen, C[f"{key}_dm_hist"] * 1e3, drawstyle="steps-mid", color=P.DM, lw=1.3, label="dark matter")
    a1.plot(grid, pm * 1e3, color=P.MP, lw=1.0, label=r"metal-poor stars ($[\mathrm{Fe/H}]<-1$, KDE)")
    a1.fill_between(grid, 0, f * pm * 1e3, color=P.MP, alpha=0.18, lw=0, label=rf"$f\times$ stars ($f={f:.2f}$)")
    a1.plot(
        grid,
        (f * pm + (1 - f) * gauss0) * 1e3,
        color=P.PURPLE,
        ls="--",
        lw=1.1,
        label=rf"mixture: $f\times$stars $+\,(1-f)\,N(0,{s0:.0f})$",
    )
    a1.plot(
        grid,
        stats.norm.pdf(grid, mu_g, sd_g) * 1e3,
        color=P.GREY,
        ls=":",
        lw=1.1,
        label=rf"single Gaussian $N({mu_g:.0f},{sd_g:.0f})$",
    )
    a1.set_xlim(-500, 500)
    a1.set_ylim(0, 1.15 * max(C[f"{key}_dm_hist"].max(), pm.max()) * 1e3)
    a1.set_xlabel(r"$v_\phi\ [\mathrm{km\,s^{-1}}]$ ($220/v_c$ units)")
    a1.set_ylabel(r"$f(v_\phi)\ [10^{-3}\,\mathrm{s\,km^{-1}}]$")
    P.panel_label(a1, rf"Au-{example}" + "\n" + r"$7<R<9$ kpc" + "\n" + r"$|z|<2$ kpc", loc="upper left")
    a1.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2, fontsize=6.0, handlelength=1.6, columnspacing=0.8)
    yy = np.arange(len(fits))
    a2.scatter(
        fits.w1_dm_vs_stars, yy, s=14, marker="D", color=P.MP, edgecolor="k", lw=0.3, label="stars themselves", zorder=3
    )
    a2.scatter(
        fits.w1_dm_vs_gaussian,
        yy,
        s=14,
        marker="o",
        facecolor="white",
        edgecolor=P.GREY,
        lw=0.9,
        label="single Gaussian (2 parameters)",
        zorder=3,
    )
    a2.scatter(
        fits.w1_dm_vs_mixture,
        yy,
        s=14,
        marker="s",
        color=P.PURPLE,
        edgecolor="k",
        lw=0.3,
        label="mixture (2 parameters)",
        zorder=4,
    )
    a2.set_yticks(yy)
    a2.set_yticklabels([f"Au-{h}" for h in fits.halo], fontsize=6.3)
    a2.tick_params(axis="y", which="both", length=0, right=False)
    a2.yaxis.set_minor_locator(plt.NullLocator())
    a2.set_xscale("log")
    _log_axis(a2.xaxis, [2, 5, 10, 20, 50])
    a2.set_xlim(1.5, 80)
    a2.set_ylim(-0.7, len(fits) - 0.3)
    a2.set_xlabel(r"in-sample Wasserstein-1 distance to the DM $v_\phi$ $[\mathrm{km\,s^{-1}}]$, $220/v_c$")
    a2.legend(
        loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2, fontsize=6.0, handletextpad=0.2, columnspacing=0.8
    )
    fig.subplots_adjust(wspace=0.3)
    P.save(fig, FIG / "fig04_dilution")


# --------------------------------------------------------------------------- Fig. 5
def _perturbed_hosts(per: pd.DataFrame) -> set:
    """Diagnostic split used in the text (per_host.csv is already in 220/v_c units)."""
    return set(per.loc[per.dm_ball_vphi_azstd >= 10.0, "halo"])


def fig2_relation() -> None:
    """Mean DM rotation versus mean metal-poor stellar rotation (the calibration)."""
    pr = pd.read_csv(RES / "logo_predictions.csv")
    summ = json.loads((RES / "summary.json").read_text())["scaled_220"]
    per = pd.read_csv(RES / "per_host.csv")
    perturbed = _perturbed_hosts(per)
    fig, ax = plt.subplots(figsize=(P.SINGLE, P.SINGLE * 1.0))
    lim = (-60, 260)
    xx = np.linspace(*lim, 10)
    ax.plot(xx, xx, color=P.GREY, ls=":", lw=0.9, zorder=1)
    ax.text(
        214,
        207,
        "stars = DM",
        rotation=45,
        transform_rotates_text=True,
        rotation_mode="anchor",
        color=P.GREY,
        fontsize=6.6,
        ha="center",
        va="top",
    )
    ax.axhline(0, color=P.GREY, ls="--", lw=0.7, zorder=1)
    ax.text(250, -4, "SHM: no rotation", color=P.GREY, fontsize=6.6, va="top", ha="right")
    b, a0 = summ["slope"], summ["intercept"]
    q = summ["intervals"]["ols_68"]["mean_half_width"]
    ax.fill_between(xx, a0 + b * xx - q, a0 + b * xx + q, color=P.MP, alpha=0.15, lw=0, zorder=0)
    ax.plot(xx, a0 + b * xx, color=P.MP, lw=1.3, zorder=2)
    hm = pr.groupby("halo")[["x_star", "y_true"]].mean()
    bg, ag = np.polyfit(hm.x_star, hm.y_true, 1)
    ax.plot(xx, ag + bg * xx, color="k", lw=0.8, ls="--", zorder=2)
    calm = ~pr.halo.isin(perturbed)
    ax.scatter(pr.x_star[calm], pr.y_true[calm], s=6, color="0.35", lw=0, alpha=0.8, zorder=3)
    ax.scatter(
        pr.x_star[~calm], pr.y_true[~calm], s=10, marker="^", facecolor="none", edgecolor=P.VMP, lw=0.6, zorder=3
    )
    ax.scatter(hm.x_star, hm.y_true, s=16, facecolor="white", edgecolor="k", lw=0.8, zorder=4)
    offsets = {7: (-34, 14), 19: (24, -18), 30: (22, -22)}
    for h in sorted(perturbed):
        ax.annotate(
            f"Au-{h}",
            (hm.loc[h, "x_star"], hm.loc[h, "y_true"]),
            xytext=offsets.get(h, (14, -18)),
            textcoords="offset points",
            fontsize=6.5,
            color=P.VMP,
            arrowprops=dict(arrowstyle="-", color=P.VMP, lw=0.5, shrinkA=0, shrinkB=2.5),
        )
    ax.set_xlim(lim)
    ax.set_ylim(-60, 230)
    ax.set_xlabel(r"$\langle v_\phi\rangle_{\rm MP\,stars}\ [\mathrm{km\,s^{-1}}]$ ($220/v_c$ units)")
    ax.set_ylabel(r"$\langle v_\phi\rangle_{\rm DM}\ [\mathrm{km\,s^{-1}}]$ ($220/v_c$ units)")
    m = summ["models"]
    txt = (
        rf"observers: slope ${b:.2f}$, $r={summ['pearson_r_rows']:.2f}$"
        + "\n"
        + rf"galaxy means: slope ${bg:.2f}$, $r={summ['host_mean_r']:.2f}$"
        + "\n"
        + rf"LOGO RMS {m['OLS(<v_phi>_MP)']['logo_rms']:.1f} with metal-poor stars; without:"
        + "\n"
        + rf"{m['Control: OLS(<v_phi>, -1<=[Fe/H]<-0.5)']['logo_rms']:.1f} ($-1\leq[\mathrm{{Fe/H}}]<-0.5$), "
        + rf"{m['Disc only: OLS(v_c, disc v_phi)']['logo_rms']:.1f} ($v_c$, disc), "
        + rf"{m['Training mean (no stars)']['logo_rms']:.1f} (mean)"
    )
    ax.text(
        0.03,
        0.97,
        txt,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=6.0,
        linespacing=1.3,
        zorder=6,
        bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none", alpha=1.0),
    )
    handles = [
        Line2D([], [], marker="o", ls="", color="0.35", ms=2.5, label="mock observer"),
        Line2D([], [], marker="^", ls="", mfc="none", mec=P.VMP, ms=3.5, label="observer, perturbed galaxy"),
        Line2D([], [], marker="o", ls="", mfc="white", mec="k", ms=4, label="galaxy mean"),
        Line2D([], [], color=P.MP, lw=1.3, label=r"observer fit $\pm$ typical 68% CV interval"),
        Line2D([], [], color="k", lw=0.8, ls="--", label="fit to galaxy means"),
    ]
    ax.legend(
        handles=handles,
        loc="upper left",
        bbox_to_anchor=(0.0, 0.78),
        fontsize=6.0,
        handletextpad=0.3,
        borderaxespad=0.3,
        labelspacing=0.3,
    )
    P.save(fig, FIG / "fig05_rotation_relation")


# --------------------------------------------------------------------------- Fig. 6
MODEL_GROUPS = [
    (
        "Baselines without metal-poor stars",
        [
            "SHM (no rotation)",
            "Training mean (no stars)",
            "Disc only: OLS(v_c, disc v_phi)",
            "Control: OLS(<v_phi>, -1<=[Fe/H]<-0.5)",
            "Control: ridge(moments, -1<=[Fe/H]<-0.5)",
        ],
    ),
    ("Identity hypothesis", ["Stars = DM (identity)"]),
    (
        "Linear calibrations",
        [
            "OLS(<v_phi>_MP)",
            "Huber(<v_phi>_MP)",
            "OLS(<v_phi>_MP, disc)",
            "Ridge(MP moments)",
            "Ridge(MP moments + disc)",
        ],
    ),
    (
        "Non-linear machine learning",
        [
            "GP(<v_phi>_MP)",
            "GP, RBF kernel only (<v_phi>_MP)",
            "GP(MP moments + disc)",
            "Gradient boosting (MP + disc)",
            "Random forest (MP + disc)",
        ],
    ),
]
MODEL_LABELS = {
    "SHM (no rotation)": r"SHM: $\langle v_\phi\rangle_{\rm DM}=0$",
    "Training mean (no stars)": "training-galaxy mean",
    "Disc only: OLS(v_c, disc v_phi)": r"OLS on $v_c$, disc $\langle v_\phi\rangle$",
    "Control: OLS(<v_phi>, -1<=[Fe/H]<-0.5)": r"OLS on $\langle v_\phi\rangle$, $-1\leq[\mathrm{Fe/H}]<-0.5$",
    "Control: ridge(moments, -1<=[Fe/H]<-0.5)": r"ridge, 9 moments, $-1\leq[\mathrm{Fe/H}]<-0.5$",
    "Stars = DM (identity)": r"$\langle v_\phi\rangle_{\rm DM}=\langle v_\phi\rangle_{\rm MP}$",
    "OLS(<v_phi>_MP)": r"OLS on $\langle v_\phi\rangle_{\rm MP}$",
    "Huber(<v_phi>_MP)": r"Huber on $\langle v_\phi\rangle_{\rm MP}$",
    "OLS(<v_phi>_MP, disc)": r"OLS on $\langle v_\phi\rangle_{\rm MP}$ + disc",
    "Ridge(MP moments)": "ridge, 11 MP moments",
    "Ridge(MP moments + disc)": "ridge, 11 MP moments + disc",
    "GP(<v_phi>_MP)": r"GP lin.+RBF, $\langle v_\phi\rangle_{\rm MP}$",
    "GP, RBF kernel only (<v_phi>_MP)": r"GP RBF only, $\langle v_\phi\rangle_{\rm MP}$",
    "GP(MP moments + disc)": "GP lin.+RBF, moments + disc",
    "Gradient boosting (MP + disc)": "gradient boosting, moments + disc",
    "Random forest (MP + disc)": "random forest, moments + disc",
}
BOOT_KEYS = {
    "Training mean (no stars)": "constant",
    "OLS(<v_phi>_MP)": "ols",
    "Stars = DM (identity)": "identity",
    "SHM (no rotation)": "zero",
    "Disc only: OLS(v_c, disc v_phi)": "disc_ols",
    "Control: OLS(<v_phi>, -1<=[Fe/H]<-0.5)": "control_ols",
    "Control: ridge(moments, -1<=[Fe/H]<-0.5)": "control_ridge",
    "Ridge(MP moments)": "ridge_mp_rich",
}
GRID_ORDER = [
    "linear (OLS / nested ridge)",
    "GP, linear + RBF",
    "GP, RBF only",
    "gradient boosting (nested)",
    "random forest (nested)",
]


def fig3_models() -> None:
    """Left: every model's LOGO error (forest plot); right: matched feature-set grid."""
    s = json.loads((RES / "summary.json").read_text())["scaled_220"]
    rows = []
    for gname, names in MODEL_GROUPS:
        rows.append(("group", gname))
        rows += [("model", n) for n in names if n in s["models"]]
    fig, (ax, ag) = plt.subplots(
        1, 2, figsize=(P.DOUBLE, 0.19 * len(rows) + 0.8), gridspec_kw={"width_ratios": [1.25, 1]}
    )
    yticks, ylab = [], []
    y = len(rows)
    xmax = (
        max(max(v["logo_rms"] for v in s["models"].values()), max(b["p97.5"] for b in s.get("bootstrap", {}).values()))
        * 1.06
    )
    for kind, name in rows:
        y -= 1
        if kind == "group":
            ax.text(
                0.01, y, name, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=6.8, family="cmb10"
            )
            if y < len(rows) - 1:
                ax.axhline(y + 0.55, color="0.85", lw=0.6, zorder=0)
            continue
        rms = s["models"][name]["logo_rms"]
        col = (
            P.GREY
            if name in MODEL_GROUPS[0][1]
            else P.PURPLE
            if name in MODEL_GROUPS[1][1]
            else P.MP
            if name in MODEL_GROUPS[2][1]
            else P.VMP
        )
        bk = BOOT_KEYS.get(name)
        if bk and bk in s.get("bootstrap", {}):
            bb = s["bootstrap"][bk]
            ax.plot([bb["p2.5"], bb["p97.5"]], [y, y], color=col, lw=0.8, solid_capstyle="butt")
            ax.plot([bb["p16"], bb["p84"]], [y, y], color=col, lw=2.6, solid_capstyle="butt", alpha=0.85)
        ax.plot(rms, y, "o", color=col, mec="k", mew=0.4, ms=4.2, zorder=3)
        ax.text(rms, y + 0.3, f"{rms:.1f}", fontsize=6.0, va="bottom", ha="center", color="0.25")
        yticks.append(y)
        ylab.append(MODEL_LABELS.get(name, name))
    ax.set_yticks(yticks)
    ax.set_yticklabels(ylab, fontsize=6.6)
    ax.tick_params(axis="y", which="both", length=0, right=False)
    ax.yaxis.set_minor_locator(plt.NullLocator())
    nf = s["particle_noise_floor_approx"]
    ax.axvline(nf, color="0.4", ls=":", lw=0.8)
    ax.text(nf + 0.6, -0.55, "approx. noise floor", fontsize=6.0, color="0.35", va="bottom", rotation=90)
    ax.set_xlabel(r"LOGO RMS error on $\langle v_\phi\rangle_{\rm DM}\ [\mathrm{km\,s^{-1}}]$")
    ax.set_xlim(0, xmax)
    ax.set_ylim(-0.7, len(rows) - 0.3)
    handles = [
        Line2D([], [], color="0.3", lw=2.6, label="68% galaxy bootstrap"),
        Line2D([], [], color="0.3", lw=0.8, label="95% galaxy bootstrap"),
    ]
    ax.legend(handles=handles, loc="lower right", fontsize=6.0, handlelength=1.4)
    ax.set_title("(a) all models", fontsize=7.5, pad=2, loc="left")
    # right: matched grid
    path = RES / "matched_grid.csv"
    if path.exists():
        grid = pd.read_csv(path)
        fs_style = {
            "mp_mean": ("o", r"$\langle v_\phi\rangle_{\rm MP}$"),
            "mp_rich": ("s", "11 moments"),
            "mp_rich_disc": ("D", "11 moments + disc"),
        }
        for i, fam in enumerate(GRID_ORDER):
            yy = len(GRID_ORDER) - 1 - i
            for j, (fs, (mk, _lab)) in enumerate(fs_style.items()):
                r = grid[(grid.family == fam) & (grid.features == fs)]
                if r.empty:
                    continue
                dy = (j - 1) * 0.22
                ag.plot(r.logo_rms.iloc[0], yy + dy, marker=mk, color=P.VMP, mec="k", mew=0.3, ms=4, ls="")
                ag.plot(
                    r.logo_rms_without_au7_au19.iloc[0],
                    yy + dy,
                    marker=mk,
                    mfc="white",
                    mec=P.VMP,
                    mew=0.8,
                    ms=4,
                    ls="",
                )
                ag.plot(
                    [r.logo_rms_without_au7_au19.iloc[0], r.logo_rms.iloc[0]],
                    [yy + dy, yy + dy],
                    color="0.8",
                    lw=0.6,
                    zorder=0,
                )
        ag.set_yticks(range(len(GRID_ORDER)))
        ag.set_yticklabels(GRID_ORDER[::-1], fontsize=6.6)
        ag.tick_params(axis="y", which="both", length=0, right=False)
        ag.yaxis.set_minor_locator(plt.NullLocator())
        ag.set_ylim(-1.75, len(GRID_ORDER) - 0.4)
        ag.set_xlabel(r"LOGO RMS error $[\mathrm{km\,s^{-1}}]$")
        handles = [
            Line2D([], [], marker=mk, ls="", color=P.VMP, mec="k", ms=4, label=lab) for mk, lab in fs_style.values()
        ]
        handles.append(Line2D([], [], marker="o", ls="", mfc="white", mec=P.VMP, ms=4, label="open: no Au-7, Au-19"))
        ag.legend(handles=handles, loc="lower right", fontsize=6.0, ncol=2, columnspacing=0.8, handletextpad=0.3)
        ag.set_title("(b) matched feature sets", fontsize=7.5, pad=2, loc="left")
    fig.subplots_adjust(wspace=0.55)
    P.save(fig, FIG / "fig06_model_comparison")


# --------------------------------------------------------------------------- Fig. 7
def _log_axis(axis, ticks):
    from matplotlib.ticker import FixedLocator, NullFormatter, ScalarFormatter

    axis.set_major_locator(FixedLocator(ticks))
    axis.set_major_formatter(ScalarFormatter())
    axis.set_minor_formatter(NullFormatter())


def fig4_per_galaxy() -> None:
    """Per-galaxy errors with and without stars, ordered by azimuthal DM variation (220/v_c units)."""
    per = pd.read_csv(RES / "per_host.csv")
    per["azstd"] = per.dm_ball_vphi_azstd  # already in 220/v_c units
    per = per.sort_values("azstd").reset_index(drop=True)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(P.DOUBLE, 2.7), gridspec_kw={"width_ratios": [1.3, 1]})
    yy = np.arange(len(per))
    for i, r in per.iterrows():
        a1.plot([r.rms_const, r.rms_ols], [i, i], color=P.MP if r.rms_ols < r.rms_const else P.VMP, lw=1.1, zorder=1)
    a1.scatter(per.rms_const, yy, s=15, facecolor="white", edgecolor="k", lw=0.7, zorder=2)
    a1.scatter(per.rms_ols, yy, s=15, color=P.MP, edgecolor="k", lw=0.4, zorder=3)
    a1.set_yticks(yy)
    a1.set_yticklabels(
        [f"Au-{h}" + ("$^{\\dagger}$" if r == "control" else "") for h, r in zip(per.halo, per.role, strict=True)],
        fontsize=6.6,
    )
    a1.tick_params(axis="y", which="both", length=0, right=False)
    a1.yaxis.set_minor_locator(plt.NullLocator())
    a1.set_xscale("log")
    a1.set_xlim(3, 100)
    _log_axis(a1.xaxis, [3, 5, 10, 20, 50, 100])
    a1.set_xlabel(r"LOGO RMS error of one galaxy $[\mathrm{km\,s^{-1}}]$")
    a1.set_ylim(-0.7, len(per) - 0.3)
    a1.text(0.98, 0.03, r"$\dagger$ control epoch", transform=a1.transAxes, fontsize=6.2, ha="right")
    handles = [
        Line2D([], [], marker="o", ls="", mfc="white", mec="k", ms=4, label="no stars (training mean)"),
        Line2D([], [], marker="o", ls="", color=P.MP, mec="k", ms=4, label="with stars (OLS)"),
        Line2D([], [], color=P.MP, lw=1.1, label="stars help"),
        Line2D([], [], color=P.VMP, lw=1.1, label="stars hurt"),
    ]
    a1.legend(
        handles=handles,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.01),
        ncol=4,
        fontsize=6.2,
        columnspacing=1.0,
        handlelength=1.4,
    )
    ctrl = per.role == "control"
    a2.plot([1, 100], [1, 100], color=P.GREY, ls=":", lw=0.8, label="error = scatter")
    a2.scatter(
        per.azstd[~ctrl], per.rms_ols[~ctrl], s=16, color=P.MP, edgecolor="k", lw=0.4, label="satellite-analogue epoch"
    )
    a2.scatter(
        per.azstd[ctrl],
        per.rms_ols[ctrl],
        s=16,
        marker="s",
        color=P.ACCENT,
        edgecolor="k",
        lw=0.4,
        label="control epoch",
    )
    labels = {  # galaxy -> (label, offset in points); leader lines keep each label tied to its marker
        7: ("Au-7", (-6, 9)),
        19: ("Au-19", (-8, 9)),
        30: ("Au-30", (8, -12)),
        17: ("Au-17", (-14, 9)),
        9: ("Au-9, 22", (-6, 14)),
    }
    for h, (lab, off) in labels.items():
        r = per[per.halo == h].iloc[0]
        a2.annotate(
            lab,
            (r.azstd, r.rms_ols),
            xytext=off,
            textcoords="offset points",
            fontsize=6.3,
            ha="right" if off[0] < 0 else "left",
            va="bottom" if off[1] > 0 else "top",
            arrowprops=dict(arrowstyle="-", color="0.4", lw=0.5, shrinkA=0, shrinkB=2.5),
        )
    a2.set_xscale("log")
    a2.set_yscale("log")
    a2.set_xlim(1.0, 100)
    a2.set_ylim(2, 60)
    _log_axis(a2.xaxis, [1, 2, 5, 10, 20, 50, 100])
    _log_axis(a2.yaxis, [2, 5, 10, 20, 50])
    a2.set_xlabel(r"azimuthal scatter of local $\langle v_\phi\rangle_{\rm DM}$ $[\mathrm{km\,s^{-1}}]$, $220/v_c$")
    a2.set_ylabel(r"LOGO RMS error, with stars $[\mathrm{km\,s^{-1}}]$")
    a2.legend(loc="upper left", fontsize=6.2)
    fig.subplots_adjust(wspace=0.3)
    P.save(fig, FIG / "fig07_per_galaxy")


# --------------------------------------------------------------------------- Fig. 8
ROB_GROUPS = [
    (
        "Stellar selection (one change at a time)",
        [
            ("selection", "standard"),
            ("selection", "no_errors"),
            ("selection", "feh_err_0.3"),
            ("selection", "feh_lt_-1.5"),
            ("selection", "feh_lt_-2"),
            ("selection", "alpha_rich"),
            ("selection", "zform_gt_1.8"),
            ("selection", "host_bound"),
            ("selection", "high_z_1kpc"),
            ("selection", "halo_lag_180"),
            ("selection", "d_2.5kpc"),
            ("selection", "d_1.5kpc"),
            ("selection", "dwarf_weighted"),
            ("selection", "number_weighted_noisy"),
            ("selection", "number_weighted"),
        ],
    ),
    (
        "Rest frame (axis and positions recomputed)",
        [("frame", "dm10"), ("frame", "subhalo"), ("frame", "stars10_axis5")],
    ),
    (
        "Velocity zero, same geometry",
        [
            ("frame", "vzero_dm10_both"),
            ("frame", "vzero_dm10_stars_only"),
            ("frame", "vzero_subhalo_both"),
            ("frame", "vzero_subhalo_stars_only"),
        ],
    ),
    ("Control: not metal-poor", [("selection", "control_feh_-1_-0.5")]),
    ("Dark-matter target", [("target", "dm_vphi_r15"), ("target", "dm_vphi_r40"), ("target", "dm_vphi_median")]),
    ("Epochs (equal weight per galaxy)", [("epochs", "all")]),
]
ROB_LABELS = {
    ("selection", "standard"): r"standard: V-weighted particles, $d<4$ kpc, $[\mathrm{Fe/H}]_{\rm obs}<-1$",
    ("selection", "no_errors"): "no metallicity or velocity errors",
    ("selection", "feh_err_0.3"): r"$\sigma_{\rm [Fe/H]}=0.3$ dex",
    ("selection", "feh_lt_-1.5"): r"$[\mathrm{Fe/H}]_{\rm obs}<-1.5$",
    ("selection", "feh_lt_-2"): r"$[\mathrm{Fe/H}]_{\rm obs}<-2$",
    ("selection", "alpha_rich"): r"$[\alpha/\mathrm{Fe}]>0.2$ (mean of O, Mg, Si)",
    ("selection", "zform_gt_1.8"): r"formed before $z=1.8$",
    ("selection", "high_z_1kpc"): r"$|z|>1$ kpc",
    ("selection", "halo_lag_180"): r"$|\mathbf{v}_{\rm obs}-\mathbf{v}_{\rm LSR}|>180\ \mathrm{km\,s^{-1}}$",
    ("selection", "d_2.5kpc"): r"$d<2.5$ kpc",
    ("selection", "d_1.5kpc"): r"$d<1.5$ kpc",
    ("selection", "dwarf_weighted"): "mass (dwarf) weighting",
    ("selection", "number_weighted_noisy"): "particle-number weighting",
    ("selection", "number_weighted"): "particle-number weighting, no errors",
    ("frame", "dm10"): r"DM rest frame ($r<10$ kpc)",
    ("frame", "subhalo"): "Subfind bulk velocity",
    ("frame", "stars10_axis5"): r"spin axis from $r<5$ kpc",
    ("frame", "vzero_dm10_both"): "inner-DM velocity zero, stars and DM",
    ("frame", "vzero_dm10_stars_only"): "inner-DM velocity zero, stars only",
    ("frame", "vzero_subhalo_both"): "Subfind velocity zero, stars and DM",
    ("frame", "vzero_subhalo_stars_only"): "Subfind velocity zero, stars only",
    ("selection", "control_feh_-1_-0.5"): r"$-1\leq[\mathrm{Fe/H}]_{\rm obs}<-0.5$ instead of $<-1$",
    ("target", "dm_vphi_r15"): r"DM ball $d<1.5$ kpc",
    ("target", "dm_vphi_r40"): r"DM ball $d<4$ kpc",
    ("selection", "host_bound"): "host-bound stars only (satellites removed)",
    ("target", "dm_vphi_median"): "median instead of mean",
    ("epochs", "all"): r"all 70 epochs ($z\leq1.5$)",
}


def fig5_robustness() -> None:
    rob = pd.read_csv(RES / "robustness.csv")

    def keyf(r):
        variant = {"selection": r.selection, "frame": r.frame, "target": r.target}.get(r.kind, r.epochs)
        return (r.kind, variant)

    rob["key"] = [keyf(r) for r in rob.itertuples()]
    have = set(rob.key)
    rows = []
    for gname, keys in ROB_GROUPS:
        keys = [k for k in keys if k in have]
        if keys:
            rows.append(("group", gname))
            rows += [("row", k) for k in keys]
    fig, ax = plt.subplots(figsize=(P.DOUBLE * 0.72, 0.165 * len(rows) + 0.75))
    y = len(rows)
    yt, yl = [], []
    for kind, k in rows:
        y -= 1
        if kind == "group":
            ax.text(
                0.01, y, k, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=6.6, family="cmb10"
            )
            if y < len(rows) - 1:
                ax.axhline(y + 0.55, color="0.85", lw=0.6, zorder=0)
            continue
        r = rob[rob.key == k].iloc[0]
        ax.plot([r.logo_rms_ols, r.logo_rms_constant], [y, y], color="0.75", lw=0.8, zorder=1)
        ax.plot(r.logo_rms_constant, y, "o", mfc="white", mec="k", mew=0.6, ms=3.5, zorder=2)
        is_control = k == ("selection", "control_feh_-1_-0.5")  # not metal-poor: drawn grey
        ax.plot(r.logo_rms_ols, y, "o", color=P.GREY if is_control else P.MP, mec="k", mew=0.4, ms=3.7, zorder=3)
        ax.text(1.02, y, f"{r.slope:.2f}", transform=ax.get_yaxis_transform(), fontsize=6.2, va="center", ha="left")
        yt.append(y)
        yl.append(ROB_LABELS[k])
    ax.text(
        1.02,
        len(rows) - 0.4,
        "slope",
        transform=ax.get_yaxis_transform(),
        fontsize=6.2,
        ha="left",
        va="center",
        family="cmb10",
    )
    ax.set_yticks(yt)
    ax.set_yticklabels(yl, fontsize=6.6)
    ax.tick_params(axis="y", which="both", length=0, right=False)
    ax.yaxis.set_minor_locator(plt.NullLocator())
    shown = rob[rob.key.isin([k for kind, k in rows if kind == "row"])]
    lo = min(shown.logo_rms_ols.min(), shown.logo_rms_constant.min())
    hi = max(shown.logo_rms_ols.max(), shown.logo_rms_constant.max())
    ax.set_xlim(max(0.0, 2 * np.floor((lo - 2) / 2)), 2 * np.ceil((hi + 2) / 2))
    ax.set_xlabel(r"LOGO RMS error on $\langle v_\phi\rangle_{\rm DM}\ [\mathrm{km\,s^{-1}}]$")
    handles = [
        Line2D([], [], marker="o", ls="", mfc="white", mec="k", ms=3.6, label="no stars (training mean)"),
        Line2D([], [], marker="o", ls="", color=P.MP, mec="k", ms=3.8, label="with stars (OLS)"),
        Line2D([], [], marker="o", ls="", color=P.GREY, mec="k", ms=3.8, label="control stars (OLS)"),
    ]
    ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.45, 1.0), ncol=3, fontsize=6.4)
    ax.set_ylim(-0.7, len(rows) - 0.3)
    P.save(fig, FIG / "fig08_robustness")


# --------------------------------------------------------------------------- Fig. 9
def fig7_learning_curve() -> None:
    """Exact (all subsets enumerated) error on a held-out galaxy versus training-set size."""
    lc = pd.read_csv(RES / "learning_curve.csv")
    s = json.loads((RES / "summary.json").read_text())["scaled_220"]
    fig, ax = plt.subplots(figsize=(P.SINGLE, 2.4))
    ax.fill_between(
        lc.n_train,
        lc.rms_ols_p16_galaxy,
        lc.rms_ols_p84_galaxy,
        color=P.MP,
        alpha=0.15,
        lw=0,
        label="central 68% of held-out galaxies",
    )
    ax.plot(lc.n_train, lc.rms_constant, "o-", color="k", mfc="white", ms=3.2, lw=0.9, label="no stars")
    ax.plot(lc.n_train, lc.rms_ols, "o-", color=P.MP, mec="k", mew=0.3, ms=3.4, lw=1.0, label="with stars (OLS)")
    nf = s["particle_noise_floor_approx"]
    ax.axhline(nf, color="0.4", ls=":", lw=0.8)
    ax.text(
        lc.n_train.max(), nf - 0.6, "approx. particle-noise floor", fontsize=6.0, ha="right", va="top", color="0.35"
    )
    from matplotlib.ticker import MaxNLocator

    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set_xlabel("number of training galaxies")
    ax.set_ylabel(r"RMS error on a held-out galaxy $[\mathrm{km\,s^{-1}}]$")
    ax.set_ylim(0, 40)
    ax.legend(loc="upper right", fontsize=6.3)
    P.save(fig, FIG / "fig09_learning_curve")


# --------------------------------------------------------------------------- Fig. 10
def fig6_direct_detection(example: str = "au06_o0") -> None:
    """Halo integral of one observer, and rate errors over all observers."""
    curves = np.load(RES / "eta_curves.npz")
    summ = json.loads((RES / "rate_summary.json").read_text())
    models = {k: v for k, v in summ.items() if not k.startswith("_")}
    masses = sorted({float(m) for d in models.values() for m in d})
    v = curves["vmin"]
    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(P.DOUBLE, 2.5), gridspec_kw={"width_ratios": [1.15, 1, 1]})
    styles = {
        "truth": (P.DM, "-", 1.5, "simulated DM"),
        "SHM": (P.GREY, "--", 1.0, "Standard Halo Model"),
        "stars as DM": (P.PURPLE, "-.", 1.0, "metal-poor stars as DM"),
        "true shape, no rotation": (P.VMP, ":", 1.3, "true shape, no rotation"),
        "true shape, stellar rotation": (P.MP, "-", 1.0, "true shape, stellar rotation"),
    }
    for name, (c, ls, lw, lab) in styles.items():
        key = "shm" if name == "SHM" else f"{example}|{name}"
        if key in curves:
            a1.plot(v, curves[key] * 1e3, color=c, ls=ls, lw=lw, label=lab)
    a1.set_yscale("log")
    a1.set_xlim(0, 800)
    a1.set_ylim(1e-3, 8)
    a1.set_xlabel(r"$v_{\rm min}\ [\mathrm{km\,s^{-1}}]$")
    a1.set_ylabel(r"$\eta(v_{\rm min})\ [10^{-3}\,\mathrm{s\,km^{-1}}]$")
    halo, obs = int(example[2:4]), int(example.split("_o")[1])
    a1.set_title(f"(a) Au-{halo}, observer {obs}", fontsize=7.2, pad=3, loc="left")
    a1.legend(loc="lower left", fontsize=6.0, handlelength=1.4, borderaxespad=0.2, handletextpad=0.4)

    def curve(ax, name, c, ls, mk, lab, filled=True):
        vals = [100 * models[name][f"{m:g}"]["rms"] for m in masses]
        ax.plot(masses, vals, color=c, ls=ls, marker=mk, ms=3.3, mfc=c if filled else "white", mec=c, lw=1.0, label=lab)

    curve(a2, "true shape, no rotation", P.VMP, ":", "v", r"rotation set to zero")
    curve(a2, "true shape, training-mean rotation", "0.25", "--", "o", "training-galaxy mean", filled=False)
    curve(a2, "true shape, stellar rotation", P.MP, "-", "o", "from metal-poor stars")
    a2.set_title("(b) oracle shape, rotation varied", fontsize=7.2, pad=3, loc="left")
    curve(a3, "SHM", P.GREY, "--", "s", "Standard Halo Model")
    curve(a3, "stars as DM", P.PURPLE, "-.", "D", "metal-poor stars as DM")
    curve(a3, "Gaussian: training mean", "0.25", "--", "o", "G: training mean", filled=False)
    curve(
        a3,
        "Gaussian: stellar rotation, training-mean dispersions",
        P.MP,
        ":",
        "o",
        r"G: $\langle v_\phi\rangle$ from stars",
        filled=False,
    )
    curve(a3, "Gaussian: stars only", P.MP, "-", "o", "G: all moments from stars")
    curve(a3, "Gaussian: true moments", "k", ":", "^", "G: true moments (reference)", filled=False)
    a3.set_title("(c) deployable models", fontsize=7.2, pad=3, loc="left")
    a3.text(
        0.03,
        0.03,
        "G: Gaussian inputs, cut at 544 km/s",
        transform=a3.transAxes,
        fontsize=6.0,
        ha="left",
        va="bottom",
        color="0.3",
    )
    for ax in (a2, a3):
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_ylim(1, 600)
        ax.set_xlabel(r"$m_\chi\ [\mathrm{GeV}]$")
        ax.legend(loc="upper right", fontsize=6.0, handlelength=1.8, borderaxespad=0.3)
    a2.set_ylabel(r"RMS of $R/R_{\rm true}-1$ [%]")
    a3.tick_params(labelleft=False)
    fig.subplots_adjust(wspace=0.12)
    pos = a1.get_position()
    a1.set_position([pos.x0, pos.y0, pos.width * 0.86, pos.height])
    P.save(fig, FIG / "fig10_direct_detection")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--catalogues", default=str(ROOT / "cache" / "catalogues"))
    ap.add_argument("--only", nargs="*")
    args = ap.parse_args()
    P.use_style()
    figs = {  # key -> builder, in the order of the README
        "fig01": lambda: fig0_geometry(Path(args.catalogues)),
        "fig02": fig1_distributions,
        "fig03": fig_reconciliation,
        "fig04": fig_dilution,
        "fig05": fig2_relation,
        "fig06": fig3_models,
        "fig07": fig4_per_galaxy,
        "fig08": fig5_robustness,
        "fig09": fig7_learning_curve,
        "fig10": fig6_direct_detection,
    }
    for name, fn in figs.items():
        if args.only and name not in args.only:
            continue
        fn()
        print("wrote", name, flush=True)


if __name__ == "__main__":
    main()
