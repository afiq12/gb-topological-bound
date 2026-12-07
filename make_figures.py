#!/usr/bin/env python3
"""
Reproduce the two figures of the paper from the files in results/.

    python make_figures.py

Writes figures/gw250114_gamma_max_posterior.png and figures/gamma_max_vs_mass.png.
Needs numpy, pandas and matplotlib.
"""
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator

HERE = Path(__file__).resolve().parent
RES, FIG = HERE / "results", HERE / "figures"
FIG.mkdir(exist_ok=True)

plt.rcParams.update({
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 8,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.direction": "out", "ytick.direction": "out",
    "savefig.dpi": 400, "savefig.bbox": "tight",
    "axes.titlelocation": "left",
})
BLUE, GREY = "#2a6f97", "0.35"
RG2 = (6.67430e-11 * 1.98847e30 / 299792458.0**2) ** 2   # (G Msun / c^2)^2 in m^2


def figure1():
    """Posterior of gamma_max for GW250114 (NRSur7dq4), with the GW150914 value of Chakravarti et al. (2022)."""
    g = np.load(RES / "GW250114_NRSur7dq4_gamma_max.npy") / 1e9
    med, g95 = np.median(g), np.percentile(g, 95)
    old_c, old_lo, old_hi = 2.804, 2.804 - 1.169, 2.804 + 7.946

    fig, ax = plt.subplots(figsize=(3.3, 2.5))
    h, e = np.histogram(g, bins=np.geomspace(g.min(), g.max(), 45))
    ax.stairs(h / h.max(), e, fill=True, color=BLUE, alpha=0.85, lw=0)
    ax.axvline(g95, color=BLUE, ls="--", lw=1, ymax=1.12 / 1.5)
    ax.text(g95 * 1.06, 0.62, f"95% bound\n{g95:.2f}", color=BLUE, fontsize=8, va="center")
    ax.errorbar([old_c], [1.22], xerr=[[old_c - old_lo], [old_hi - old_c]],
                fmt="o", ms=4, color="0.45", capsize=2, lw=1)
    ax.text(old_hi, 1.32, "GW150914, direct test", color="0.45", fontsize=8, ha="right", va="bottom")
    ax.text(med * 0.94, 0.9, "GW250114\n(this work)", color=BLUE, fontsize=8, ha="right", va="center")
    ax.set_xscale("log")
    ax.set_xlim(1.4, 12)
    t = [1.5, 2, 3, 5, 10]
    ax.xaxis.set_major_locator(FixedLocator(t))
    ax.xaxis.set_major_formatter(FixedFormatter([str(x) for x in t]))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_ylim(0, 1.5)
    ax.set_yticks([0, 0.5, 1])
    ax.set_xlabel(r"$\gamma_{\max}=\Delta A/16\pi$  ($10^9$ m$^2$)")
    ax.set_ylabel("Posterior density\n(peak = 1)")
    ax.set_title("GW250114 pins the bound precisely")
    fig.savefig(FIG / "gw250114_gamma_max_posterior.png")
    plt.close(fig)
    print(f"Figure 1: median {med:.3f}, 95% bound {g95:.3f} (10^9 m^2)")


def figure2():
    """gamma_max against source-frame total mass for the IMRPhenomXPHM analyses of seven events."""
    df = pd.read_csv(RES / "catalogue_summary.csv")
    d = df[df.peristiwa.str.contains("IMRPhenomXPHM") | (df.peristiwa == "GW250114")].copy()
    d["event"] = d.peristiwa.str.split(":").str[0]
    d = d.sort_values("Mtot_median_Msun").reset_index(drop=True)
    comb = d.gamma95_m2.min()   # combined 95% bound; equals the lightest event's (see paper)

    fig, ax = plt.subplots(figsize=(3.25, 2.7))
    M = np.geomspace(10, 220, 50)
    ax.plot(M, 0.29 * M**2 * RG2, ls="--", lw=1, color="0.6", zorder=1)
    ax.text(105, 0.29 * 105**2 * RG2 * 0.2, r"$\kappa M^2$," + "\n" + r"$\kappa=0.29$",
            color="0.45", fontsize=8, ha="left", va="center")
    ax.axhline(comb, ls=":", lw=1, color=BLUE, zorder=1)
    ax.text(215, comb * 0.8, "combined 95% bound", color=BLUE, fontsize=8, ha="right", va="top")
    for _, r in d.iterrows():
        c = BLUE if r.event == "GW250114" else GREY
        ax.errorbar(r.Mtot_median_Msun, r.gamma_max_median_m2,
                    yerr=[[r.gamma_max_median_m2 - r.gamma_max_q05_m2],
                          [r.gamma95_m2 - r.gamma_max_median_m2]],
                    fmt="o", ms=4, color=c, lw=1, capsize=1.5, zorder=3)
    labels = {"GW190924": (1.0, 0.5, "left"), "GW250114": (0.9, 1.9, "right"), "GW190521": (0.9, 1.0, "right")}
    for ev, (fx, fy, ha) in labels.items():
        r = d[d.event == ev].iloc[0]
        ax.text(r.Mtot_median_Msun * fx, r.gamma_max_median_m2 * fy, ev, fontsize=8, ha=ha,
                va="center", color=BLUE if ev == "GW250114" else GREY)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(10, 230)
    ax.set_ylim(4e7, 8e10)
    xt = [10, 20, 50, 100, 200]
    ax.xaxis.set_major_locator(FixedLocator(xt))
    ax.xaxis.set_major_formatter(FixedFormatter([str(x) for x in xt]))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_yticks([1e8, 1e9, 1e10])
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_xlabel(r"Source-frame total mass $M$ ($M_\odot$)")
    ax.set_ylabel(r"$\gamma_{\max}=\Delta A/16\pi$ (m$^2$)")
    ax.set_title("Lighter mergers give tighter bounds")
    fig.savefig(FIG / "gamma_max_vs_mass.png")
    plt.close(fig)
    print(f"Figure 2: combined 95% bound {comb:.3e} m^2")


if __name__ == "__main__":
    figure1()
    figure2()
