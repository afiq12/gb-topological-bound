#!/usr/bin/env python3
"""
Reproduce Figure 1 of the paper and the combined bound from the files in results/.

  python make_figures.py

Writes figures/fig_bounds.png and prints the combined 95% bound.
Panel a: gamma_max posteriors of the four lightest binary black holes (IMRPhenomXPHM).
Panel b: gamma_max against source-frame total mass for 60 catalogue events and GW250114.
Panel c: probability that at least one event violates the second law, 1 - prod_k [1 - F_k(gamma)].
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
FIG = os.path.join(HERE, "figures")
RG2 = (1.3271244e20 / 299792458.0**2) ** 2      # (G Msun / c^2)^2 in m^2
LIGHT = ["GW241109_115924", "GW240413_022019", "GW230627_015337",
         "GW190924_021846", "GW240925_005809"]


def combined_bound(samples, cred=0.95):
    """Root of 1 - prod_k [1 - F_k(gamma)] = cred, F_k the empirical CDF of gamma_max."""
    lo, hi = 0.0, max(s.max() for s in samples)
    P = lambda g: 1.0 - np.prod([1.0 - np.mean(s < g) for s in samples])
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if P(mid) >= cred:
            hi = mid
        else:
            lo = mid
    return hi


def main():
    S = {e: np.load(os.path.join(RES, f"{e}_IMRPhenomXPHM_gamma_max.npy")) for e in LIGHT}
    df = pd.read_csv(os.path.join(RES, "catalogue_summary.csv"))
    df["event"] = df.peristiwa.str.extract(r"^(GW\d{6}(?:_\d{6})?)", expand=False)
    ref = df[df.peristiwa.str.contains("IMRPhenomXPHM")]
    g250 = pd.read_csv(os.path.join(RES, "gw250114_summary.csv")).iloc[0]

    g95 = combined_bound(list(S.values()))
    # every other catalogue event has its 5th percentile above this value,
    # so it adds no probability of violation and cannot change the bound
    others = ref[~ref.event.isin(LIGHT)]
    print(f"Combined 95% bound: gamma <= {g95:.3e} m^2 (sqrt {np.sqrt(g95)/1e3:.1f} km)")
    print(f"Lowest 5th percentile among the other {len(others)} events: "
          f"{others.gamma_max_q05_m2.min():.3e} m^2")

    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
    blue = "#1f5fa8"
    fig = plt.figure(figsize=(5.0, 4.05))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 0.6], wspace=0.42, hspace=0.62,
                          left=0.085, right=0.985, bottom=0.105, top=0.94)
    a, b, pc = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])
    bins = np.linspace(0.75, 1.75, 81)
    cols = dict(zip(LIGHT[:4], [blue, "#444444", "#8c8c8c", "#c0c0c0"]))
    for i, (e, c) in enumerate(cols.items()):
        h, edges = np.histogram(S[e] / 1e8, bins=bins)
        lw = 1.3 if i == 0 else 0.9
        a.step(edges[:-1], h / h.max(), where="post", color=c, lw=lw)
        yy = 1.08 - 0.125 * i
        a.plot([1.43, 1.49], [yy, yy], color=c, lw=lw)
        a.text(1.51, yy, e[:8], fontsize=7, va="center", color=blue if i == 0 else "k")
    a.axvline(g95 / 1e8, color="k", ls="--", lw=0.8)
    a.text(g95 / 1e8 + 0.02, 1.40, f"combined 95% bound, {g95/1e8:.2f}", va="top", fontsize=7)
    a.set_xlim(0.75, 1.78); a.set_ylim(0, 1.42); a.set_yticks([0, 0.5, 1])
    a.set_xlabel(r"$\gamma_{\max}$ ($10^{8}$ m$^2$)"); a.set_ylabel("Posterior density (peak = 1)")
    a.set_title("The lightest mergers set the bound", fontsize=8, loc="left")

    x, y = ref.Mtot_median_Msun.values, ref.gamma_max_median_m2.values
    b.errorbar(x, y, yerr=[y - ref.gamma_max_q05_m2.values, ref.gamma95_m2.values - y],
               fmt="o", ms=2.2, color="#6e6e6e", ecolor="#b5b5b5", elinewidth=0.6, mew=0)
    xx = np.array([10, 330]); b.plot(xx, 0.28 * xx**2 * RG2, color="k", lw=0.7, ls="--")
    m, lo, hi = g250.gamma_max_median_m2, g250.gamma_max_q05_m2, g250.gamma95_m2
    b.errorbar([g250.Mtot_median_Msun], [m], yerr=[[m - lo], [hi - m]], fmt="o", ms=3.6,
               color=blue, ecolor=blue, elinewidth=0.8, zorder=4)
    # GW150914, direct method: Chakravarti, Ghosh and Sarkar, PRD 106, L041503 (2022)
    b.errorbar([64.9], [2.804e9], yerr=[[1.169e9], [7.946e9]], fmt="D", ms=3.4, mfc="white",
               mec="k", ecolor="k", elinewidth=0.6, mew=0.7, zorder=3)
    b.set_xscale("log"); b.set_yscale("log"); b.set_xlim(10, 330); b.set_ylim(6e7, 1.2e11)
    b.set_xticks([10, 20, 50, 100, 200]); b.set_xticklabels(["10", "20", "50", "100", "200"])
    b.minorticks_off()
    b.text(74, 1.75e9, "GW250114", color=blue, fontsize=7, va="center")
    b.text(58, 1.25e10, "GW150914,\ndirect method", fontsize=7, ha="right", va="bottom")
    b.text(14.2, 7.6e7, "GW241109", fontsize=7, va="center")
    b.text(235, 5.2e8, r"$\kappa M^{2}$," + "\n" + r"$\kappa=0.28$", fontsize=7, ha="center", va="top")
    b.plot([235, 235], [6.0e8, 3.0e10], color="k", lw=0.4)
    b.set_xlabel(r"Source-frame total mass $M$ ($M_\odot$)")
    b.set_ylabel(r"$\gamma_{\max}=\Delta A/16\pi$ (m$^2$)")
    b.set_title(r"The bound scales as $M^{2}$", fontsize=8, loc="left")
    grid = np.linspace(0.85e8, 1.45e8, 601)
    Fk = {e: np.array([np.mean(S[e] < g) for g in grid]) for e in LIGHT}
    Pc = 1.0 - np.prod([1.0 - Fk[e] for e in LIGHT], axis=0)
    for e, col in cols.items():
        pc.plot(grid / 1e8, Fk[e], color=col, lw=1.3 if col == blue else 0.9)
    pc.plot(grid / 1e8, Pc, color="k", lw=1.5)
    pc.axhline(0.95, color="k", ls=":", lw=0.7); pc.axvline(g95 / 1e8, color="k", ls="--", lw=0.8)
    pc.text(0.855, 0.97, "0.95", fontsize=7, va="bottom")
    pc.text(0.865, 0.66, "all events\ncombined", fontsize=7, ha="left", va="center")
    pc.plot([0.945, 1.012], [0.66, 0.66], color="k", lw=0.4)
    pc.text(1.30, 0.30, "single events,\ncolors as in a", fontsize=7, ha="left", va="center")
    pc.set_xlim(0.85, 1.45); pc.set_ylim(0, 1.12); pc.set_yticks([0, 0.5, 1])
    pc.set_xlabel(r"$\gamma$ ($10^{8}$ m$^2$)"); pc.set_ylabel("P(violation)")
    pc.set_title("The combined curve crosses 0.95 at the bound", fontsize=8, loc="left", pad=8)
    for ax, lab, dx in ((a, "a", -0.2), (b, "b", -0.24), (pc, "c", -0.085)):
        ax.text(dx, 1.10 if lab == "c" else 1.02, lab, transform=ax.transAxes, fontweight="bold", fontsize=9, va="bottom")

    os.makedirs(FIG, exist_ok=True)
    out = os.path.join(FIG, "fig_bounds.png")
    fig.savefig(out, dpi=400, bbox_inches="tight", pad_inches=0.03)
    print("Wrote", out)


if __name__ == "__main__":
    main()
