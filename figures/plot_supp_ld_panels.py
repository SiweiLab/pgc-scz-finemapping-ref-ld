#!/usr/bin/env python3
"""Supplementary Fig. 12: joint SuSiEx with six pairs of European + East Asian reference LD, against the benchmark.

a  AUPRC difference from the primary pair, locus-bootstrap 95% CI (AUPRC over all 389 positives, printed at the right)
b  exact top-variant recovery at the 122 loci
c  credible-set calls at PIP > 0.5 with benchmark PIP <= 0.1
d  s per ancestry over the 193 loci: median and interquartile range
Reads results/susiex_panels/summary.csv (analyses/score_susiex_panels.py) and the per-locus s tables. No refits.
  python3 plot_supp_ld_panels.py --out output/supp_ld_panels.png
"""
import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({"font.weight": "bold", "axes.labelweight": "bold", "axes.titleweight": "bold"})

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "analyses")]
from plot_cs_split import ARM_HUE  # noqa: E402
from plot_sensitivity_fdr import INK, INK_MUTED, GRID  # noqa: E402
from score_susiex_panels import benchmark, s_table  # noqa: E402

LABEL = {"gctb": "GCTB + All of Us\n(primary)", "euraou": "All of Us + All of Us", "gctb_panukb": "GCTB + Pan-UKB",
         "panukb_panukb": "Pan-UKB + Pan-UKB", "gctb_gnomad": "GCTB + gnomAD", "gnomad_gnomad": "gnomAD + gnomAD"}
HUE, GRAY = ARM_HUE["SuSiEx-ours"], "#555555"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    R = pd.read_csv(os.path.join(HERE, "..", "results", "susiex_panels", "summary.csv"))
    R = R[R.subset == "all"].set_index("pair").loc[list(LABEL)]
    S = s_table().reindex(sorted(benchmark()[1]))
    y = np.arange(len(R))
    fig, ax = plt.subplots(1, 4, figsize=(13.0, 4.0), dpi=300, sharey=True, gridspec_kw=dict(width_ratios=[1.35, 1, 0.85, 1.25]))
    fig.subplots_adjust(wspace=0.2)

    d = R.auprc_allpos - R.auprc_allpos["gctb"]
    ax[0].axvline(0, color=INK_MUTED, lw=1, ls=":")
    ax[0].hlines(y[1:], R.d_auprc_lo.iloc[1:], R.d_auprc_hi.iloc[1:], color=HUE, lw=2)
    ax[0].plot(d.iloc[1:], y[1:], "o", color=HUE, ms=7)
    ax[0].plot(0, 0, "D", color=HUE, ms=7)
    ax[0].set_xlim(-0.18, 0.2)
    ax[0].annotate("AUPRC", (0.99, -0.62), xycoords=("axes fraction", "data"), ha="right", va="center", fontsize=8.6, color=INK)
    for i, v in enumerate(R.auprc_allpos):
        ax[0].annotate(f"{v:.2f}", (0.99, i), xycoords=("axes fraction", "data"), ha="right", va="center", fontsize=9, color=INK)
    ax[0].set_title("Precision–recall concordance"); ax[0].set_xlabel("AUPRC difference from primary (95% CI)")

    pct = 100 * R.recovered / R.n_recovery
    ax[1].barh(y, pct, height=0.55, color=HUE)
    for i, (v, k) in enumerate(zip(pct, R.recovered)):
        ax[1].annotate(f"{v:.0f}% ({k})", (v - 2, i), ha="right", va="center", fontsize=9, color=INK)
    ax[1].set_xlim(0, 100); ax[1].set_title("Top-variant recovery"); ax[1].set_xlabel("Loci recovered, of 122 (%)")

    ax[2].barh(y, R.fp50, height=0.55, color=HUE)
    for i, k in enumerate(R.fp50):
        ax[2].annotate(f"{k}", (k + 0.2, i), ha="left", va="center", fontsize=9, color=INK)
    ax[2].set_xlim(0, 10); ax[2].set_xticks(range(0, 11, 2)); ax[2].set_title("Unsupported calls"); ax[2].set_xlabel("Variants with PIP > 0.5")

    for col, dy, c, mk, fc, lab in (("eur_ld", -0.14, HUE, "o", HUE, "European"), ("eas_ld", 0.14, GRAY, "s", "white", "East Asian")):
        q = np.array([S[p].quantile([0.25, 0.5, 0.75]) for p in R[col]])
        ax[3].hlines(y + dy, q[:, 0], q[:, 2], color=c, lw=2)
        ax[3].plot(q[:, 1], y + dy, mk, color=c, mfc=fc, ms=6.5, mew=1.5, label=lab)
    ax[3].set_xscale("log"); ax[3].set_title("LD inconsistency"); ax[3].set_xlabel("s, median and IQR across loci")
    ax[3].legend(frameon=False, fontsize=8.6, labelcolor=INK, loc="lower left", bbox_to_anchor=(-0.04, 0.975), ncol=2,
                 borderaxespad=0, handletextpad=0.2, columnspacing=1)

    ax[0].set_yticks(y); ax[0].set_yticklabels(LABEL.values(), fontsize=9.4, color=INK)
    ax[0].set_ylim(len(R) - 0.5, -0.85)
    for k, x in enumerate(ax):
        t = x.get_title()
        x.set_title("")
        x.set_title(t, fontsize=10.6, color=INK, loc="left", pad=20)
        x.xaxis.label.set(size=9.6, color=INK)
        for sp in ("top", "right"):
            x.spines[sp].set_visible(False)
        for sp in ("left", "bottom"):
            x.spines[sp].set_color(GRID)
        x.tick_params(axis="x", colors=INK_MUTED, labelsize=8.8)
        x.tick_params(axis="y", length=0)
        x.annotate("abcd"[k], (0, 1), xycoords="axes fraction", xytext=(-16, 20), textcoords="offset points", fontsize=15,
                   fontweight="bold", color=INK)
    ax[0].annotate("European + East Asian LD", (-0.04, 1.02), xycoords="axes fraction", ha="right", fontsize=9, color=INK_MUTED)
    fig.savefig(a.out, bbox_inches="tight", facecolor="white")
    print(f"[done] wrote {a.out}")


if __name__ == "__main__":
    main()
