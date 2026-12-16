#!/usr/bin/env python3
"""Pan-UKB platelet example, in the layout of Fig. 1b-c: reference LD panels against the in-sample benchmark.

  left   precision-recall over PIP thresholds 0.99..0.01 (drawn from the highest threshold with a call): a call is a member of one of the run's 95% CSs above the
         threshold; recall over EVERY benchmark positive (variants a panel lacks count as missed); AUPRC in the legend; legend and bars sorted by AUPRC
  right  exact recovery: single-credible-set benchmark loci where the run has exactly one CS whose top variant is the
         benchmark's top variant
The legend shows converged loci per panel when the summary has them (score_bbj.py; with --drop-unconverged the
unconverged loci make no calls). Reads RES/pr_curve_{mode}.csv and RES/summary_{mode}.csv (analyses/score_bbj.py). Renders in seconds.
  python3 plot_panukb_pr_recovery.py --res ../results/panukb_plt/manuscript/bench_ms_incs --out output/panukb_unqc_pr.png
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({"font.weight": "bold", "axes.labelweight": "bold", "axes.titleweight": "bold"})
INK, MUTED, GRID = "#222222", "#6b6b6b", "#e6e6e6"
# Okabe-Ito (colour-blind safe), fixed per panel so a panel keeps its colour across figures
PANELS = {"eur_aou": ("All of Us EUR (WGS)", "#0072B2"), "eur_gnomad": ("gnomAD NFE (WGS)", "#E69F00"),
          "eur_gctb": ("GCTB-10k (UKB imputed)", "#009E73"), "eur_wgsz": ("UKB WGS z + Pan-UKB LD", "#CC79A7"),
          "eur_aou_pc": ("All of Us EUR, PC-adjusted", "#56B4E9")}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--res", required=True)
    ap.add_argument("--mode", default="manuscript")
    ap.add_argument("--panels", default="eur_aou,eur_gnomad,eur_gctb,eur_wgsz")   # those in the summary are drawn
    ap.add_argument("--title", default="")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    panels = [p for p in a.panels.split(",")]
    C = pd.read_csv(os.path.join(a.res, f"pr_curve_{a.mode}.csv"))
    S = pd.read_csv(os.path.join(a.res, f"summary_{a.mode}.csv")).set_index("run")
    panels = [p for p in panels if p in S.index]
    panels = sorted(panels, key=lambda p: -S.auprc_allpos[p])      # legend and bars by AUPRC, highest first

    fig, (L, R) = plt.subplots(1, 2, figsize=(10.5, 4.2), dpi=300, gridspec_kw=dict(width_ratios=[1.15, 1]))
    fig.subplots_adjust(wspace=0.18)
    for p in panels:
        name, col = PANELS.get(p, (p, MUTED))
        c = C[(C.run == p) & C.precision.notna()].sort_values("threshold", ascending=False)
        conv = f"  ({int(S.converged[p])}/{int(S.regions[p])} conv.)" if "converged" in S else ""
        L.plot(c.recall, c.precision, color=col, lw=2, label=f"{name}  {S.auprc_allpos[p]:.2f}{conv}")
    L.set_xlim(0, 1); L.set_ylim(0, 1.02)
    L.set_xlabel("Recall (all benchmark positives)", color=INK); L.set_ylabel("Precision", color=INK)
    L.set_title("Precision–recall vs in-sample benchmark", color=INK, fontsize=11)
    L.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), frameon=False, fontsize=8.5, ncol=1,
             title="Reference LD  AUPRC", title_fontproperties={"weight": "bold", "size": 9})

    y = np.arange(len(panels))[::-1]
    n = int(S.n_confident[panels[0]])
    pct = [100 * S.recovered[p] / n for p in panels]
    R.barh(y, pct, height=0.45, color=[PANELS.get(p, (p, MUTED))[1] for p in panels])
    for yi, v, p in zip(y, pct, panels):    # panel name above its bar (keeps the y axis out of the left panel)
        R.annotate(PANELS.get(p, (p, MUTED))[0], (1.0, yi + 0.26), ha="left", va="bottom", fontsize=8.5, color=INK)
        R.annotate(f"{v:.0f}% ({int(S.recovered[p])})", (v + 1.5, yi), ha="left", va="center", fontsize=9, color=INK)
    R.set_yticks([]); R.set_ylim(-0.5, len(panels) - 0.25)
    R.set_xlim(0, 115); R.set_xticks([0, 20, 40, 60, 80, 100])
    R.set_xlabel(f"Recovered, of {n} single-CS loci (%)", color=INK)
    R.set_title("Exact recovery", color=INK, fontsize=11)
    for k in (L, R):
        k.grid(color=GRID, lw=0.6); k.set_axisbelow(True)
        for sp in ("top", "right"):
            k.spines[sp].set_visible(False)
        k.tick_params(colors=MUTED)
    R.grid(axis="y", visible=False)
    if a.title:
        fig.suptitle(a.title, fontsize=11.5, color=INK, y=1.02)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    fig.savefig(a.out, bbox_inches="tight")
    print("wrote", a.out)


if __name__ == "__main__":
    main()
