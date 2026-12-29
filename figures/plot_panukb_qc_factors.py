#!/usr/bin/env python3
"""Pan-UKB platelets: which QC filters help, and why panels fall short of in-sample LD. Two figures.

  qc_filters     a  change in AUPRC from no QC for each filter alone, by panel (95% CI), and the in-sample signals it removes
                 b  AUPRC as filters are added in order
  panel_factors  a  each panel's AUPRC after QC and its loss, split into missing variants and different LD
                 b  in-sample LD cut as gnomAD (1 Mb) or GCTB (blocks) store it, at the loci the cut changes
qc_filters is drawn twice: _825loci scores the main filters on the loci they share and sets INFO and MAF apart, scored on
the 769 loci shared by all filters; _769loci scores every filter on those 769.
Reads RES/qc_ablation.csv (score_qc_ablation.py, matched benchmark), RES/qc_ablation_825loci.csv (the same with
--exclude only_info95,only_info99,only_maf01) and RES/panel_factors{,_gen_wgs}.csv (score_panel_factors.py):
panel_factors is drawn with all filters (gen_wgs, the last step of qc_filters b) and with QC v1 (no GWAS vs panel frequency).
  python3 plot_panukb_qc_factors.py --res ../results/panukb_plt/qc_ablation --out output
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 9,
                     "axes.labelweight": "bold", "axes.titleweight": "bold", "pdf.fonttype": 42})
INK, MUTED, GRID = "#222222", "#6b6b6b", "#e6e6e6"
# the panels' colours in every Pan-UKB figure
PANELS = {"eur_aou": ("All of Us EUR", "#0072B2"), "eur_gnomad": ("gnomAD NFE", "#E69F00"), "eur_gctb": ("GCTB-10k", "#009E73")}
FILTERS = [("only_paf10", "GWAS vs panel frequency"), ("only_indel", "Drop indels"), ("only_ambig", "Drop A/T, C/G"),
           ("only_maf01", "MAF \u2265 1%"), ("only_info95", "INFO \u2265 0.95"), ("only_info99", "INFO \u2265 0.99"),
           ("only_daf10", "Imputed vs WGS frequency*"), ("only_nowgs", "Present in UKB WGS*")]
STEPS = [("none", "No QC"), ("only_paf10", "+ GWAS vs\npanel freq."), ("gen_loo_ambig", "+ drop\nindels"),
         ("gen", "+ drop\nA/T, C/G"), ("gen_wgs", "+ UKB WGS\nchecks*")]


def clean(ax, grid="x"):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#9a9a9a")
    ax.tick_params(colors=INK, length=3, color="#9a9a9a")
    ax.grid(axis=grid, color=GRID, lw=0.8)
    ax.set_axisbelow(True)


def tag(ax, s, x):
    ax.text(x, 1.04, s, transform=ax.transAxes, fontsize=13, fontweight="bold", va="bottom", ha="left", color=INK)


def save(fig, out, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(out, f"{name}.{ext}"), dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


STRICT = ["only_maf01", "only_info95", "only_info99"]              # leave many loci without an in-sample credible set


def filters(t, out, name, strict=None):
    """strict: scores to take the INFO and MAF rows from, drawn as their own group (default: from t, with the others)."""
    pick = lambda x: x[(x.benchmark == "matched") & (x.half == "all")].set_index(["panel", "config"])
    t = pick(t)
    n = int(t.loc[("eur_aou", "none"), "loci"])
    FILTERS = globals()["FILTERS"]
    if strict is not None:
        s = pick(strict)
        ns = int(s.loc[("eur_aou", "none"), "loci"])
        t = pd.concat([t, s[s.index.get_level_values("config").isin(STRICT)]])
        FILTERS = [f for f in FILTERS if f[0] not in STRICT] + [(c, l + "\u2021") for c, l in FILTERS if c in STRICT]
    fig = plt.figure(figsize=(12.6, 4.6))
    g = fig.add_gridspec(1, 3, width_ratios=[1.45, 0.62, 1.35], wspace=0.09)
    A, B = fig.add_subplot(g[0]), fig.add_subplot(g[1])
    C = fig.add_subplot(g[2]); p0 = C.get_position(); C.set_position([p0.x0 + 0.07, p0.y0, p0.width - 0.07, p0.height])
    y = np.arange(len(FILTERS))[::-1].astype(float)
    if strict is None:
        y[-2:] -= 0.35                                           # the UK Biobank-only filters, set apart
    else:
        y[-5:] -= 0.35; y[-3:] -= 0.35                           # and the INFO and MAF filters
    for k, (p, (label, col)) in enumerate(PANELS.items()):
        d = t.loc[p].loc[[c for c, _ in FILTERS]]
        yy = y + (1 - k) * 0.23
        A.hlines(yy, d.d_auprc_vs_none_lo, d.d_auprc_vs_none_hi, color=col, lw=1.8)
        A.plot(d.d_auprc_vs_none, yy, "o", ms=6.5, color=col, mec="white", mew=0.8, label=label)
    A.axvline(0, color=MUTED, lw=1)
    A.set_yticks(y, [n for _, n in FILTERS]); A.set_xlabel("Change in AUPRC from no QC (95% CI)")
    A.legend(frameon=False, loc="lower right", bbox_to_anchor=(1.02, 0.0 if strict is None else 0.42), handletextpad=0.2, labelcolor=INK)
    A.set_title("Each filter alone", loc="left", fontsize=10.5); clean(A)
    # removed share: identical across panels except for the panel frequency check, where the largest is drawn
    r = np.array([100 * max(t.loc[(p, c), "signals_removed"] for p in PANELS) for c, _ in FILTERS])
    B.barh(y, r, height=0.5, color="#9a9a9a", label="Same for all\npanels\u2020")
    for yi, v, (c, _) in zip(y, r, FILTERS):
        B.text(v + 1.2, yi, "<1%" if v < 1 else f"{v:.0f}%", va="center", fontsize=8.5, color=INK)
    B.set_yticks([]); B.set_xlim(0, 62); B.set_xlabel("% of in-sample signals")
    B.legend(frameon=False, loc="lower right", bbox_to_anchor=(1.06, 0.0 if strict is None else 0.42), fontsize=8.5, handlelength=1, handletextpad=0.5, labelcolor=INK)
    B.set_title("Signals removed", loc="left", fontsize=10.5); clean(B); B.set_ylim(A.get_ylim())
    x = np.arange(len(STEPS))
    end = {p: t.loc[(p, STEPS[-1][0]), "auprc"] for p in PANELS}
    for p, (label, col) in PANELS.items():
        d = t.loc[p].loc[[c for c, _ in STEPS]]
        C.fill_between(x, d.auprc_lo, d.auprc_hi, color=col, alpha=0.13, lw=0)
        C.plot(x, d.auprc, "-o", color=col, lw=2, ms=6.5, mec="white", mew=0.8)
        dy = 0.0 if p == "eur_gnomad" else (0.022 if end[p] == max(end.values()) else -0.022)
        C.text(x[-1] + 0.13, end[p] + dy, f"{label}  {end[p]:.2f}", va="center", fontsize=9, color=INK)
        C.text(-0.13, d.auprc.iloc[0], f"{d.auprc.iloc[0]:.2f}", ha="right", va="center", fontsize=8.5, color=INK)
    C.set_xticks(x, [n for _, n in STEPS], fontsize=8.5); C.set_xlim(-0.55, len(STEPS) - 1 + 0.05); C.set_ylim(0, 1)
    C.set_ylabel("AUPRC against in-sample LD\n(same filters on both sides)"); C.set_title("Filters added in order", loc="left", fontsize=10.5); clean(C, "y")
    tag(A, "a", -0.52); tag(C, "b", -0.2)
    fig.text(0.125, -0.085, f"{n} platelet loci. The in-sample benchmark is refitted with the same filters as the panel. *Needs WGS of the GWAS "
             "cohort.\nSignals: variants with PIP > 0.1 in a 95% credible set of the in-sample fit without QC. \u2020Except GWAS vs panel "
             "frequency, where the largest of the three is shown."
             + ("" if strict is None else f"\n\u2021Scored on the {ns} loci that keep an in-sample credible set under these filters too."), fontsize=8, color=MUTED, va="center", linespacing=1.4)
    save(fig, out, name)


def factors(t, out, name, qc):
    v = t.set_index(["subset", "measure"])
    fig, (A, B) = plt.subplots(1, 2, figsize=(11.6, 3.5), gridspec_kw=dict(width_ratios=[1.2, 1], wspace=0.62))
    order = ["eur_gctb", "eur_aou", "eur_gnomad"]
    MISS, LD = "#8c8c8c", "#cfcfcf"
    for i, p in enumerate(order):
        y, left = len(order) - 1 - i, 0
        for m, col, ink in ((f"auprc:{p}", PANELS[p][1], None), (f"missing_variants:{p}", MISS, INK), (f"different_ld:{p}", LD, INK)):
            w = v.loc[("all", m), "value"]
            A.barh(y, w, left=left, height=0.55, color=col, edgecolor="white", lw=1.5)
            dark = m.startswith("auprc") and p == "eur_aou"
            A.text(left + w / 2, y, f"{w:.2f}", ha="center", va="center", fontsize=8.5 if w > 0.08 else 7.5, color="white" if dark else INK)
            left += w
    A.set_yticks(range(len(order)), [PANELS[p][0] for p in order[::-1]]); A.set_xlim(0, 1); clean(A)
    A.set_xlabel("AUPRC (in-sample LD = 1)")
    h = [plt.Rectangle((0, 0), 1, 1, color=c) for c in (MISS, LD)]
    A.legend(h, ["Lost to missing variants", "Lost to different LD"], frameon=False, ncol=2, loc="lower left",
             bbox_to_anchor=(-0.02, 0.985), fontsize=8.5, labelcolor=INK, handlelength=1, columnspacing=1.2, borderaxespad=0.2)
    A.set_title("AUPRC reached (panel colour) and what is lost", loc="left", fontsize=10.5, pad=22)
    pos, lab = 0, []
    for f, p, title in (("gctb_blocks", "eur_gctb", "GCTB blocks"), ("win1mb", "eur_gnomad", "1 Mb window")):
        s = f"changed_by_{f}"; n = int(v.loc[(s, f"auprc:{f}"), "loci"])
        for m, label, filled in ((f"auprc:{f}", "in-sample LD, cut", False), (f"auprc:cov_{p}", f"in-sample LD, {PANELS[p][0].split()[0]} variants", False),
                                (f"auprc:{p}", PANELS[p][0], True)):
            r = v.loc[(s, m)]
            B.hlines(-pos, r.lo, r.hi, color=PANELS[p][1], lw=1.8)
            B.plot(r.value, -pos, "o", ms=7.5, color=PANELS[p][1] if filled else "white", mec=PANELS[p][1], mew=1.6)
            B.text(r.hi + 0.02, -pos, f"{r.value:.2f}", va="center", fontsize=8.5, color=INK)
            lab.append((-pos, label)); pos += 1
        B.text(0.0, -pos + 3.55, f"{title} ({n} loci)", fontsize=9, fontweight="bold", color=INK, va="center")
        pos += 0.9
    B.set_yticks([y for y, _ in lab], [n for _, n in lab]); B.set_xlim(0, 1.05); B.set_ylim(-pos + 0.4, 0.95); clean(B)
    B.set_xlabel("AUPRC at the loci the cut changes (95% CI)")
    B.set_title("Cutting off long-range LD", loc="left", fontsize=10.5, pad=22)
    for ax, s, x in ((A, "a", -0.2), (B, "b", -0.72)):
        ax.text(x, 1.12, s, transform=ax.transAxes, fontsize=13, fontweight="bold", color=INK)
    n = int(v.loc[("all", "auprc:eur_aou"), "loci"])
    fig.text(0.06, -0.09, f"{qc} on the panel and the benchmark; {n} platelet loci in a. Missing variants are counted first:\nin-sample LD "
             "limited to the variants the panel carries.", fontsize=8, color=MUTED)
    save(fig, out, name)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--res", required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    every, main = (pd.read_csv(os.path.join(a.res, f)) for f in ("qc_ablation.csv", "qc_ablation_825loci.csv"))
    filters(every, a.out, "panukb_qc_filters_769loci")
    filters(main, a.out, "panukb_qc_filters_825loci", strict=every)
    factors(pd.read_csv(os.path.join(a.res, "panel_factors_gen_wgs.csv")), a.out, "panukb_panel_factors_allfilters", "All filters of the last step of Fig. 1b")
    factors(pd.read_csv(os.path.join(a.res, "panel_factors.csv")), a.out, "panukb_panel_factors_qcv1", "QC v1")
