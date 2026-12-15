#!/usr/bin/env python3
"""Pan-UKB platelet example, before variant QC: SuSiE on three reference LD panels against the in-sample benchmark.

Benchmark: SuSiE (manuscript settings) on Pan-UKB EUR platelet z + Pan-UKB EUR LD, 843 PGC3-rule loci (836 with a
benchmark credible set). Positives: variants in a benchmark 95% credible set (analyses/score_bbj.py, bench_ms_incs).
  a  AUPRC over every positive (variants a panel lacks count as missed), locus-bootstrap 95% CI
  b  confident benchmark signals recovered (single-CS loci; exactly one CS with the benchmark's top variant)
  c  unsupported calls: in-CS PIP > 0.5 where the benchmark PIP <= 0.1
  d  loci where SuSiE did not converge, and the share of unsupported calls they hold
  e  s per locus (estimate_s_rss): median and interquartile range; AUROC of s for a discordant locus
  f  unsupported calls at variants the later QC removes (indels, unconfirmable A/T or C/G SNPs, absent from UK
     Biobank WGS, or allele frequency off by > 0.1), against the share of such variants among all analysed variants
Inputs: results/panukb_plt/manuscript/bench_ms_incs/*.csv; fits under --fit (for convergence and variant lists);
--keep (qc_keep_v2_vkeys.txt). No refits.
  python3 plot_panukb_unqc.py --fit ~/work/panukb_plt/fit --keep ~/work/panukb_plt/wgs/qc_keep_v2_vkeys.txt \
      --out output/panukb_unqc.png
"""
import argparse
import glob
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({"font.weight": "bold", "axes.labelweight": "bold", "axes.titleweight": "bold"})

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE]
from plot_cs_split import ARM_HUE  # noqa: E402
from plot_sensitivity_fdr import INK, INK_MUTED, GRID  # noqa: E402

RES = os.path.join(HERE, "..", "results", "panukb_plt", "manuscript", "bench_ms_incs")
PANELS = {"eur_gnomad": "gnomAD NFE\n(WGS, ~7.7k)", "eur_aou": "All of Us EUR\n(WGS, 267k)",
          "eur_gctb": "GCTB-10k\n(UKB imputed)"}
HUE, LIGHT = ARM_HUE["SuSiEx-ours"], "#c9c9c9"


def fit_info(fit, panel):
    conv, vk = {}, set()
    for f in glob.glob(os.path.join(fit, panel, "manuscript", "*.fit.txt")):
        conv[os.path.basename(f)[:-8]] = "converged=FALSE" not in open(f).readline()
    return pd.Series(conv)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fit", required=True)
    ap.add_argument("--keep", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    S = pd.read_csv(os.path.join(RES, "summary_manuscript.csv")).set_index("run").loc[list(PANELS)]
    U = pd.read_csv(os.path.join(RES, "unsupported_manuscript.csv"))
    U = U[U.run.isin(PANELS)]
    Sa = pd.read_csv(os.path.join(RES, "s_manuscript.csv")).set_index("panel").loc[list(PANELS)]
    keep = set(pd.read_csv(a.keep, header=None, dtype=str)[0])
    regions = set(pd.read_csv(os.path.join(RES, "s_regions_eur_aou_manuscript.csv"), index_col=0).index)

    cache = os.path.splitext(a.out)[0] + "_counts.csv"   # the variant counts read every fit table: slow
    rows = {}
    for p in (PANELS if not os.path.exists(cache) else []):
        conv = fit_info(a.fit, p).reindex(sorted(regions))
        u = U[U.run == p]
        bad = ~conv.reindex(u.locus).fillna(True).to_numpy()
        # analysed variants: every variant in the panel's fit tables over the scored loci
        n_all = n_flag = 0
        for L in regions:
            f = os.path.join(a.fit, p, "manuscript", f"{L}.tsv.gz")
            if os.path.exists(f):
                v = pd.read_csv(f, sep="\t", usecols=["vkey"]).vkey
                n_all += len(v)
                n_flag += int((~v.isin(keep)).sum())
        s = pd.read_csv(os.path.join(RES, f"s_regions_{p}_manuscript.csv"), index_col=0).s
        rows[p] = dict(unconv=int((~conv.fillna(True)).sum()), unsup_in_unconv=bad.mean() if len(u) else np.nan,
                       flag_unsup=(~u.vkey.isin(keep)).mean() if len(u) else np.nan, flag_bg=n_flag / max(n_all, 1),
                       s_med=s.median(), s_lo=s.quantile(0.25), s_hi=s.quantile(0.75))
    if os.path.exists(cache):
        D = pd.read_csv(cache, index_col=0).loc[list(PANELS)]
    else:
        D = pd.DataFrame(rows).T
        D.to_csv(cache)
    print(pd.concat([S[["auprc_allpos", "recovered", "n_confident", "fp50", "fp50_regions", "variant_coverage"]], D,
                     Sa[["auroc_s"]]], axis=1).round(3).to_string())

    y = np.arange(len(PANELS))[::-1]
    fig, ax = plt.subplots(2, 3, figsize=(13.5, 7.2), dpi=300, sharey=True)
    fig.subplots_adjust(wspace=0.12, hspace=0.5)
    ax = ax.ravel()
    lab = list(PANELS.values())

    A = ax[0]
    A.hlines(y, S.auprc_lo, S.auprc_hi, color=HUE, lw=2)
    A.plot(S.auprc_allpos, y, "o", color=HUE, ms=7)
    for yi, v, c in zip(y, S.auprc_allpos, S.variant_coverage):
        A.annotate(f"{v:.2f}  ({100 * c:.0f}% of variants)", (v + 0.04, yi), ha="left", va="center", fontsize=9, color=INK)
    A.set_xlim(0, 1); A.set_title("a  Precision–recall concordance"); A.set_xlabel("AUPRC vs benchmark (95% CI)")

    B = ax[1]
    pct = 100 * S.recovered / S.n_confident
    B.barh(y, pct, height=0.55, color=HUE)
    for yi, v, k in zip(y, pct, S.recovered):
        B.annotate(f"{v:.0f}% ({k})", (v - 2, yi), ha="right", va="center", fontsize=9, color="white")
    B.set_xlim(0, 100); B.set_title("b  Confident signals recovered")
    B.set_xlabel(f"Of {int(S.n_confident.iloc[0])} single-signal loci (%)")

    C = ax[2]
    C.barh(y, S.fp50, height=0.55, color=HUE)
    for yi, v, k in zip(y, S.fp50, S.fp50_regions):
        C.annotate(f"{v:,} in {k} loci", (v + 30, yi), ha="left", va="center", fontsize=9, color=INK)
    C.set_xlim(0, S.fp50.max() * 1.6); C.set_title("c  Unsupported calls"); C.set_xlabel("Calls at PIP > 0.5, benchmark PIP ≤ 0.1")

    E = ax[3]
    E.barh(y, D.unconv.astype(float), height=0.55, color=HUE)
    for yi, v, f in zip(y, D.unconv, D.unsup_in_unconv):
        E.annotate(f"{int(v)} loci; {100 * f:.0f}% of unsupported calls" if v else "0 loci", (v + 4, yi), ha="left",
                   va="center", fontsize=9, color=INK)
    E.set_xlim(0, max(D.unconv.max(), 1) * 3.4); E.set_title("d  SuSiE did not converge")
    E.set_xlabel(f"Loci, of {len(regions)}")

    F = ax[4]
    F.hlines(y, D.s_lo, D.s_hi, color=HUE, lw=2)
    F.plot(D.s_med, y, "o", color=HUE, ms=7)
    for yi, m, au in zip(y, D.s_hi, Sa.auroc_s):
        F.annotate(f"AUROC {au:.2f}", (m * 1.15, yi), ha="left", va="center", fontsize=9, color=INK)
    F.set_xscale("log"); F.set_xlim(5e-4, 0.3); F.set_title("e  LD mismatch estimate s")
    F.set_xlabel("s per locus: median and IQR (log)")

    G = ax[5]
    G.barh(y + 0.15, 100 * D.flag_unsup.astype(float), height=0.3, color=HUE, label="unsupported calls")
    G.barh(y - 0.15, 100 * D.flag_bg.astype(float), height=0.3, color=LIGHT, label="all analysed variants")
    for yi, v, b in zip(y, D.flag_unsup, D.flag_bg):
        G.annotate(f"{100 * v:.0f}%", (100 * v + 1, yi + 0.15), ha="left", va="center", fontsize=9, color=INK)
        G.annotate(f"{100 * b:.0f}%", (100 * b + 1, yi - 0.15), ha="left", va="center", fontsize=9, color=INK_MUTED)
    G.set_xlim(0, 100); G.set_title("f  At variants QC later removes"); G.set_xlabel("Share (%)")
    G.legend(loc="lower right", frameon=False, fontsize=8.5)

    for k in ax:
        k.set_yticks(y); k.set_yticklabels(lab, fontsize=9.5, color=INK)
        k.grid(axis="x", color=GRID, lw=0.6); k.set_axisbelow(True)
        for sp in ("top", "right"):
            k.spines[sp].set_visible(False)
        k.tick_params(colors=INK_MUTED)
    fig.suptitle("Pan-UKB platelet count, 843 loci, before variant QC: reference LD vs in-sample benchmark",
                 fontsize=12, color=INK, y=0.995)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    fig.savefig(a.out, bbox_inches="tight")
    print("wrote", a.out)


if __name__ == "__main__":
    main()
