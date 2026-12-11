#!/usr/bin/env python3
"""Miami plot: Pan-UKB EUR GWAS (top) against Kanai's UKBB white-British GWAS (bottom, only the variants his
release keeps: in a 95% CS or PIP > 0.001), for one trait. Also a per-region table of the lead -log10 p in each.

  python miami_panukb_kanai.py PANUKB_TSV_BGZ RELEASE_BED_GZ REGIONS_TSV OUT_PREFIX [--trait Plt] [--n 407992]
"""
import argparse
import subprocess
from io import StringIO

import matplotlib
import numpy as np
import pandas as pd
from scipy.stats import norm

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

VCOLS = ("chromosome start end variant rsid allele1 allele2 minorallele cohort model_marginal method trait region "
         "maf beta_marginal se_marginal chisq_marginal pip cs_id beta_posterior sd_posterior LD_HWE LD_SV").split()
CAP = 300


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("panukb")
    ap.add_argument("release")
    ap.add_argument("regions")
    ap.add_argument("out")
    ap.add_argument("--trait", default="Plt")
    ap.add_argument("--n", type=int, default=407992)
    a = ap.parse_args()
    d = pd.read_csv(a.panukb, sep="\t", compression="gzip", dtype={"chr": str}, na_values=["NA"],
                    usecols=["chr", "pos", "neglog10_pval_EUR", "low_confidence_EUR"])
    d = d[d.chr.isin([str(i) for i in range(1, 23)]) & d.neglog10_pval_EUR.notna() & (d.low_confidence_EUR == False)]  # noqa: E712
    d = d.assign(c=d.chr.astype(int), y=d.neglog10_pval_EUR)[["c", "pos", "y"]]
    txt = subprocess.run(f"gzip -cd '{a.release}' | awk -F'\\t' '$12==\"{a.trait}\" && $11==\"SUSIE\"'", shell=True,
                         capture_output=True, text=True, check=True).stdout
    k = pd.read_csv(StringIO(txt), sep="\t", header=None, names=VCOLS)
    k = k.drop_duplicates("variant")
    z = (k.beta_marginal / k.se_marginal).abs()
    k = pd.DataFrame({"c": k.chromosome.str.replace("chr", "", regex=False).astype(int), "pos": k.end,
                      "y": -(norm.logsf(z) + np.log(2)) / np.log(10)})
    print(f"Pan-UKB EUR: {len(d):,} variants, {int((d.y > 7.3).sum()):,} at p<5e-8, max {d.y.max():.0f}; "
          f"Kanai released: {len(k):,} variants, max {k.y.max():.0f}")

    # per Kanai region: lead -log10 p in each GWAS
    r = pd.read_csv(a.regions, sep="\t")
    p = r.locus.str.split("_", expand=True)
    r = r.assign(c=p[0].str.replace("chr", "").astype(int), s=p[1].astype(int), e=p[2].astype(int))
    def lead(t, c, s, e):
        x = t[(t.c == c) & (t.pos >= s) & (t.pos <= e)]
        return (x.y.max(), int(x.pos[x.y.idxmax()])) if len(x) else (np.nan, -1)
    rows = []
    for L, c, s, e in zip(r.locus, r.c, r.s, r.e):
        yp, pp = lead(d, c, s, e)
        yk, pk = lead(k, c, s, e)
        rows.append(dict(locus=L, lead_panukb=yp, lead_pos_panukb=pp, lead_kanai=yk, lead_pos_kanai=pk))
    t = pd.DataFrame(rows)
    t["same_lead"] = t.lead_pos_panukb == t.lead_pos_kanai
    t.to_csv(a.out + "_leads.csv", index=False)
    print(f"regions {len(t)}: same lead position {int(t.same_lead.sum())}; Spearman of lead -log10 p "
          f"{t.lead_panukb.corr(t.lead_kanai, method='spearman'):.3f}; Pan-UKB lead weaker than 5e-8 in "
          f"{int((t.lead_panukb < 7.3).sum())}")

    # thin the non-significant Pan-UKB points
    d = d[(d.y > 2) | (np.random.default_rng(1).random(len(d)) < 0.02)]
    size = pd.concat([d, k]).groupby("c").pos.max()
    off = size.cumsum().shift(fill_value=0)
    fig, ax = plt.subplots(figsize=(13, 6), dpi=150)
    for t_, sgn in ((d, 1), (k, -1)):
        x = t_.pos + t_.c.map(off)
        y = sgn * t_.y.clip(upper=CAP)
        for par, col in ((0, "#257de0"), (1, "#9cc3f0")):
            m = (t_.c % 2 == par).to_numpy()
            ax.scatter(x[m], y[m], s=2, c=col, linewidths=0, rasterized=True)
    for sgn in (1, -1):
        ax.axhline(sgn * -np.log10(5e-8), color="#666666", lw=0.8, ls="--")
    ax.axhline(0, color="#999999", lw=0.8)
    mid = off + size / 2
    ax.set_xticks(mid.values)
    ax.set_xticklabels(mid.index, fontsize=8, color="#666666")
    ax.set_xlim(0, (off + size).max())
    yt = np.arange(-CAP, CAP + 1, 100)
    ax.set_yticks(yt)
    ax.set_yticklabels([str(abs(v)) for v in yt], color="#666666")
    ax.set_ylabel("−log10 p", color="#191919")
    ax.set_xlabel("Chromosome", color="#191919")
    ax.text(0.005, 0.98, f"Pan-UKB EUR (SAIGE, n = {a.n:,}), all variants", transform=ax.transAxes, va="top",
            fontsize=9, color="#191919")
    ax.text(0.005, 0.02, "Kanai UKBB white British (BOLT-LMM, n ≈ 351,000), released variants only "
            "(in a 95% CS or PIP > 0.001)", transform=ax.transAxes, va="bottom", fontsize=9, color="#191919")
    ax.set_title(f"Platelet count: Miami plot; y capped at {CAP}; dashed lines p = 5×10⁻⁸", fontsize=10,
                 color="#191919", loc="left")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#999999")
    ax.tick_params(colors="#666666")
    fig.tight_layout()
    fig.savefig(a.out + ".png")


if __name__ == "__main__":
    main()
