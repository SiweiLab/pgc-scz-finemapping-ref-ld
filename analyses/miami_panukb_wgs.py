#!/usr/bin/env python3
"""Miami plot: Pan-UKB EUR platelet GWAS on imputed genotypes (top, GRCh37) against the UK Biobank WGS platelet
GWAS in non-Finnish Europeans (bottom, GCST90474501, GRCh38). Each GWAS is drawn on its own build: positions
shift by well under a megabase between builds, which is invisible at genome scale.

Variants that panukb_wgs_compare.py flags (|allele frequency difference| > --daf between the two GWAS) are drawn
on both halves in a contrasting colour, at their position in that half's build.

  python miami_panukb_wgs.py PANUKB_TSV_BGZ WGS_TSV_GZ COMPARE_TSV_GZ OUT_PREFIX [--daf 0.1]
Writes OUT_PREFIX.png.
"""
import argparse

import matplotlib
import numpy as np
import pandas as pd
from scipy.stats import chi2

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

CAP = 300
N_PANUKB, N_WGS = 407_992, 442_098


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("panukb")
    ap.add_argument("wgs")
    ap.add_argument("compare")
    ap.add_argument("out")
    ap.add_argument("--daf", type=float, default=0.1)
    ap.add_argument("--min-mac", type=float, default=20)
    a = ap.parse_args()
    auto = [str(i) for i in range(1, 23)]

    d = pd.read_csv(a.panukb, sep="\t", compression="gzip", dtype={"chr": str}, na_values=["NA"],
                    usecols=["chr", "pos", "neglog10_pval_EUR", "low_confidence_EUR"])
    d = d[d.chr.isin(auto) & d.neglog10_pval_EUR.notna() & (d.low_confidence_EUR == False)]  # noqa: E712
    d = pd.DataFrame({"c": d.chr.astype(int).to_numpy(), "pos": d.pos.to_numpy(), "y": d.neglog10_pval_EUR.to_numpy()})

    parts = []
    for ch in pd.read_csv(a.wgs, sep="\t", dtype={"chromosome": str}, chunksize=5_000_000,
                          usecols=["chromosome", "base_pair_location", "effect_allele_frequency", "CHISQ", "n"]):
        ch = ch[ch.chromosome.isin(auto) & ch.CHISQ.notna()]
        maf = np.minimum(ch.effect_allele_frequency, 1 - ch.effect_allele_frequency)
        ch = ch[2 * maf * ch.n >= a.min_mac]                       # Pan-UKB's own floor: minor allele count >= 20
        y = -chi2.logsf(ch.CHISQ.to_numpy(), 1) / np.log(10)        # from chi-square: no underflow at tiny p
        keep = (y > 2) | (np.random.default_rng(len(parts)).random(len(ch)) < 0.02)
        parts.append(pd.DataFrame({"c": ch.chromosome.astype(int).to_numpy()[keep],
                                   "pos": ch.base_pair_location.to_numpy()[keep], "y": y[keep]}))
    w = pd.concat(parts)
    d = d[(d.y > 2) | (np.random.default_rng(1).random(len(d)) < 0.02)]

    cmp_ = pd.read_csv(a.compare, sep="\t", dtype={"chr": str, "chr38": str})
    flag = cmp_[cmp_.daf > a.daf]
    fp = flag.assign(c=flag.chr.astype(int), pos=flag.bp)[["c", "pos"]].merge(
        pd.read_csv(a.panukb, sep="\t", compression="gzip", dtype={"chr": str}, na_values=["NA"],
                    usecols=["chr", "pos", "neglog10_pval_EUR"]).assign(c=lambda x: pd.to_numeric(x.chr, errors="coerce"))
        .dropna(subset=["c"]).astype({"c": int}).rename(columns={"neglog10_pval_EUR": "y"})[["c", "pos", "y"]],
        on=["c", "pos"]).drop_duplicates(["c", "pos"])
    fw = flag.dropna(subset=["z_wgs"]).assign(c=lambda x: x.chr38.astype(int), pos=lambda x: x.pos38.astype(int),
                                               y=lambda x: -chi2.logsf(x.z_wgs ** 2, 1) / np.log(10))[["c", "pos", "y"]]
    print(f"Pan-UKB points {len(d):,}; WGS points {len(w):,}; flagged |dAF| > {a.daf}: {len(flag):,} "
          f"(Pan-UKB p<5e-8: {int((fp.y > 7.3).sum())}, WGS p<5e-8: {int((fw.y > 7.3).sum())})")
    gws = -np.log10(5e-8)
    fp, fw = fp[fp.y > gws], fw[fw.y > gws]      # highlight only flagged variants that are significant in that GWAS

    size = pd.concat([d, w]).groupby("c").pos.max()
    off = size.cumsum().shift(fill_value=0)
    fig, ax = plt.subplots(figsize=(13, 6.5), dpi=150)
    for t_, sgn in ((d, 1), (w, -1)):
        x = t_.pos + t_.c.map(off)
        y = sgn * t_.y.clip(upper=CAP)
        for par, col in ((0, "#257de0"), (1, "#9cc3f0")):
            m = (t_.c % 2 == par).to_numpy()
            ax.scatter(x[m], y[m], s=2, c=col, linewidths=0, rasterized=True)
    for t_, sgn in ((fp, 1), (fw, -1)):
        ax.scatter(t_.pos + t_.c.map(off), sgn * t_.y.clip(upper=CAP), s=9, c="#e8710a", linewidths=0,
                   label=f"|AF difference| > {a.daf} between the GWAS" if sgn == 1 else None, zorder=3)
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
    ax.text(0.005, 0.98, f"Pan-UKB EUR, imputed genotypes (SAIGE, n = {N_PANUKB:,}; GRCh37)", transform=ax.transAxes,
            va="top", fontsize=9, color="#191919")
    ax.text(0.005, 0.02, f"UK Biobank WGS, non-Finnish European (REGENIE, n = {N_WGS:,}; GRCh38; GCST90474501)",
            transform=ax.transAxes, va="bottom", fontsize=9, color="#191919")
    ax.set_title(f"Platelet count; y capped at {CAP}; dashed lines p = 5×10⁻⁸; orange: flagged variants at p < 5×10⁻⁸ in "
                 "that GWAS (843 benchmark loci)", fontsize=10, color="#191919", loc="left")
    ax.legend(loc="upper right", frameon=False, fontsize=8)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#999999")
    ax.tick_params(colors="#666666")
    fig.tight_layout()
    fig.savefig(a.out + ".png")


if __name__ == "__main__":
    main()
