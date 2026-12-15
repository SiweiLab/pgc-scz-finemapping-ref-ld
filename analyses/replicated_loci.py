#!/usr/bin/env python3
"""Pan-UKB platelet loci also genome-wide significant in the UK Biobank WGS GWAS (GCST90474501), for the
sensitivity analysis score_bbj.py --loci-subset.

A locus is kept if its largest |z| over variants present in both GWAS exceeds the genome-wide threshold in both
(|z| > 5.45, p < 5e-8). Loci significant only in the imputed Pan-UKB GWAS are marginal (top |z| <= 8) and their leads
are more often poorly imputed or rare, so they may partly reflect imputation error.

  python replicated_loci.py MASTER COMPARE OUT_TXT
MASTER: master_panukb.tsv.gz (locus, vkey); COMPARE: panukb_vs_wgs.tsv.gz (panukb_wgs_compare.py: vkey, z_panukb, z_wgs).
"""
import sys

import pandas as pd

Z_GWS = 5.45


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    m = pd.read_csv(sys.argv[1], sep="\t", usecols=["locus", "vkey"])
    c = pd.read_csv(sys.argv[2], sep="\t", usecols=["vkey", "z_panukb", "z_wgs"]).drop_duplicates("vkey")
    d = m.merge(c, on="vkey")
    g = d.groupby("locus")[["z_panukb", "z_wgs"]].agg(lambda x: x.abs().max())
    keep = g[(g.z_panukb > Z_GWS) & (g.z_wgs > Z_GWS)].index
    pd.Series(sorted(keep)).to_csv(sys.argv[3], index=False, header=False)
    print(f"{m.locus.nunique()} loci; {len(g)} with shared variants; {int((g.z_panukb > Z_GWS).sum())} significant in "
          f"Pan-UKB; {len(keep)} in both -> {sys.argv[3]}", file=sys.stderr)


if __name__ == "__main__":
    main()
