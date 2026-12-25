#!/usr/bin/env python3
"""Where UKB imputed and UKB WGS allele frequencies disagree, which one does an independent panel support?

Neither source is a gold standard. For variants with |MAF imputed - MAF WGS| > 0.1 (folded, so no allele orientation is
needed), counts how often the panel's MAF is closer to each. Panels sharing UKB's imputation (eur_gctb) are not
independent, and short-read panels can share artefacts with UKB WGS, above all at indels.
Prints aggregate counts only; counts of 1-19 are masked as "<20" (AoU's rule), as are percentages based on them.

Usage: python af_triangulation.py --source eur_aou --ld-root LD --flags qc_flags.tsv.gz --loci-file LOCI
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_locus_features import panel_maf  # noqa: E402

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--source", required=True)
ap.add_argument("--ld-root", required=True)
ap.add_argument("--flags", required=True)
ap.add_argument("--loci-file", required=True)
a = ap.parse_args()
f = pd.read_csv(a.flags, sep="\t", usecols=["vkey", "indel", "maf_gwas", "maf_wgs"]).set_index("vkey")
p = pd.concat([panel_maf(a.ld_root, a.source, L.strip()) for L in open(a.loci_file) if L.strip()])
f["panel"] = p[~p.index.duplicated()]
f = f.dropna()
print("source\ttype\tshared_variants\tdiscordant\tcloser_to_wgs\tcloser_to_imputed\twithin05_wgs\twithin05_imputed\tneither")


def show(n, total):
    """Mask n when it, or its complement (recoverable by subtraction), is 1-19."""
    return "<20" if 0 < n < 20 or 0 < total - n < 20 else f"{n} ({100 * n / max(total, 1):.1f}%)"


for ind, name in ((0, "SNP"), (1, "indel")):
    g = f[f.indel == ind]
    q = g[(g.maf_gwas - g.maf_wgs).abs() > 0.1]
    di, dw = (q.panel - q.maf_gwas).abs(), (q.panel - q.maf_wgs).abs()
    v = [(dw < di).sum(), (dw >= di).sum(), (dw <= 0.05).sum(), (di <= 0.05).sum(), ((dw > 0.05) & (di > 0.05)).sum()]
    print(a.source, name, len(g), "<20" if 0 < len(q) < 20 else len(q), *[show(int(x), len(q)) for x in v], sep="\t")
