#!/usr/bin/env python3
"""Per-variant QC flags for the one-filter-at-a-time analysis (qc_ablation_fit.py), Pan-UKB platelet loci.

One row per master vkey: maf_gwas and maf_wgs (Pan-UKB imputed and UKB WGS, folded) and one 0/1 column per filter, 1 = the filter drops the variant.
  indel    an allele longer than one base
  ambig    A/T or C/G SNP
  ambig40  A/T or C/G SNP with MAF >= 0.4 (QC v2's milder rule)
  nowgs    not in the UKB WGS platelet GWAS (GCST90474501)
  daf10    |AF imputed - AF WGS| > 0.1 (0 when not in WGS: nothing to compare)
  multi    another master variant at the same position
  info95, info99   Pan-UKB imputation INFO < 0.95, < 0.99 (missing INFO counts as failing)
  maf01    Pan-UKB MAF < 0.01
indel | ambig | nowgs | daf10 is QC v1; --check verifies that against its keep list;
--check-v2 does the same for QC v2 (ambig40 in place of ambig).

Usage: python3 qc_flags.py panukb_vs_wgs.tsv.gz OUT.tsv.gz [--check qc_keep_vkeys.txt] [--check-v2 qc_keep_v2_vkeys.txt]
"""
import argparse
import sys

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("compare"); ap.add_argument("out"); ap.add_argument("--check"); ap.add_argument("--check-v2")
a = ap.parse_args()
c = pd.read_csv(a.compare, sep="\t", dtype={"chr": str},
                usecols=["vkey", "chr", "bp", "ref_a1", "ref_a2", "indel", "info_panukb", "af_panukb", "af_wgs"])
if c.vkey.duplicated().any():
    sys.exit("duplicate vkeys")
f = pd.DataFrame({
    "vkey": c.vkey, "maf_gwas": np.minimum(c.af_panukb, 1 - c.af_panukb).round(6),
    "maf_wgs": np.minimum(c.af_wgs, 1 - c.af_wgs).round(6),
    "indel": c.indel.astype(bool), "ambig": (c.ref_a1 + c.ref_a2).isin(["AT", "TA", "CG", "GC"]),
    "nowgs": c.af_wgs.isna(), "daf10": (c.af_panukb - c.af_wgs).abs() > 0.1,
    "multi": c.duplicated(["chr", "bp"], keep=False),
    "info95": ~(c.info_panukb >= 0.95), "info99": ~(c.info_panukb >= 0.99)})
f["maf01"] = f.maf_gwas < 0.01
f["ambig40"] = f.ambig & ~(np.minimum(c.af_panukb, 1 - c.af_panukb) < 0.4)
flags = [x for x in f if x not in ("vkey", "maf_gwas", "maf_wgs")]
f[flags] = f[flags].astype(int)
for name, path, amb in (("QC v1", a.check, "ambig"), ("QC v2", a.check_v2, "ambig40")):
    if path:
        keep = set(pd.read_csv(path, header=None)[0])
        got = set(f.vkey[f[["indel", amb, "nowgs", "daf10"]].sum(axis=1).eq(0)])
        if got != keep:
            sys.exit(f"{name} is not reproduced from the flags: {len(got - keep)} extra, {len(keep - got)} missing")
        print(f"{name} reproduced: {len(keep):,} variants")
f.to_csv(a.out, sep="\t", index=False)
print(f"{len(f):,} variants; dropped by each filter:\n{f[flags].sum().to_string()}")
