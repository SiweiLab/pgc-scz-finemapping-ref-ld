#!/usr/bin/env python3
"""Pan-UKB imputed platelet GWAS vs the UK Biobank WGS platelet GWAS, per variant, over the benchmark loci.

Both GWAS are UKB field 30080 in (largely) the same European-ancestry participants: Pan-UKB on imputation v3
(GRCh37, INFO > 0.8), the WGS consortium's REGENIE GWAS on sequenced genotypes (GCST90474501, NFE, GRCh38).
A large allele-frequency difference between them is an imputation or variant-representation error, not
population. Every frequency and z is expressed for the master's ref_a1 allele.

Joins: master vkey (GRCh37) -> GRCh38 target (build_hg38_targets.py: allele1/allele2 = ref_a1/ref_a2, complemented
where the segment is inverted) -> WGS row on (chromosome, position, unordered alleles). Pan-UKB summary statistics
and INFO (full_variant_qc_metrics) join on the GRCh37 vkey.

Usage:
  python panukb_wgs_compare.py --master M --targets all_targets.tsv --panukb-ss PANUKB.tsv.bgz \\
      --qc full_variant_qc_metrics.txt.bgz --wgs GCST90474501.tsv.gz --out OUT_DIR
Writes OUT_DIR/panukb_vs_wgs.tsv.gz (one row per master vkey) and OUT_DIR/summary.txt.
"""
import argparse
import os

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--master", required=True)
ap.add_argument("--targets", required=True)
ap.add_argument("--panukb-ss", required=True)
ap.add_argument("--qc", required=True)
ap.add_argument("--wgs", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--chunk", type=int, default=5_000_000)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
SUM = open(os.path.join(a.out, "summary.txt"), "w")


def say(*x):
    s = " ".join(str(v) for v in x)
    print(s, flush=True)
    SUM.write(s + "\n")
    SUM.flush()


def vkey37(c, p, x, y):
    return [f"{ci}:{pi}:{min(xi, yi)}:{max(xi, yi)}" for ci, pi, xi, yi in zip(c, p, x, y)]


# ---- master and GRCh38 targets ---------------------------------------------------------------
m = pd.read_csv(a.master, sep="\t", dtype=str, keep_default_na=False, usecols=["locus", "vkey", "chr", "bp", "ref_a1", "ref_a2"])
loci = m.groupby("vkey")["locus"].apply(lambda s: ",".join(sorted(set(s))))
m = m.drop_duplicates("vkey").set_index("vkey")
m["loci"] = loci
m["indel"] = (m.ref_a1.str.len() > 1) | (m.ref_a2.str.len() > 1)
t = pd.read_csv(a.targets, sep="\t", dtype=str).drop_duplicates("rsid").set_index("rsid")
m = m.join(t[["chromosome", "position", "allele1", "allele2"]].rename(
    columns={"chromosome": "chr38", "position": "pos38", "allele1": "a1_38", "allele2": "a2_38"}))
say(f"master {len(m):,} variants ({int(m.indel.sum()):,} indels); lifted to GRCh38: {int(m.pos38.notna().sum()):,}")

# ---- WGS GWAS: stream, keep rows at target positions, join on unordered alleles ---------------
lifted = m[m.pos38.notna()]
want = np.unique(lifted.chr38.astype(np.int64).to_numpy() * 1_000_000_000 + lifted.pos38.astype(np.int64).to_numpy())
key38 = {}
for v, c, p, x, y in zip(lifted.index, lifted.chr38, lifted.pos38, lifted.a1_38, lifted.a2_38):
    key38[(str(c), int(p), frozenset((x.upper(), y.upper())))] = v
cols = ["chromosome", "base_pair_location", "effect_allele", "other_allele", "beta", "standard_error",
        "effect_allele_frequency", "p_value", "INFO", "n"]
hits, n_rows = [], 0
for ch in pd.read_csv(a.wgs, sep="\t", usecols=cols, dtype={"chromosome": str, "effect_allele": str, "other_allele": str},
                      chunksize=a.chunk):
    n_rows += len(ch)
    cn = pd.to_numeric(ch.chromosome, errors="coerce")          # X, Y, MT -> NaN: not in the autosomal targets
    ch = ch[cn.notna().to_numpy() & np.isin(cn.fillna(0).astype(np.int64).to_numpy() * 1_000_000_000
                                            + ch.base_pair_location.astype(np.int64).to_numpy(), want)]
    if len(ch):
        ch = ch.assign(vkey=[key38.get((str(c), int(p), frozenset((x.upper(), y.upper()))))
                             for c, p, x, y in zip(ch.chromosome, ch.base_pair_location, ch.effect_allele, ch.other_allele)])
        hits.append(ch[ch.vkey.notna()])
w = pd.concat(hits) if hits else pd.DataFrame(columns=cols + ["vkey"])
dup = w.vkey.duplicated(keep=False)
say(f"WGS rows read {n_rows:,}; matched {w.vkey.nunique():,} master variants; {int(dup.sum())} rows with a duplicated key dropped")
w = w[~dup].set_index("vkey")
# orient to ref_a1 (GRCh38 allele1 is ref_a1, complemented if inverted)
same = w.effect_allele.str.upper().to_numpy() == m.loc[w.index, "a1_38"].str.upper().to_numpy()
sgn = np.where(same, 1.0, -1.0)
m.loc[w.index, "af_wgs"] = np.where(same, w.effect_allele_frequency, 1 - w.effect_allele_frequency)
m.loc[w.index, "z_wgs"] = sgn * w.beta / w.standard_error
m.loc[w.index, "n_wgs"] = w.n
m.loc[w.index, "info_wgs"] = w.INFO

# ---- Pan-UKB summary statistics (GRCh37) -------------------------------------------------------
keys = set(m.index)
parts = []
for ch in pd.read_csv(a.panukb_ss, sep="\t", usecols=["chr", "pos", "ref", "alt", "af_EUR", "beta_EUR", "se_EUR"],
                      dtype={"chr": str, "ref": str, "alt": str}, chunksize=a.chunk, compression="gzip"):
    ch = ch.assign(vkey=vkey37(ch.chr, ch.pos, ch.ref, ch.alt))
    parts.append(ch[ch.vkey.isin(keys)])
p = pd.concat(parts).drop_duplicates("vkey", keep=False).set_index("vkey")
alt_is_a1 = p.alt.to_numpy() == m.loc[p.index, "ref_a1"].to_numpy()
m.loc[p.index, "af_panukb"] = np.where(alt_is_a1, p.af_EUR, 1 - p.af_EUR)
m.loc[p.index, "z_panukb"] = np.where(alt_is_a1, 1.0, -1.0) * p.beta_EUR / p.se_EUR
say(f"Pan-UKB summary statistics matched {len(p):,}")

# ---- Pan-UKB INFO ------------------------------------------------------------------------------
parts = []
for ch in pd.read_csv(a.qc, sep="\t", usecols=["chrom", "pos", "ref", "alt", "info"], dtype={"chrom": str, "ref": str, "alt": str}, compression="gzip",
                      chunksize=a.chunk):
    ch = ch.assign(vkey=vkey37(ch.chrom, ch.pos, ch.ref, ch.alt))
    parts.append(ch[ch.vkey.isin(keys)])
q = pd.concat(parts).drop_duplicates("vkey", keep=False).set_index("vkey")
m.loc[q.index, "info_panukb"] = q["info"]
say(f"Pan-UKB INFO matched {len(q):,}")

# ---- outputs -------------------------------------------------------------------------------------
m["daf"] = (m.af_panukb - m.af_wgs).abs()
out = m.reset_index()[["vkey", "loci", "chr", "bp", "ref_a1", "ref_a2", "indel", "chr38", "pos38", "info_panukb",
                       "af_panukb", "af_wgs", "daf", "z_panukb", "z_wgs", "n_wgs", "info_wgs"]]
out.to_csv(os.path.join(a.out, "panukb_vs_wgs.tsv.gz"), sep="\t", index=False)
both = m[m.af_panukb.notna() & m.af_wgs.notna()]
for name, g in [("all", both), ("SNPs", both[~both.indel]), ("indels", both[both.indel])]:
    say(f"{name}: {len(g):,} in both; |dAF| > 0.05 {int((g.daf > 0.05).sum()):,}, > 0.1 {int((g.daf > 0.1).sum()):,}, "
        f"> 0.2 {int((g.daf > 0.2).sum()):,}; median |dAF| {g.daf.median():.4f}; "
        f"r(z_panukb, z_wgs) {np.corrcoef(g.z_panukb, g.z_wgs)[0, 1]:.3f}")
miss = m[m.af_panukb.notna() & m.af_wgs.isna()]
say(f"in Pan-UKB but not matched in WGS: {len(miss):,} ({int(miss.indel.sum()):,} indels)")
