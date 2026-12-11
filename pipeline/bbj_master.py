#!/usr/bin/env python3
"""BBJ second example: turn Kanai et al. 2021 BBJ SuSiE tables into a master variant table for ld_io.

Input: the per-trait BBJ.{Trait}.Kanai2021.SuSiE.tsv.gz files from NBDC hum0197 (NHA000163), which hold every
variant in each fine-mapped 3 Mb region with the GWAS input (beta, se) and the in-sample SuSiE result.

Output (OUT_DIR):
  master_bbj.tsv.gz  one row per (locus, variant), columns ld_io.load_master expects. ref_a1 = allele2, BBJ's
                     effect allele, so LD built against it is signed like beta.
  loci_bbj.txt       locus names, one per line: chr{c}_{start}_{end}_{Trait}
  regions_bbj.tsv    locus, trait, region, n_variants, span_Mb

Usage: python bbj_master.py BBJ_DIR OUT_DIR [--traits Asthma,COPD,...] [--cohort BBJ|UKBB]
With --cohort UKBB it reads UKBB.{Trait}.Kanai2021.SuSiE.tsv.gz (ukbb_prepare.py) and writes *_ukbb.*.
"""
import argparse
import glob
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ld_io  # noqa: E402

PALIN = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("bbj_dir")
    ap.add_argument("out_dir")
    ap.add_argument("--traits", help="comma-separated trait names as in the file names (default: all found)")
    ap.add_argument("--cohort", default="BBJ", help="file prefix: BBJ or UKBB")
    a = ap.parse_args()
    files = sorted(glob.glob(os.path.join(a.bbj_dir, f"{a.cohort}.*.Kanai2021.SuSiE.tsv.gz")))
    want = set(a.traits.split(",")) if a.traits else None
    parts, regs = [], []
    for f in files:
        trait = os.path.basename(f).split(".")[1]
        if want and trait not in want:
            continue
        s = pd.read_csv(f, sep="\t", dtype={"chromosome": str},
                        usecols=["chromosome", "position", "allele1", "allele2", "rsid", "region"])
        chrom = s["region"].str.split(":").str[0]
        if (chrom != s["chromosome"].astype(str)).any():
            sys.exit(f"{trait}: chromosome column disagrees with region")
        se = s["region"].str.split(":").str[1].str.split("-")
        s["locus"] = "chr" + chrom + "_" + se.str[0] + "_" + se.str[1] + "_" + trait
        s["vkey"] = ld_io.make_vkey(chrom, s["position"], s["allele1"], s["allele2"])
        dup = s.duplicated(["locus", "vkey"], keep=False)
        if dup.any():
            print(f"{trait}: {int(dup.sum())} duplicated variant rows dropped", file=sys.stderr)
            s = s[~dup]
        m = pd.DataFrame({"locus": s["locus"], "vkey": s["vkey"], "chr": chrom[s.index], "bp": s["position"],
                          "rsid": s["rsid"], "ref_a1": s["allele2"].str.upper(), "ref_a2": s["allele1"].str.upper()})
        m["palindromic"] = [(x, y) in PALIN for x, y in zip(m["ref_a1"], m["ref_a2"])]
        m["in_eur_ss"] = a.cohort != "BBJ"
        m["in_eas_ss"] = a.cohort == "BBJ"
        m["in_core_ss"] = True
        m["trait"] = trait
        parts.append(m)
        g = s.groupby("locus")["position"]
        regs.append(pd.DataFrame({"locus": g.size().index, "trait": trait,
                                  "n_variants": g.size().to_numpy(),
                                  "span_Mb": ((g.max() - g.min()) / 1e6).round(3).to_numpy()}))
        print(f"{trait}: {s['locus'].nunique()} regions, {len(m)} variants", file=sys.stderr)
    if not parts:
        sys.exit("no SuSiE tables found")
    master = pd.concat(parts).sort_values(["locus", "bp", "vkey"])
    os.makedirs(a.out_dir, exist_ok=True)
    master.to_csv(os.path.join(a.out_dir, f"master_{a.cohort.lower()}.tsv.gz"), sep="\t", index=False)
    reg = pd.concat(regs).sort_values("locus")
    reg.to_csv(os.path.join(a.out_dir, f"regions_{a.cohort.lower()}.tsv"), sep="\t", index=False)
    with open(os.path.join(a.out_dir, f"loci_{a.cohort.lower()}.txt"), "w") as fh:
        fh.write("\n".join(reg["locus"]) + "\n")
    print(f"{len(reg)} loci, {len(master)} rows -> {a.out_dir}", file=sys.stderr)


if __name__ == "__main__":
    main()
