#!/usr/bin/env python3
"""Pan-UKB platelet example: write the in-sample fit (eur_panukb = Pan-UKB EUR z + Pan-UKB EUR LD) as the benchmark
tables score_bbj.py reads (--cohort PANUKB).

Output (OUT_DIR):
  PANUKB.{trait}.Kanai2021.SuSiE.tsv.gz    benchmark: in-sample fit, mode --bench-mode (default manuscript, the
                                           manuscript's SuSiE-RSS settings)
  PANUKB.{trait}.Kanai2021.FINEMAP.tsv.gz  the score_bbj.py "noise floor" slot: the same in-sample fit in --floor-mode
                                           (default manuscript, so identical to the benchmark)
Columns as the scorer expects: chromosome, position, allele1, allele2, region, pip, cs_id (-1 outside a 95% CS).

Usage: python panukb_bench.py FIT_DIR OUT_DIR [--trait Plt] [--bench-mode manuscript] [--floor-mode manuscript]
"""
import argparse
import glob
import os

import pandas as pd


def table(fit_dir, mode, trait):
    out = []
    for f in sorted(glob.glob(os.path.join(fit_dir, "eur_panukb", mode, f"*_{trait}.tsv.gz"))):
        L = os.path.basename(f)[:-len(".tsv.gz")]
        c, s, e = L.split("_")[:3]
        d = pd.read_csv(f, sep="\t", usecols=["vkey", "pip", "cs"])
        k = d.vkey.str.split(":", expand=True)
        out.append(pd.DataFrame({"chromosome": k[0], "position": k[1].astype(int), "allele1": k[2], "allele2": k[3],
                                 "region": f"{c.replace('chr', '')}:{s}-{e}", "pip": d.pip, "cs_id": d.cs}))
    return pd.concat(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("fit_dir")
    ap.add_argument("out_dir")
    ap.add_argument("--trait", default="Plt")
    ap.add_argument("--bench-mode", default="manuscript")
    ap.add_argument("--floor-mode", default="manuscript")
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    for mode, tag in ((a.bench_mode, "SuSiE"), (a.floor_mode, "FINEMAP")):
        t = table(a.fit_dir, mode, a.trait)
        t.to_csv(os.path.join(a.out_dir, f"PANUKB.{a.trait}.Kanai2021.{tag}.tsv.gz"), sep="\t", index=False)
        print(f"{tag} <- eur_panukb/{mode}: {t.region.nunique()} loci, {len(t):,} variants, "
              f"{int((t.cs_id != -1).groupby(t.region).any().sum())} loci with a CS")


if __name__ == "__main__":
    main()
