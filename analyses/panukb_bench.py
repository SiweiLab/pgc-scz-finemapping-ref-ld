#!/usr/bin/env python3
"""Pan-UKB in-sample benchmark: turn the in-sample SuSiE fits (Pan-UKB EUR GWAS + Pan-UKB EUR LD, bbj_fit.py with
COHORT=PANUKB, source eur_panukb) into the benchmark tables score_bbj.py reads (--cohort PANUKB).

  PANUKB.{trait}.Kanai2021.SuSiE.tsv.gz    benchmark: in-sample fit, mode --bench-mode (default kanai, i.e. the
                                           residual variance estimated, the setting meant for in-sample LD)
  PANUKB.{trait}.Kanai2021.FINEMAP.tsv.gz  noise floor: the same in-sample fit in --floor-mode (default erv_false):
                                           same z and LD, only the residual-variance setting differs. score_bbj.py
                                           reports it as "finemap_insample".
Usage: python panukb_bench.py FIT_DIR OUT_DIR [--trait Plt]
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
    ap.add_argument("--bench-mode", default="kanai")
    ap.add_argument("--floor-mode", default="erv_false")
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    for mode, tag in ((a.bench_mode, "SuSiE"), (a.floor_mode, "FINEMAP")):
        t = table(a.fit_dir, mode, a.trait)
        t.to_csv(os.path.join(a.out_dir, f"PANUKB.{a.trait}.Kanai2021.{tag}.tsv.gz"), sep="\t", index=False)
        print(f"{tag} <- eur_panukb/{mode}: {t.region.nunique()} loci, {len(t):,} variants, "
              f"{int((t.cs_id != -1).groupby(t.region).any().sum())} loci with a CS")


if __name__ == "__main__":
    main()
