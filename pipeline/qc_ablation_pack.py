#!/usr/bin/env python3
"""Pack the per-locus fits of qc_ablation_fit.py into one table per (config, source): OUT/{config}/{source}.tsv.gz with
locus, vkey, pip, cs, converged (summary statistics only: no LD, no genotypes). Read by analyses/score_qc_ablation.py.
Lists configurations with missing loci and exits 1 if there are any.

Usage: python qc_ablation_pack.py FIT_ABL OUT --sources eur_aou --loci-file loci_panukb.txt [--jobs 8]
"""
import argparse
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import pandas as pd

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("fit"); ap.add_argument("out")
ap.add_argument("--sources", required=True)
ap.add_argument("--loci-file", required=True)
ap.add_argument("--jobs", type=int, default=8)
a = ap.parse_args()
LOCI = [x.strip() for x in open(a.loci_file) if x.strip()]


def pack(job):
    cfg, src = job
    d = os.path.join(a.fit, cfg, src, "manuscript")
    out, failed, missing = [], [], []
    for L in LOCI:
        t = os.path.join(d, L + ".tsv.gz")
        if not os.path.exists(t):
            (failed if os.path.exists(os.path.join(d, L + ".failed.txt")) else missing).append(L)
            continue
        head = open(os.path.join(d, L + ".fit.txt")).read()
        out.append(pd.read_csv(t, sep="\t", usecols=["vkey", "pip", "cs"]).assign(
            locus=L, converged="converged=FALSE" not in head))
    if out:
        os.makedirs(os.path.join(a.out, cfg), exist_ok=True)
        f = os.path.join(a.out, cfg, src + ".tsv.gz")
        pd.concat(out)[["locus", "vkey", "pip", "cs", "converged"]].to_csv(f + ".part", sep="\t", index=False,
                                                                       compression="gzip")
        os.replace(f + ".part", f)
    return cfg, src, len(out), failed, missing


def main():
    jobs = [(c, s) for c in sorted(os.listdir(a.fit)) for s in a.sources.split(",")
            if os.path.isdir(os.path.join(a.fit, c, s))]
    bad = 0
    with ProcessPoolExecutor(a.jobs) as ex:
        for c, s, n, failed, missing in ex.map(pack, jobs):
            bad += len(missing)
            print(f"{c} {s}: {n} fitted, {len(failed)} failed, {len(missing)} missing", *failed[:5], *missing[:5], flush=True)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
