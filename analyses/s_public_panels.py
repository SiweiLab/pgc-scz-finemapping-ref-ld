#!/usr/bin/env python3
"""s (susieR estimate_s_rss, n = median GWAS N) for the EUR sumstats against four EUR LD panels.

The EUR counterpart of s_eas_panels.py, and the same recipe (its s_for): non-palindromic master variants with a finite
EUR z and the panel's LD. common_set False = each panel's own variants; True = variants in all four panels.
eur_polyfun is left out: it lacks one locus, and no SuSiEx run uses it. Read-only; no fits.

  LD_ROOT=... SS_ROOT=... python s_public_panels.py --out ../results/susiex_panels --jobs 8
Writes OUT/s_eur_panels.csv: locus, panel, n_variants, n_gwas, s, common_set (the columns of s_eas_panels.csv).
"""
import argparse
import os
from multiprocessing import Pool

import numpy as np
import pandas as pd

from s_eas_panels import HERE, ld_io, s_for

PANELS = ("eur_gctb", "eur_aou", "eur_panukb", "eur_gnomad")


def one_locus(L):
    m = ld_io.load_master(L)
    ss = ld_io.load_ss("eur", L)
    ok = {v for v in m.index[~m["palindromic"]] if v in ss.index and np.isfinite(ss.at[v, "z"])}
    ld = {p: ld_io.load_ld(p, L) for p in PANELS}
    sets = {p: ok & set(ld[p][1].index) for p in PANELS}
    shared = set.intersection(*sets.values())
    rows = []
    for common in (False, True):
        for p in PANELS:
            n, ng, s = s_for(ss, *ld[p], shared if common else sets[p], list(m.index))
            rows.append(dict(locus=L, panel=p, n_variants=n, n_gwas=ng, s=s, common_set=common))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--loci-file", default=os.path.join(HERE, "..", "inputs", "loci_250.txt"))
    ap.add_argument("--out", default=os.path.join(HERE, "..", "results", "susiex_panels"))
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    loci = [x.strip() for x in open(a.loci_file) if x.strip()]
    with Pool(a.jobs) as pool:
        t = pd.DataFrame([r for rs in pool.imap(one_locus, loci) for r in rs])
    t.to_csv(os.path.join(a.out, "s_eur_panels.csv"), index=False)
    print(t.groupby(["common_set", "panel"])["s"].describe().to_string())


if __name__ == "__main__":
    main()
