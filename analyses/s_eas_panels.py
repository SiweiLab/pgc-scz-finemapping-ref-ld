#!/usr/bin/env python3
"""s (susieR estimate_s_rss, n = median per-variant GWAS N) for the EAS sumstats against three EAS LD panels.

Panels: eas_aou (AoU, ~12.4k), eas_panukb (Pan-UKB in-sample, ~2.7k), eas_gnomad (gnomAD v2.1.1, ~0.78k).
Same recipe as s_per_ancestry.py (its s_susier_n column): non-palindromic master variants with finite EAS z and the
panel's LD; n_gwas = median sumstats N over the variants in the set. Read-only; no fits.

Two versions, flagged by the column common_set:
  False  each panel on its own variant set (as the primary analysis does)
  True   all three panels on the variants present in all three (and in the sumstats)

Writes OUT/s_eas_panels.csv: locus, panel, n_variants, n_gwas, s, common_set. Does not touch s_susier_per_ancestry.csv.
  LD_ROOT=... SS_ROOT=... python s_eas_panels.py --loci-file ../inputs/loci_250.txt --out ../results/s_statistic --jobs 8
"""
import argparse
import os
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "pipeline"))
import ld_io  # noqa: E402
from susier_s import estimate_s_rss  # noqa: E402

PANELS = ("eas_aou", "eas_panukb", "eas_gnomad")


def s_for(ss, R, snps, vset, order):
    common = [v for v in order if v in vset]
    if len(common) < 2:
        return len(common), np.nan, np.nan
    Rc = ld_io.subset(R, snps, common)[0].astype(np.float64)
    z = ss.loc[common, "z"].to_numpy(float)
    n_gwas = float(np.nanmedian(ss.loc[common, "n"])) if "n" in ss.columns else np.nan
    s = estimate_s_rss(z, Rc, n_gwas) if np.isfinite(n_gwas) else np.nan
    return len(common), n_gwas, s


def one_locus(L):
    m = ld_io.load_master(L)
    keep = set(m.index[~m["palindromic"]])
    ss = ld_io.load_ss("eas", L)
    ok = {v for v in ss.index if v in keep and np.isfinite(ss.at[v, "z"])}
    ld = {p: ld_io.load_ld(p, L) for p in PANELS}
    sets = {p: ok & set(ld[p][1].index) for p in PANELS}
    allc = sets[PANELS[0]] & sets[PANELS[1]] & sets[PANELS[2]]
    rows = []
    for common_flag, get in ((False, lambda p: sets[p]), (True, lambda p: allc)):
        for p in PANELS:
            n, ng, s = s_for(ss, *ld[p], get(p), list(m.index))
            rows.append(dict(locus=L, panel=p, n_variants=n, n_gwas=ng, s=s, common_set=common_flag))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--loci-file", default=os.path.join(HERE, "..", "inputs", "loci_250.txt"))
    ap.add_argument("--out", default=os.path.join(HERE, "..", "results", "s_statistic"))
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    loci = [l.strip() for l in open(a.loci_file) if l.strip()]
    with Pool(a.jobs) as pool:
        rows = [r for rs in pool.imap(one_locus, loci) for r in rs]
    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(a.out, "s_eas_panels.csv"), index=False)
    print(t.groupby(["common_set", "panel"])["s"].describe().to_string())


if __name__ == "__main__":
    main()
