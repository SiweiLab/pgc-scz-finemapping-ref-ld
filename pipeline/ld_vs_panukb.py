#!/usr/bin/env python3
"""How close a UK Biobank panel's LD is to Pan-UKB's in-sample LD, per locus, on the variants both carry.

Per locus and panel: variants shared, correlation of r over all pairs, root mean square and largest |difference| in r, share
of pairs differing by more than 0.1, the same among pairs with |r| > 0.2 in Pan-UKB, and the sign agreement there.
Usage: python ld_vs_panukb.py --windows polyfun_windows_panukb.tsv --out DIR [--sources eur_polyfun,eur_gctb]
         [--only W,...] [--start 1 --step 1]      Environment: LD_ROOT, MASTER_TABLE. Writes DIR/{locus}.csv.
"""
import argparse
import os

import numpy as np
import pandas as pd

import ld_io

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--windows", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--sources", default="eur_polyfun,eur_gctb"); ap.add_argument("--only")
ap.add_argument("--start", type=int, default=1); ap.add_argument("--step", type=int, default=1)
a = ap.parse_args()
w = pd.read_csv(a.windows, sep="\t")
if a.only:
    w = w[w.window.isin(a.only.split(","))]
w = w[w.window.isin(sorted(w.window.unique())[a.start - 1::a.step])]
os.makedirs(a.out, exist_ok=True)
for L in w.locus:
    R0, s0 = ld_io.load_ld("eur_panukb", L)
    rows = []
    for src in a.sources.split(","):
        R1, s1 = ld_io.load_ld(src, L)
        v = s0.index.intersection(s1.index)
        i = np.triu_indices(len(v), 1)
        x, y = ld_io.subset(R0, s0, v)[0][i], ld_io.subset(R1, s1, v)[0][i]
        d, k = np.abs(x - y), np.abs(x) > 0.2
        rows.append(dict(locus=L, source=src, n_panukb=len(s0), n_shared=len(v), corr=np.corrcoef(x, y)[0, 1],
                         rms=float(np.sqrt(np.mean(d.astype(float) ** 2))), max_diff=float(d.max()), over_0_1=float((d > 0.1).mean()),
                         rms_ld=float(np.sqrt(np.mean(d[k].astype(float) ** 2))), over_0_1_ld=float((d[k] > 0.1).mean()),
                         same_sign_ld=float((np.sign(x[k]) == np.sign(y[k])).mean()), diag_min=float(np.diag(R1).min())))
    pd.DataFrame(rows).to_csv(os.path.join(a.out, L + ".csv"), index=False)
    print(pd.DataFrame(rows).round(4).to_string(index=False), flush=True)
