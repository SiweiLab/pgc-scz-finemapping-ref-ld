#!/usr/bin/env python3
"""BBJ second example, quick look: AoU EAS-LD SuSiE fits against BBJ's published in-sample SuSiE (Kanai et al. 2021).

Not the scoring of score_bbj.py: no AUPRC, no noise floor. Per region, over the variants both carry (matched on
chr:pos and the unordered allele pair): PIP Pearson r, whether the max-PIP variant is the same, the number of 95% CSs
in each, how many published CSs share a variant with an AoU CS, PIP > 0.9 counts; joined to the bbj_checks.py
summary (s, kriging and SLALOM outlier counts). Writes one row per region, statistics only.

  python bbj_aou_vs_published.py [--fit ~/work/bbj/fit/eas_aou] [--bbj ~/work/bbj/finemap] [--mode erv_false] --out OUT.csv
"""
import argparse
import glob
import os

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--fit", default="~/work/bbj/fit/eas_aou")
ap.add_argument("--bbj", default="~/work/bbj/finemap")
ap.add_argument("--mode", default="erv_false")
ap.add_argument("--out", required=True)
a = ap.parse_args()
fit, bbj = os.path.expanduser(a.fit), os.path.expanduser(a.bbj)


def key(c, p, x, y):
    return f"{c}:{p}:{min(x, y)}:{max(x, y)}"


def cs_sets(df, col, idx):
    x = df.loc[idx]
    return [set(g.index) for _, g in x[x[col] > 0].groupby(col)]


pub = {os.path.basename(f).split(".")[1]: pd.read_csv(
    f, sep="\t", usecols=["chromosome", "position", "allele1", "allele2", "region", "pip", "cs_id"], dtype={"chromosome": str})
    for f in glob.glob(f"{bbj}/BBJ.*.Kanai2021.SuSiE.tsv.gz")}
rows = []
for f in sorted(glob.glob(f"{fit}/{a.mode}/*.tsv.gz")):
    L = os.path.basename(f)[:-7]
    c, s, e, t = L.split("_")
    P = pub[t]
    P = P[P.region == f"{c[3:]}:{s}-{e}"]
    P = P.assign(k=[key(*x) for x in zip(P.chromosome, P.position, P.allele1, P.allele2)]).drop_duplicates("k").set_index("k")
    d = pd.read_csv(f, sep="\t", dtype={"vkey": str})
    q = d.vkey.str.split(":", expand=True)
    d["k"] = [key(*x) for x in zip(q[0], q[1], q[2], q[3])]
    d = d.drop_duplicates("k").set_index("k")
    sh = d.index.intersection(P.index)
    x, y = d.loc[sh, "pip"].to_numpy(), P.loc[sh, "pip"].to_numpy()
    SA, SB = cs_sets(d, "cs", sh), cs_sets(P, "cs_id", sh)
    rows.append(dict(
        locus=L, trait=t, n_published=len(P), n_aou=len(d), n_shared=len(sh),
        pip_r=np.corrcoef(x, y)[0, 1] if x.std() > 0 and y.std() > 0 else np.nan,
        lead_same=bool(sh[x.argmax()] == sh[y.argmax()]), max_pip_aou=x.max(), max_pip_published=y.max(),
        n_cs_aou=len(SA), n_cs_published=len(SB), published_cs_matched=sum(any(u & v for v in SA) for u in SB),
        pip90_aou=int((x > 0.9).sum()), pip90_published=int((y > 0.9).sum()), pip90_both=int(((x > 0.9) & (y > 0.9)).sum())))
D = pd.DataFrame(rows).set_index("locus")
ck = pd.concat([pd.read_csv(g, sep="\t") for g in glob.glob(f"{fit}/checks/*.summary.tsv")]).set_index("locus")
D = D.join(ck[["s", "kriging_outliers", "slalom_outliers", "max_abs_z_std_diff"]])
D.round(6).to_csv(a.out)
print(f"{len(D)} regions -> {a.out}")
