#!/usr/bin/env python3
"""Combine pipeline/trait_loci.py's per-trait files: one table of EUR loci per Pan-UKB trait, and binary vs quantitative.

Locus width grows with association strength, so binary and quantitative loci are also compared at the same lead P value.
A trait contributes many loci, so width differences get a 95% CI from a bootstrap over traits.

Usage: python3 summarise_trait_loci.py TRAIT_LOCI_DIR TRAITS OUT.csv     (TRAIT_LOCI_DIR has counts/ and loci/)
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

d, traits, out = sys.argv[1:4]
t = pd.read_csv(traits, sep="\t")
c = pd.concat(pd.read_csv(f, sep="\t") for f in glob.glob(os.path.join(d, "counts", "*.tsv")))
m = t.merge(c.drop(columns=["n_cases", "n_controls"]), on="filename", how="left", validate="1:1")
print(f"{len(m)} traits, {int(m.loci.isna().sum())} without a result; rows per file: {m.rows.min():,.0f} to {m.rows.max():,.0f}")
m = m.sort_values("loci", ascending=False)
m.to_csv(out, index=False)

for name, g in list(m.groupby("kind")) + [("binary, >=5,000 cases", m[(m.kind == "binary") & (m.n_cases_EUR >= 5000)]),
                                          ("disease codes", m[m.trait_type.isin(["icd10", "phecode"])]),
                                          ("disease codes, >=5,000 cases", m[m.trait_type.isin(["icd10", "phecode"]) & (m.n_cases_EUR >= 5000)]),
                                          ("independent, quantitative", m[(m.in_max_independent_set == True) & (m.kind == "quantitative")]),  # noqa: E712
                                          ("independent, binary", m[(m.in_max_independent_set == True) & (m.kind == "binary")])]:  # noqa: E712
    n = g.loci.dropna()
    print(f"{name}: {len(n)} traits, {int(n.sum()):,} loci, median {n.median():.0f} (IQR {n.quantile(.25):.0f}-{n.quantile(.75):.0f}), "
          f"max {n.max():.0f}; none {(n == 0).sum()}; >=10: {(n >= 10).sum()}, >=50: {(n >= 50).sum()}, >=100: {(n >= 100).sum()}")

kind = m.set_index(m.filename.str.replace(".tsv.bgz", "", regex=False)).kind
L = pd.concat(pd.read_csv(f, sep="\t").assign(trait=os.path.basename(f)[:-4]) for f in glob.glob(os.path.join(d, "loci", "*.tsv")))
L["kind"] = L.trait.map(kind)
with np.errstate(divide="ignore"):
    L["nlp"] = -np.log10(L.P)                    # P below 1e-308 is read as 0: infinite, the top bin
print("\nlead -log10 P range:", L.nlp.min(), L.nlp.max())
L["bin"] = pd.cut(L.nlp, [7.3, 8, 10, 15, 30, np.inf], include_lowest=True)
rng = np.random.default_rng(1)


def boot(x, B=500):
    g = {k: [v.width_kb.to_numpy() for _, v in q.groupby("trait")] for k, q in x.groupby("kind")}
    s = [np.median(np.concatenate([g["binary"][i] for i in rng.integers(len(g["binary"]), size=len(g["binary"]))]))
         - np.median(np.concatenate([g["quantitative"][i] for i in rng.integers(len(g["quantitative"]), size=len(g["quantitative"]))]))
         for _ in range(B)]
    return np.percentile(s, [2.5, 97.5])


for b, x in [("all", L)] + list(L.groupby("bin", observed=True)):
    q = x.groupby("kind").width_kb
    lo, hi = boot(x)
    print(f"{b}: " + "; ".join(f"{k} n={len(v):,} median {v.median():.0f} kb, >1 Mb {100 * (v > 1000).mean():.1f}%" for k, v in q)
          + f"; binary - quantitative {q.median()['binary'] - q.median()['quantitative']:.0f} kb ({lo:.0f} to {hi:.0f})")
s = m[m.trait_type.isin(["icd10", "phecode"])].head(25)
print(s[["filename", "description", "n_cases_EUR", "loci", "width_median_kb"]].to_string(index=False))
