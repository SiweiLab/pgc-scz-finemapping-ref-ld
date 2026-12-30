#!/usr/bin/env python3
"""Does the genotype source matter? The same LD panels scored with imputed and with WGS platelet z (QC v1 on all sides).

Each z has its own reference: that z with Pan-UKB in-sample LD (imputed z: fit_qc; WGS z: fit_qc_wgsz). Within a z only
the LD changes. If matching genotype sources helped, the WGS panel (gnomAD) would lose less, relative to the imputed
panels (GCTB, PolyFun), with WGS z than with imputed z: `interaction` = (gnomAD - other) with WGS z minus the same with
imputed z. The WGS-z reference is itself WGS z with imputed LD, which favours the imputed panels, so a zero or negative
interaction is not proof that the source doesn't matter. s (estimate_s_rss) and convergence need no reference.

Loci: a reference CS with both z, and every panel fitted with both z. Definitions: score_qc_ablation.py. Paired
bootstrap over loci (the same resampled loci for every number).

FIT holds packed tables (qc_ablation_pack.py): FIT/impz/{source}.tsv.gz and FIT/wgsz/{source}.tsv.gz.
Usage: python3 score_wgsz.py FIT OUT.csv [--panels eur_polyfun,eur_gctb,eur_gnomad] [--boot 2000]
"""
import argparse
import sys

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("fit")
ap.add_argument("out")
ap.add_argument("--panels", default="eur_polyfun,eur_gctb,eur_gnomad")
ap.add_argument("--boot", type=int, default=2000)
a = ap.parse_args()
sys.argv = ["score_qc_ablation.py", "--fit", a.fit, "--out", "."]   # it parses its arguments on import
import score_qc_ablation as q  # noqa: E402


def main():
    panels = a.panels.split(",")
    res = {}
    for z in ("impz", "wgsz"):
        b = q.bench(z)
        for p in panels:
            res[z, p] = q.score_one("matched", b, q.load(z, p))
    loci = sorted(set.intersection(*(set(v["loci"]) for v in res.values())))
    W = np.vstack([np.ones(len(loci)), np.random.default_rng(1).multinomial(len(loci), np.ones(len(loci)) / len(loci), size=a.boot)]).astype(np.float32)
    ci = lambda x: (x[0], np.nanpercentile(x[1:], 2.5), np.nanpercentile(x[1:], 97.5))  # noqa: E731
    A, rows = {}, []
    for (z, p), v in res.items():
        ix = pd.Index(v["loci"]).get_indexer(loci)
        A[z, p] = q.fast_auprc(W @ v["tp"][ix], W @ v["n"][ix], W @ v["bpos"][ix])
        d = v["d"].loc[loci]
        m, lo, hi = ci(A[z, p])
        rows.append(dict(what="auprc", z=z, panel=p, value=m, lo=lo, hi=hi, loci=len(loci), recovered=int(d.rec.sum()),
                         confident=int(d.conf.sum()), unsupported=int(d.fp.sum()), unconverged=int((~d.conv.astype(bool)).sum())))
    for p in panels:
        if p != "eur_gnomad":
            for z in ("impz", "wgsz"):
                m, lo, hi = ci(A[z, "eur_gnomad"] - A[z, p])
                rows.append(dict(what="gnomad_minus_panel", z=z, panel=p, value=m, lo=lo, hi=hi, loci=len(loci)))
            m, lo, hi = ci((A["wgsz", "eur_gnomad"] - A["wgsz", p]) - (A["impz", "eur_gnomad"] - A["impz", p]))
            rows.append(dict(what="interaction", z="wgsz-impz", panel=p, value=m, lo=lo, hi=hi, loci=len(loci)))
    t = pd.DataFrame(rows).round(4)
    t.to_csv(a.out, index=False)
    print(t.to_string(index=False))


if __name__ == "__main__":
    main()
