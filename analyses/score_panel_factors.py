#!/usr/bin/env python3
"""Why panels fall short of in-sample LD: scores for pipeline/panel_factor_fit.py, same QC on both sides.

A panel's loss (1 - AUPRC) is split in two, in this order: missing variants = 1 - AUPRC of the in-sample LD limited to the
panel's variants; different LD = the rest. Panels are also scored within three groups of loci: within one GCTB block and
1 Mb (uncut), crossing blocks but within 1 Mb (crosses_blocks), longer than 1 Mb (over_1mb). The LD cuts (win1mb, gctb_blocks) are also scored on the loci they change.
95% CIs: paired bootstrap over loci.

Usage: python3 score_panel_factors.py --fit PACKED --notes notes.txt.gz --out OUT.csv [--boot 1000]
         [--config gen_wgs] [--shared FIT_ABL]
  PACKED/all/{eur_panukb, panels, cov_*, win1mb, gctb_blocks}.tsv.gz (qc_ablation_pack.py); notes: factor locus # factor=
  variants= pairs_zeroed= (the driver's .fit.txt lines)
  --shared FIT_ABL: only the loci with an in-sample credible set under every configuration of the QC ablation except the INFO
  and MAF filters (825 loci, as score_qc_ablation.py --exclude only_info95,only_info99,only_maf01).
  --polyfun: add PolyFun's UK Biobank LD (822 loci, so every panel is scored on fewer). Its files have no frequencies, so with
  --config gen_wgs it has every filter but the panel frequency check (PACKED/gen_wgs@eur_polyfun/ holds QC v1 tables).
  --config NAME (default all = QC v1): for a set with the panel frequency check, such as gen_wgs, each panel has its own
  benchmark, so its tables (panel, cov_, cut) are all read from PACKED/NAME@PANEL/ next to that panel's eur_panukb.tsv.gz.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--fit", required=True); ap.add_argument("--notes", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--boot", type=int, default=1000); ap.add_argument("--config", default="all"); ap.add_argument("--shared"); ap.add_argument("--polyfun", action="store_true")
A = ap.parse_args()
sys.argv = ["score_qc_ablation.py", "--fit", A.fit, "--out", os.path.dirname(A.out) or "."]   # it reads its options on import
import score_qc_ablation as q  # noqa: E402

PANELS = ("eur_gctb", "eur_aou", "eur_gnomad") + (("eur_polyfun",) if A.polyfun else ())
WHOLE = tuple(p for p in PANELS if p in ("eur_aou", "eur_polyfun"))      # LD never cut: how hard a group of loci is
CUTS = {"win1mb": "eur_gnomad", "gctb_blocks": "eur_gctb"}
R = {}
for p in PANELS:
    c = "all" if A.config == "all" else f"{A.config}@{p}"
    b = q.bench(c)
    for s in (p, "cov_" + p) + tuple(f for f, x in CUTS.items() if x == p):
        R[s] = q.score_one("fixed", b, q.load(c, s))
loci = sorted(set.intersection(*(set(v["loci"]) for v in R.values())))
if A.shared:
    for c in sorted(os.listdir(A.shared)):
        f = os.path.join(A.shared, c, "eur_panukb.tsv.gz")
        if os.path.exists(f) and c not in ("only_info95", "only_info99", "only_maf01"):
            x = pd.read_csv(f, sep="\t", usecols=["locus", "cs"])
            loci = sorted(set(loci) & set(x.locus[x.cs != -1]))
note = pd.read_csv(A.notes, sep=" ", header=None, names=["factor", "locus", "h", "f", "variants", "pairs"])
note["pairs"] = note.pairs.str.split("=").str[1].astype(int)
rows = []


def add(subset, L, name, x, s=None):
    d = {} if s is None else dict(recovered=int(s.rec.sum()), confident=int(s.conf.sum()), unsupported=int(s.fp.sum()),
                                  unconverged=int((~s.conv).sum()))
    rows.append(dict(subset=subset, loci=len(L), measure=name, value=x[0], lo=np.nanpercentile(x[1:], 2.5),
                     hi=np.nanpercentile(x[1:], 97.5), **d))


def run(subset, L, sources):
    n = len(L)
    W = np.vstack([np.ones(n), np.random.default_rng(1).multinomial(n, np.ones(n) / n, size=A.boot)]).astype(np.float32)
    out = {}
    for s in sources:
        ix = pd.Index(R[s]["loci"]).get_indexer(L)
        out[s] = q.fast_auprc(*(W @ R[s][k][ix] for k in ("tp", "n", "bpos")))
        add(subset, L, f"auprc:{s}", out[s], R[s]["d"].iloc[ix])
    for p in PANELS:
        if p in out and "cov_" + p in out:
            add(subset, L, f"missing_variants:{p}", 1 - out["cov_" + p])
            add(subset, L, f"different_ld:{p}", out["cov_" + p] - out[p])


run("all", loci, list(R))
for f, p in CUTS.items():
    hit = set(note[(note.factor == f) & (note.pairs > 0)].locus)
    run(f"changed_by_{f}", [x for x in loci if x in hit], [f, p, "cov_" + p, *WHOLE])
    run(f"unchanged_by_{f}", [x for x in loci if x not in hit], [p, "cov_" + p, *WHOLE])
hit = {f: set(note[(note.factor == f) & (note.pairs > 0)].locus) for f in CUTS}
for g, L in (("uncut", [x for x in loci if x not in hit["win1mb"] | hit["gctb_blocks"]]),
             ("crosses_blocks", [x for x in loci if x in hit["gctb_blocks"] - hit["win1mb"]]),
             ("over_1mb", [x for x in loci if x in hit["win1mb"]])):
    run(g, L, PANELS + tuple("cov_" + p for p in PANELS))
t = pd.DataFrame(rows).round(4)
t.to_csv(A.out, index=False)
print(t.to_string(index=False))
