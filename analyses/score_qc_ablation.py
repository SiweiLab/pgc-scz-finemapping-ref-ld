#!/usr/bin/env python3
"""Effect of each variant-QC filter on concordance with in-sample fine-mapping (fits from qc_ablation_fit.py).

Definitions are score_bbj.py's, with positives = variants in a benchmark 95% CS with PIP > 0.1 (its *_incs sets).
Two benchmarks per configuration and panel:
  matched  MAIN. The in-sample fit under the same configuration: both sides have the same filter, so only the LD differs.
           A filter can gain by removing hard signals, so report the share of in-sample signals it removes as well.
  fixed    the in-sample fit under QC v1 (all) for every configuration. Not for judging filters: it also penalises a
           different variant set (in-sample LD itself scores 0.83 without QC, 0.86 with indels dropped).
           Calls on variants outside QC v1 are not scored. For `all` the two benchmarks are the same fit.
Loci: the original 843, never re-defined. Within a panel and benchmark every configuration is scored on the same loci,
those with a benchmark CS under every configuration (--all-loci: each configuration's own). --exclude leaves configurations
out: strict INFO and MAF filters leave many loci without a benchmark CS (769 shared loci with them, 825 without).
Each configuration is compared with `none` and with `all` by a paired bootstrap over loci (the same resampled loci for
both). Repeated for all, odd and even chromosomes: choose thresholds on one half, confirm on the other.

FIT_ABL is the packed tree (qc_ablation_pack.py). Recovery is tie-aware, unlike
score_bbj.py: when several variants share the top PIP, sharing any one of them counts, so the result doesn't depend on
row order (at most a few loci differ from the score_bbj.py tables).

Usage: python3 score_qc_ablation.py --fit FIT_ABL --panels eur_gctb,eur_gnomad[,eur_aou] --out OUT_DIR
         [--boot 2000] [--jobs 6] [--drop-unconverged] [--exclude only_info95,only_info99,only_maf01]
Writes OUT_DIR/qc_ablation.csv, one row per (benchmark, half, panel, config).
"""
import argparse
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")   # one thread per worker process
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache

import numpy as np
import pandas as pd

import score_bbj as sb

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--fit", required=True)
ap.add_argument("--panels", default="eur_gctb,eur_gnomad,eur_aou")
ap.add_argument("--out", required=True)
ap.add_argument("--boot", type=int, default=2000)
ap.add_argument("--jobs", type=int, default=6)
ap.add_argument("--drop-unconverged", action="store_true")
ap.add_argument("--all-loci", action="store_true")
ap.add_argument("--loci-file", help="only these loci (first column; e.g. inputs/polyfun_windows_panukb.tsv)")
ap.add_argument("--exclude", default="", help="configurations to leave out, comma-separated")
a = ap.parse_args()
ONLY = None if a.loci_file is None else {x.split()[0] for x in open(a.loci_file) if x.strip()}


def fast_auprc(tp, n, npos):
    """sb.auprc for each row of (B, thresholds) arrays."""
    return np.array([sb.auprc(t, m, p) if p > 0 else np.nan for t, m, p in zip(tp, n, npos)])


def load(cfg, src, drop=False):
    f = os.path.join(a.fit, cfg, src + ".tsv.gz")
    if not os.path.exists(f):
        return None
    d = pd.read_csv(f, sep="\t").rename(columns={"cs": "cs_id"})
    n = os.path.join(a.fit, f"n_variants_{src}.csv.gz")    # a table cut to credible-set rows (AoU) has its counts here
    if os.path.exists(n):
        n = pd.read_csv(n)
        d.attrs["n_variants"] = n[n.config == cfg].set_index("locus").n_variants
    if drop:                                                # as sb.load_fit: an unconverged fit makes no calls
        d.loc[~d.converged, "pip"] = 0.0
        d.loc[~d.converged, "cs_id"] = -1
    return d


@lru_cache(maxsize=1)
def bench_fixed():
    return bench("all")


def bench(cfg):
    b = load(cfg, "eur_panukb")
    if b is not None:
        b["trait"] = "Plt"
        b.loc[b.cs_id == -1, "pip"] = 0.0                   # *_incs: only in-CS variants can be positives
    return b


def score(job):
    """Both benchmarks for one configuration and panel, so each table is read once."""
    cfg, panel = job
    r = load(cfg, panel, a.drop_unconverged)
    out = {}
    for kind, b in (("matched", bench(f"{cfg}@{panel}" if os.path.exists(os.path.join(a.fit, f"{cfg}@{panel}")) else cfg)), ("fixed", bench_fixed())):
        out[kind, cfg, panel] = None if b is None or r is None else score_one(kind, b, r)
    return out


def top(d):
    """locus -> set of in-CS variants sharing the locus's top PIP."""
    m = d.groupby("locus").pip.transform("max")
    return d[d.pip == m].groupby("locus").vkey.agg(set)


def score_one(kind, b, r):
    """Per-locus counts. Loci: a benchmark CS, and fitted by the panel."""
    fitted = r.drop_duplicates("locus").set_index("locus").converged.astype(bool)
    bcs, rcs = b[b.cs_id != -1], r[r.cs_id != -1]
    loci = sorted(l for l in set(bcs.locus) & set(fitted.index) if ONLY is None or l in ONLY)
    # matched: the panel's variants are a subset of the benchmark's, so coverage is a ratio of row counts
    nv = r.attrs.get("n_variants", r.groupby("locus").size())
    cov = nv[nv.index.isin(loci)].sum() / b.locus.isin(loci).sum() if kind == "matched" else np.nan
    # only variants in a CS of either fit can be a positive or a call; a call must be a benchmark variant
    key = pd.MultiIndex.from_frame(rcs[["locus", "vkey"]])
    near = b[b.locus.isin(rcs.locus.unique()) & b.vkey.isin(set(rcs.vkey)) & (b.cs_id == -1)]
    near = near[pd.MultiIndex.from_frame(near[["locus", "vkey"]]).isin(key)]
    u = sb.run_table(rcs, pd.concat([bcs, near]), loci)
    tp, n, bpos, _ = sb.counts(u, loci)
    bb = bcs[bcs.locus.isin(loci)]
    ncs, mx = bb.groupby("locus").cs_id.nunique(), bb.groupby("locus").pip.max()
    conf = [l for l in loci if ncs[l] == 1 and mx[l] >= 0.1]
    bt, rt, rn = top(bb), top(rcs), rcs.groupby("locus").cs_id.nunique()
    rec = {l for l in conf if rn.get(l, 0) == 1 and bt[l] & rt[l]}
    fp = u[u.incs & (u.pip > 0.5) & (u.pb <= 0.1)].groupby("locus").size().reindex(loci, fill_value=0)
    ix = pd.Index(loci)
    d = pd.DataFrame({"conf": ix.isin(conf), "rec": ix.isin(rec), "fp": fp.to_numpy(),
                      "conv": fitted.reindex(loci).to_numpy()}, index=ix)
    return dict(loci=loci, tp=tp, n=n, bpos=bpos, d=d, n_fit=len(fitted), cov=cov)


def signals_removed(job):
    """Share of the unfiltered in-sample signals (in a 95% CS, PIP > 0.1) that the configuration's filters drop."""
    cfg, panel = job
    n, b = bench("none"), bench(f"{cfg}@{panel}" if os.path.exists(os.path.join(a.fit, f"{cfg}@{panel}")) else cfg)
    if n is None or b is None:
        return job, np.nan
    s = n[n.pip > 0.1]
    return job, 1 - pd.MultiIndex.from_frame(s[["locus", "vkey"]]).isin(pd.MultiIndex.from_frame(b[["locus", "vkey"]])).mean()


def main():
    configs = sorted(x for x in os.listdir(a.fit) if "@" not in x and x not in a.exclude.split(",") and os.path.isdir(os.path.join(a.fit, x)))
    res = {}
    with ProcessPoolExecutor(a.jobs) as ex:
        for x in ex.map(score, [(c, p) for c in configs for p in a.panels.split(",")]):
            res.update(x)
        removed = dict(ex.map(signals_removed, [(c, p) for c in configs for p in a.panels.split(",")]))
    for j, v in res.items():
        if v is None:
            print("not scored (fits missing):", *j)
    res = {j: v for j, v in res.items() if v is not None}
    if not a.all_loci:
        for kind, p in sorted({(k, p) for k, _, p in res}):
            mine = [v for (k, _, q), v in res.items() if (k, q) == (kind, p)]
            common = set.intersection(*(set(v["loci"]) for v in mine))
            print(f"{kind} {p}: {len(common)} loci shared by {len(mine)} configurations")
            for v in mine:
                k = np.array([l in common for l in v["loci"]])
                v.update(loci=[l for l in v["loci"] if l in common], tp=v["tp"][k], n=v["n"][k], bpos=v["bpos"][k], d=v["d"][k])
    union = sorted({l for v in res.values() for l in v["loci"]})
    pos = {l: i for i, l in enumerate(union)}
    chrom = np.array([int(l.split("_")[0][3:]) for l in union])
    rows = []
    for half, m in (("all", chrom > 0), ("odd", chrom % 2 == 1), ("even", chrom % 2 == 0)):
        k = np.flatnonzero(m)
        W = np.zeros((a.boot + 1, len(union)), np.float32)
        W[0, k] = 1                                          # row 0 is the data itself
        W[1:, k] = np.random.default_rng(1).multinomial(len(k), np.ones(len(k)) / len(k), size=a.boot)
        stat = {}
        for j, v in res.items():
            w = W[:, [pos[l] for l in v["loci"]]]
            nc = w @ v["d"].conf.to_numpy(np.float32)
            stat[j] = (fast_auprc(w @ v["tp"], w @ v["n"], w @ v["bpos"]),
                       (w @ v["d"].rec.to_numpy(np.float32)) / np.where(nc > 0, nc, np.nan))
        for (kind, c, p), v in res.items():
            s = v["d"][[m[pos[l]] for l in v["loci"]]]
            A, Rr = stat[kind, c, p]
            row = dict(benchmark=kind, half=half, panel=p, config=c, loci=len(s), fitted=v["n_fit"],
                       positives=int(W[0, [pos[l] for l in v["loci"]]] @ v["bpos"]), coverage=v["cov"], signals_removed=removed[c, p],
                       auprc=A[0], auprc_lo=np.nanpercentile(A[1:], 2.5), auprc_hi=np.nanpercentile(A[1:], 97.5),
                       recovered=int(s.rec.sum()), confident=int(s.conf.sum()), recovery=Rr[0],
                       unsupported=int(s.fp.sum()), unsupported_loci=int((s.fp > 0).sum()),
                       unconverged=int((~s.conv).sum()))
            for ref in ("none", "all"):
                if (kind, ref, p) in stat:
                    for nm, x, y in (("auprc", A, stat[kind, ref, p][0]), ("recovery", Rr, stat[kind, ref, p][1])):
                        d = x - y
                        row.update({f"d_{nm}_vs_{ref}": d[0], f"d_{nm}_vs_{ref}_lo": np.nanpercentile(d[1:], 2.5),
                                    f"d_{nm}_vs_{ref}_hi": np.nanpercentile(d[1:], 97.5)})
            rows.append(row)
    os.makedirs(a.out, exist_ok=True)
    t = pd.DataFrame(rows).round(4)
    t.to_csv(os.path.join(a.out, "qc_ablation.csv"), index=False)
    q = t[t.half == "all"].sort_values(["benchmark", "panel", "auprc"])
    print(q[["benchmark", "panel", "config", "loci", "fitted", "positives", "auprc", "d_auprc_vs_none", "d_auprc_vs_all",
             "recovered", "confident", "unsupported", "unconverged"]].to_string(index=False))


if __name__ == "__main__":
    main()
