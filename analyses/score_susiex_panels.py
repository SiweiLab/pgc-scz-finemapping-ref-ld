#!/usr/bin/env python3
"""Score the six SuSiEx LD pairs against the in-sample benchmark (Yuan et al.). No refits; runs on the laptop.

Same definitions as the paper (figures/susiex_eur_panel_stats.py): 193 loci with a benchmark CS, positives = benchmark
PIP > 0.1, a call = a member of a purity-passing CS. Reported on all loci, and without the loci wider than 1 Mb, where
gnomAD's LD is incomplete. Per pair:
  auprc          as in the paper: recall over the positives the run analysed
  auprc_allpos   recall over EVERY benchmark positive. A panel that lacks a variant is not penalised for it in `auprc`,
                 so `auprc` alone flatters low-coverage panels; compare panels on this one
  recovered      exact top variant, exactly one CS (Fig. 1c), at the 122 confident loci
  fp50 / fp90    calls at PIP > 0.5 / 0.9 with benchmark PIP <= 0.1 ("unsupported")
  extra_cs       loci with more CSs than the benchmark
Each pair is compared with the primary (GCTB + AoU) on the same loci: locus bootstrap for the AUPRC difference, exact
McNemar test for recovery.

  python score_susiex_panels.py [--out ../results/susiex_panels] [--require-all]
Writes OUT/summary.csv, OUT/unsupported_calls.csv, OUT/s_vs_error.csv.
"""
import argparse
import io
import os
import re
import sys
import zipfile

import numpy as np
import pandas as pd
from scipy.stats import binomtest, spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
OLD, NEW = "susiex_eur_panel", "susiex_panels"
# tag -> (results dir, EUR panel, EAS panel)
PAIRS = {"gctb": (OLD, "eur_gctb", "eas_aou"), "euraou": (OLD, "eur_aou", "eas_aou"),
         "gctb_panukb": (NEW, "eur_gctb", "eas_panukb"), "panukb_panukb": (NEW, "eur_panukb", "eas_panukb"),
         "gctb_gnomad": (NEW, "eur_gctb", "eas_gnomad"), "gnomad_gnomad": (NEW, "eur_gnomad", "eas_gnomad")}
PRIMARY = "gctb"
THR = np.unique(np.round(np.concatenate([np.arange(0.01, 1.0, 0.01)]), 2))[::-1]   # high to low
WIDE = 1_000_000
N_BOOT = 2000


def benchmark():
    """Benchmark PIPs at the loci with a CS; n CSs per locus; lead variant of the single-CS loci."""
    ncs, lead = {}, {}
    with zipfile.ZipFile(os.path.join(ROOT, "inputs", "external", "yuan2024_susiex_output.zip")) as z:
        for f in z.namelist():
            if not f.endswith(".summary"):
                continue
            head, _, body = z.read(f).decode().partition("\n")
            c, lo, hi = re.match(r"#\s*chr(\w+):(\d+)-(\d+)", head).groups()
            # one window is named differently in our locus list (as in figures/bench_sensfdr.py)
            l = {"chr15_34646330_34663925": "chr15_34645987_34664593"}.get(f"chr{c}_{lo}_{hi}", f"chr{c}_{lo}_{hi}")
            if body.startswith("NULL"):
                continue
            t = pd.read_csv(io.StringIO(body), sep="\t", dtype={"MAX_PIP_SNP": str})
            ncs[l] = len(t)
            if len(t) == 1:
                lead[l] = t.MAX_PIP_SNP[0]
    b = pd.read_csv(os.path.join(ROOT, "results", "benchmark", "pip_vectors_susiex_published_full.csv.gz"), dtype={"rsid": str})
    b = b[b.locus.isin(ncs)].groupby(["locus", "rsid"], as_index=False).pip.max().rename(columns={"pip": "pb"})
    return b, ncs, lead


def load(tag, b, loci):
    d = os.path.join(ROOT, "results", PAIRS[tag][0])
    p = pd.read_csv(f"{d}/susiex_{tag}_noambig_pip.csv.gz", dtype={"rsid": str})
    c = pd.read_csv(f"{d}/susiex_{tag}_noambig_cs.csv.gz")
    p, c = p[p.locus.isin(loci)], c[c.locus.isin(loci)]
    mem = c.assign(rsid=c.members.str.split(";")).explode("rsid")[["locus", "rsid"]].drop_duplicates().assign(incs=True)
    p = p.merge(mem, on=["locus", "rsid"], how="left").merge(b, on=["locus", "rsid"], how="left")
    p["incs"] = p.incs.notna()
    return p, c


def counts(p, loci):
    """Per-locus [locus x threshold] true calls and calls, and the positives this run analysed."""
    u = p[p.pb.notna()]
    i = pd.Series(range(len(loci)), index=loci).loc[u.locus].to_numpy()
    pos = (u.pb > 0.1).to_numpy()
    call = (u.pip.to_numpy()[:, None] > THR[None, :]) & u.incs.to_numpy()[:, None]
    tp, n, seen = np.zeros((len(loci), len(THR))), np.zeros((len(loci), len(THR))), np.zeros(len(loci))
    np.add.at(tp, i, call & pos[:, None])
    np.add.at(n, i, call)
    np.add.at(seen, i, pos)
    return tp, n, seen


def auprc(tp, n, npos):
    """Trapezoid area from recall 0 to the run's reach (precision 0 beyond it), starting at (0, 1)."""
    ok = n > 0
    r = np.concatenate([[0.0], tp[ok] / npos])
    pr = np.concatenate([[1.0], tp[ok] / n[ok]])
    o = np.lexsort((-pr, r))  # tied recall: highest precision first, so the curve keeps its best point
    r, pr = r[o], pr[o]
    return float(np.sum(np.diff(r) * (pr[1:] + pr[:-1]) / 2))


def recovered(p, c, lead, loci):
    ncs = c.groupby("locus").size()
    top = p[p.incs].sort_values("pip").groupby("locus").tail(1).set_index("locus").rsid
    return pd.Series({l: ncs.get(l, 0) == 1 and top.get(l) == lead[l] for l in loci}, dtype=bool)


def s_table():
    """Per-locus s on each panel's own variants, from whichever tables exist."""
    out = []
    for f in ("eas_panels/s_eas_panels.csv", "susiex_panels/s_eur_panels.csv"):
        f = os.path.join(ROOT, "results", f)
        if os.path.exists(f):
            t = pd.read_csv(f)
            out.append(t[~t.common_set][["locus", "panel", "s"]])
    t = pd.concat(out).pivot(index="locus", columns="panel", values="s")
    # EUR GCTB has been known since the primary analysis
    if "eur_gctb" not in t:
        g = pd.read_csv(os.path.join(ROOT, "results", "s_statistic", "s_susier_per_ancestry.csv"))
        t["eur_gctb"] = g[g.panel == "eur_gctb"].set_index("locus").s_susier_n
    return t


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=os.path.join(ROOT, "results", NEW))
    ap.add_argument("--require-all", action="store_true", help="fail unless all six pairs are there")
    a = ap.parse_args()
    have = [t for t, (d, *_) in PAIRS.items() if os.path.exists(os.path.join(ROOT, "results", d, f"susiex_{t}_noambig_pip.csv.gz"))]
    miss = [t for t in PAIRS if t not in have]
    if miss:
        if a.require_all:
            sys.exit(f"pairs not run yet: {miss}")
        print(f"pairs not run yet, skipped: {miss}")
    b, ncs, lead = benchmark()
    m = pd.read_csv(os.path.join(ROOT, "inputs", "master_variants_250.tsv.gz"), sep="\t", usecols=["locus", "bp"])
    span = m.groupby("locus").bp.agg(lambda x: x.max() - x.min())
    conf = [x.strip() for x in open(os.path.join(ROOT, "inputs", "loci_confident122.txt")) if x.strip()]
    S = s_table()
    everything = sorted(ncs)
    D = {t: load(t, b, everything) for t in have}
    rows, fps, sv = [], [], []
    for subset, loci in (("all", everything), ("span<=1Mb", [l for l in everything if span[l] <= WIDE])):
        c122 = [l for l in conf if l in loci]
        bpos = b[(b.pb > 0.1) & b.locus.isin(loci)].groupby("locus").size().reindex(loci, fill_value=0).to_numpy(float)
        W = np.random.default_rng(0).multinomial(len(loci), np.full(len(loci), 1 / len(loci)), size=N_BOOT).astype(float)
        boot, rec = {}, {}
        for t in have:
            p, c = (x[x.locus.isin(loci)] for x in D[t])
            tp, n, seen = counts(p, loci)
            boot[t] = np.array([auprc(w @ tp, w @ n, w @ bpos) for w in W])
            rec[t] = recovered(p, c, lead, c122)
            k = c.groupby("locus").size().reindex(loci, fill_value=0)
            fp = p[p.incs & (p.pip > 0.5) & (p.pb <= 0.1)]
            _, eur, eas = PAIRS[t]
            rows.append(dict(
                subset=subset, pair=t, eur_ld=eur, eas_ld=eas, loci=len(loci), variants=len(p),
                positives_seen=int(seen.sum()), positives=int(bpos.sum()),
                auprc=auprc(tp.sum(0), n.sum(0), seen.sum()), auprc_allpos=auprc(tp.sum(0), n.sum(0), bpos.sum()),
                recovered=int(rec[t].sum()), n_recovery=len(c122), fp50=len(fp), fp90=int((fp.pip > 0.9).sum()),
                cs=len(c), extra_cs=int((k > pd.Series(ncs).loc[loci]).sum()),
                median_s_eur=S[eur].reindex(loci).median() if eur in S else np.nan,
                median_s_eas=S[eas].reindex(loci).median() if eas in S else np.nan))
            if subset == "all":
                sl = S.reindex(loci)
                ss = {x: sl[x] if x in S else pd.Series(np.nan, index=loci) for x in (eur, eas)}
                fps.append(fp.assign(pair=t, s_eur=fp.locus.map(ss[eur]), s_eas=fp.locus.map(ss[eas]), span=fp.locus.map(span)))
                u = p[p.pb.notna()]
                err = (u.pip - u.pb).abs().groupby(u.locus).max().reindex(loci)
                for x in (eur, eas):
                    ok = ss[x].notna() & err.notna()
                    if ok.sum() > 10:
                        r = spearmanr(ss[x][ok], err[ok])
                        sv.append(dict(pair=t, s_of=x, n_loci=int(ok.sum()), rho=r[0], p=r[1]))
        for r in rows:
            if r["subset"] != subset or r["pair"] == PRIMARY:
                continue
            t = r["pair"]
            lo, hi = np.percentile(boot[t] - boot[PRIMARY], [2.5, 97.5])
            gain, lost = int((rec[t] & ~rec[PRIMARY]).sum()), int((~rec[t] & rec[PRIMARY]).sum())
            r.update(d_auprc_lo=lo, d_auprc_hi=hi, rec_gained=gain, rec_lost=lost,
                     rec_p=binomtest(gain, gain + lost).pvalue if gain + lost else 1.0)
    os.makedirs(a.out, exist_ok=True)
    R = pd.DataFrame(rows)
    R.to_csv(os.path.join(a.out, "summary.csv"), index=False, float_format="%.6g")
    F = pd.concat(fps).sort_values(["pair", "pip"], ascending=[True, False])
    F[["pair", "locus", "rsid", "pip", "pb", "s_eur", "s_eas", "span"]].to_csv(
        os.path.join(a.out, "unsupported_calls.csv"), index=False, float_format="%.6g")
    pd.DataFrame(sv).to_csv(os.path.join(a.out, "s_vs_error.csv"), index=False, float_format="%.4g")
    pd.set_option("display.width", 250)
    for subset, g in R.groupby("subset", sort=False):
        print(f"\n{subset}\n" + g.drop(columns="subset").set_index("pair").T.to_string(float_format=lambda v: f"{v:.4f}"))


if __name__ == "__main__":
    main()
