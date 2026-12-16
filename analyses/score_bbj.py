#!/usr/bin/env python3
"""Pan-UKB platelet example: score SuSiE on reference LD panels against the in-sample benchmark (panukb_bench.py).

Definitions are those of score_susiex_panels.py (Supplementary Fig. 12), with the in-sample SuSiE fit (Pan-UKB EUR z + Pan-UKB EUR LD) as the benchmark:
  regions        loci with at least one benchmark 95% CS (cs_id != -1), autosomes only
  positives      benchmark PIP > 0.1
  call           a member of one of the run's 95% CSs (min |r| >= 0.5) at PIP above the threshold
  auprc_allpos   recall over EVERY benchmark positive, variants the panel lacks included (primary)
  auprc          recall over the positives the run analysed
  confident      single-CS benchmark regions with max PIP >= 0.1; recovered = exactly one CS whose top variant is the
                 benchmark's top variant
  fp50 / fp90    in-CS calls at PIP > 0.5 / 0.9 with benchmark PIP <= 0.1 ("unsupported")
  noise floor    the FINEMAP-named table from panukb_bench.py (--floor-mode), scored the same way; skipped when it is
                 the benchmark itself (both modes manuscript), where it would score 1 by construction
Panel differences: region bootstrap (2,000) for AUPRC, exact McNemar test for recovery.
s: AUROC for a discordant region (an unsupported call, or a confident region not recovered), and Spearman with the
max |PIP - benchmark PIP| over the region.

  python score_bbj.py --fit FIT_DIR --bbj BENCH_DIR [--sources eur_gnomad,eur_gctb,eur_aou] [--mode manuscript] --out OUT
                      [--loci-subset LOCI_TXT] [--drop-unconverged]
Writes OUT/pr_curve_{mode}.csv (recall over every positive, precision, per PIP threshold), OUT/summary_{mode}.csv, OUT/per_trait_{mode}.csv, OUT/unsupported_{mode}.csv, OUT/s_{mode}.csv.
"""
import argparse
import glob
import os

import numpy as np
import pandas as pd
from scipy.stats import binomtest, mannwhitneyu, spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
THR = np.round(np.arange(0.99, 0.0, -0.01), 2)
N_BOOT = 2000
SOURCES = ["eur_gnomad", "eur_gctb", "eur_aou"]
COHORT = "PANUKB"


def vkey(df):
    a, b = df.allele1.str.upper(), df.allele2.str.upper()
    return df.chromosome.astype(str) + ":" + df.position.astype(str) + ":" + np.where(a < b, a, b) + ":" + np.where(a < b, b, a)


def locus_name(region, trait):
    c, se = region.split(":")
    s, e = se.split("-")
    return f"chr{c}_{s}_{e}_{trait}"


def load_bbj(bbj_dir, method):
    out = []
    for f in sorted(glob.glob(os.path.join(bbj_dir, f"{COHORT}.*.Kanai2021.{method}.tsv.gz"))):
        trait = os.path.basename(f).split(".")[1]
        d = pd.read_csv(f, sep="\t", dtype={"chromosome": str},
                        usecols=["chromosome", "position", "allele1", "allele2", "region", "pip", "cs_id"])
        d["vkey"] = vkey(d)
        d["locus"] = [locus_name(r, trait) for r in d.region]
        d["trait"] = trait
        out.append(d[["locus", "trait", "vkey", "pip", "cs_id"]])
    d = pd.concat(out)
    return d.drop_duplicates(["locus", "vkey"], keep=False)


def converged(f):
    """converged flag from the .fit.txt next to a fit table (True when there is none)."""
    t = f[:-len(".tsv.gz")] + ".fit.txt"
    return not os.path.exists(t) or "converged=FALSE" not in open(t).read()


def load_fit(fit_dir, source, mode, drop_unconverged=False):
    """Fit tables with a per-locus `converged` column. drop_unconverged: an unconverged locus keeps its variants
    (coverage unchanged) but makes no calls (PIP 0, no CS), as if the analyst discarded that fit."""
    fs = glob.glob(os.path.join(fit_dir, source, mode, "*.tsv.gz"))
    if not fs:
        return None
    out = [pd.read_csv(f, sep="\t", usecols=["vkey", "pip", "cs"]).assign(
        locus=os.path.basename(f)[:-len(".tsv.gz")], converged=converged(f)) for f in fs]
    d = pd.concat(out).rename(columns={"cs": "cs_id"})
    if drop_unconverged:
        d.loc[~d.converged, "pip"] = 0.0
        d.loc[~d.converged, "cs_id"] = -1
    return d


def run_table(run, bench, loci):
    """Benchmark rows of these loci, with the run's PIP and CS membership (NaN pip = variant not analysed)."""
    b = bench[bench.locus.isin(loci)][["locus", "trait", "vkey", "pip", "cs_id"]].rename(
        columns={"pip": "pb", "cs_id": "csb"})
    r = run[run.locus.isin(loci)][["locus", "vkey", "pip", "cs_id"]]
    u = b.merge(r, on=["locus", "vkey"], how="left")
    u["incs"] = u.cs_id.fillna(-1).ne(-1)
    return u


def counts(u, loci):
    idx = pd.Series(range(len(loci)), index=loci)
    seen = u.pip.notna().to_numpy()
    i = idx.loc[u.locus].to_numpy()
    pos = (u.pb > 0.1).to_numpy()
    call = (u.pip.fillna(0).to_numpy()[:, None] > THR[None, :]) & u.incs.to_numpy()[:, None]
    tp, n = np.zeros((len(loci), len(THR))), np.zeros((len(loci), len(THR)))
    np.add.at(tp, i, call & pos[:, None])
    np.add.at(n, i, call)
    bpos, spos = np.zeros(len(loci)), np.zeros(len(loci))
    np.add.at(bpos, i, pos)
    np.add.at(spos, i, pos & seen)
    return tp, n, bpos, spos


def auprc(tp, n, npos):
    ok = n > 0
    r = np.concatenate([[0.0], tp[ok] / npos])
    pr = np.concatenate([[1.0], tp[ok] / n[ok]])
    o = np.lexsort((-pr, r))  # tied recall: highest precision first, so the curve keeps its best point
    r, pr = r[o], pr[o]
    return float(np.sum(np.diff(r) * (pr[1:] + pr[:-1]) / 2))


def recovered(u, run, conf, lead):
    r = run[run.locus.isin(conf)]
    ncs = r[r.cs_id != -1].groupby("locus").cs_id.nunique()
    top = r[r.cs_id != -1].sort_values("pip").groupby("locus").tail(1).set_index("locus").vkey
    return pd.Series({l: ncs.get(l, 0) == 1 and top.get(l) == lead[l] for l in conf}, dtype=bool)


def auroc(score, label):
    score, label = np.asarray(score, float), np.asarray(label, bool)
    if label.all() or not label.any():
        return np.nan
    return mannwhitneyu(score[label], score[~label]).statistic / (label.sum() * (~label).sum())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fit", default=os.path.expanduser("~/work/panukb_plt/fit"))
    ap.add_argument("--bbj", default=os.path.expanduser("~/work/panukb_plt/bench_ms"),
                    help="benchmark tables from panukb_bench.py")
    ap.add_argument("--mode", default="manuscript")
    ap.add_argument("--cohort", default="PANUKB", help="file prefix of the benchmark tables (panukb_bench.py)")
    ap.add_argument("--sources", help="comma-separated LD sources (default: eur_gnomad,eur_gctb,eur_aou)")
    ap.add_argument("--out", default=os.path.join(HERE, "..", "results", "panukb_plt", "manuscript", "bench_ms"))
    ap.add_argument("--drop-unconverged", action="store_true",
                    help="loci a panel did not converge on make no calls for that panel (all loci still scored)")
    ap.add_argument("--loci-subset", help="file of locus names, one per line: score only these (a sensitivity "
                                          "analysis, e.g. loci genome-wide significant in a second GWAS)")
    a = ap.parse_args()
    global COHORT, SOURCES
    COHORT = a.cohort
    SOURCES = a.sources.split(",") if a.sources else SOURCES
    os.makedirs(a.out, exist_ok=True)

    bench = load_bbj(a.bbj, "SuSiE")
    fm = load_bbj(a.bbj, "FINEMAP")[["locus", "vkey", "pip", "cs_id"]]
    same = bench[["locus", "vkey", "pip", "cs_id"]].merge(fm, on=["locus", "vkey"], how="outer", suffixes=("", "_f"))
    if len(same) == len(bench) and np.allclose(same.pip, same.pip_f, atol=1e-9, equal_nan=True) \
            and same.cs_id.fillna(-1).eq(same.cs_id_f.fillna(-1)).all():
        print("noise floor = the benchmark itself (same fit): not scored")
        runs = {}
    else:
        runs = {"finemap_insample": fm}
    for s in SOURCES:
        r = load_fit(a.fit, s, a.mode, a.drop_unconverged)
        if r is not None:
            runs[s] = r
    # regions: a benchmark CS, autosomal, fitted by every reference panel present
    loci = set(bench[bench.cs_id != -1].locus)
    loci = {l for l in loci if not l.startswith("chrX")}
    fitted = {s: set(r.locus) for s, r in runs.items() if s != "finemap_insample"}
    for s, f in fitted.items():
        miss = loci - f
        if miss:
            print(f"{s}: {len(miss)} benchmark regions not fitted, dropped for every run: {sorted(miss)[:5]}")
        loci &= f
    if a.loci_subset:
        sub = {x.strip() for x in open(a.loci_subset) if x.strip()}
        print(f"--loci-subset: {len(loci & sub)} of {len(loci)} regions kept ({len(sub - loci)} listed loci not scored)")
        loci &= sub
    loci = sorted(loci)
    b = bench[bench.locus.isin(loci)]
    ncs = b[b.cs_id != -1].groupby("locus").cs_id.nunique()
    single = ncs[ncs == 1].index
    mx = b.groupby("locus").pip.max()
    conf = sorted(l for l in single if mx[l] >= 0.1)
    lead = b[b.cs_id != -1].sort_values("pip").groupby("locus").tail(1).set_index("locus").vkey.to_dict()
    trait = b.drop_duplicates("locus").set_index("locus").trait.reindex(loci)
    print(f"regions {len(loci)}, confident {len(conf)}, positives {int((b.pb if 'pb' in b else b.pip).gt(0.1).sum())}")

    rng = np.random.default_rng(1)
    W = rng.multinomial(len(loci), np.ones(len(loci)) / len(loci), size=N_BOOT).astype(float)
    rows, boot, rec, unsup, per_trait, disc, curves = [], {}, {}, [], [], {}, []
    for name, run in runs.items():
        u = run_table(run, bench, loci)
        tp, n, bpos, spos = counts(u, loci)
        T, Nc = tp.sum(0), n.sum(0)
        curves.append(pd.DataFrame({"run": name, "threshold": THR, "calls": Nc.astype(int), "tp": T.astype(int),
                                    "recall": T / bpos.sum(), "precision": np.where(Nc > 0, T / np.maximum(Nc, 1), np.nan)}))
        boot[name] = np.array([auprc(w @ tp, w @ n, w @ bpos) for w in W])
        rec[name] = recovered(u, run, conf, lead)
        fp = u[u.incs & (u.pip > 0.5) & (u.pb <= 0.1)]
        unsup.append(fp.assign(run=name))
        cov = u.pip.notna()
        conv = run[run.locus.isin(loci)].drop_duplicates("locus").converged if "converged" in run else None
        rows.append(dict(run=name, regions=len(loci), positives=int(bpos.sum()), positives_seen=int(spos.sum()),
                         variant_coverage=round(cov.mean(), 3), auprc_allpos=auprc(tp.sum(0), n.sum(0), bpos.sum()),
                         auprc=auprc(tp.sum(0), n.sum(0), spos.sum()),
                         auprc_lo=np.percentile(boot[name], 2.5), auprc_hi=np.percentile(boot[name], 97.5),
                         recovered=int(rec[name].sum()), n_confident=len(conf), fp50=len(fp),
                         fp90=int((fp.pip > 0.9).sum()), fp50_regions=fp.locus.nunique(),
                         converged=int(conv.sum()) if conv is not None else len(loci),
                         unconverged_dropped=bool(a.drop_unconverged and conv is not None)))
        for t in sorted(trait.unique()):
            k = (trait == t).to_numpy()
            ct = [l for l in conf if trait[l] == t]
            per_trait.append(dict(run=name, trait=t, regions=int(k.sum()), positives=int(bpos[k].sum()),
                                  auprc_allpos=auprc(tp[k].sum(0), n[k].sum(0), bpos[k].sum()),
                                  recovered=int(rec[name][ct].sum()), n_confident=len(ct),
                                  fp50=int(fp.locus.map(trait).eq(t).sum())))
        dpip = (u.pip.fillna(0) - u.pb).abs().groupby(u.locus).max().reindex(loci)
        bad = pd.Series(False, index=loci)
        bad[fp.locus.unique()] = True
        bad[[l for l in conf if not rec[name][l]]] = True
        disc[name] = pd.DataFrame({"discordant": bad, "max_abs_dpip": dpip})

    summ = pd.DataFrame(rows)
    pd.concat(curves).round(5).to_csv(os.path.join(a.out, f"pr_curve_{a.mode}.csv"), index=False)
    names = list(runs)
    pairs = [(x, y) for i, x in enumerate(names) for y in names[i + 1:]]
    comp = []
    for x, y in pairs:
        d = boot[x] - boot[y]
        g, l = int((rec[x] & ~rec[y]).sum()), int((~rec[x] & rec[y]).sum())
        comp.append(dict(a=x, b=y, d_auprc=summ.set_index("run").auprc_allpos[x] - summ.set_index("run").auprc_allpos[y],
                         d_lo=np.percentile(d, 2.5), d_hi=np.percentile(d, 97.5), rec_a_only=g, rec_b_only=l,
                         mcnemar_p=binomtest(g, g + l).pvalue if g + l else 1.0))
    s_rows = []
    for s in SOURCES:
        f = sorted(glob.glob(os.path.join(a.fit, s, "s_parts", "*.tsv"))) or \
            ([os.path.join(a.fit, s, "s.tsv")] if os.path.exists(os.path.join(a.fit, s, "s.tsv")) else [])
        if not f or s not in disc:
            continue
        sv = pd.concat(pd.read_csv(x, sep="\t") for x in f).drop_duplicates("locus", keep="last").set_index("locus").s
        dd = disc[s].join(sv, how="left")
        ok = dd.s.notna()
        rho = spearmanr(dd.s[ok], dd.max_abs_dpip[ok])
        s_rows.append(dict(panel=s, regions=int(ok.sum()), discordant=int(dd.discordant[ok].sum()),
                           median_s=dd.s[ok].median(), auroc_s=auroc(dd.s[ok], dd.discordant[ok]),
                           spearman_s_maxdpip=rho.statistic, spearman_p=rho.pvalue))
        dd.assign(trait=trait).to_csv(os.path.join(a.out, f"s_regions_{s}_{a.mode}.csv"))
    summ.round(4).to_csv(os.path.join(a.out, f"summary_{a.mode}.csv"), index=False)
    pd.DataFrame(comp).round(4).to_csv(os.path.join(a.out, f"comparisons_{a.mode}.csv"), index=False)
    pd.DataFrame(per_trait).round(4).to_csv(os.path.join(a.out, f"per_trait_{a.mode}.csv"), index=False)
    pd.concat(unsup).to_csv(os.path.join(a.out, f"unsupported_{a.mode}.csv"), index=False)
    pd.DataFrame(s_rows).round(4).to_csv(os.path.join(a.out, f"s_{a.mode}.csv"), index=False)
    with pd.option_context("display.width", 200, "display.max_columns", 30):
        print(summ.round(3).to_string(index=False))
        print(pd.DataFrame(comp).round(3).to_string(index=False))
        print(pd.DataFrame(s_rows).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
