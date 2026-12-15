#!/usr/bin/env python3
"""Which per-locus measures predict where reference-LD fine-mapping disagrees with the in-sample benchmark?

Label (from score_bbj.py, s_regions_{panel}_{mode}.csv): discordant = an unsupported call (in-CS PIP > 0.5, benchmark
PIP <= 0.1) or a confident benchmark signal not recovered; max_abs_dpip = largest |PIP - benchmark PIP|.

Measures, per (panel, locus) (baseline: lead |z| and number of |z| > 4 variants, to show how much a measure
adds beyond signal strength); higher = more suspect (signs flipped where lower means worse, see SIGN):
  z-consistency    s (estimate_s_rss), kriging_outliers, slalom_outliers   (bbj_checks.py summaries, if present)
  fit behaviour    unconverged, check_prior_retry, n_cs, min_cs_purity, cross_panel_dpip (largest |PIP - mean PIP of
                   the other panels| over shared variants)                (from the fit tables)
  data checks      1 - coverage, 1 - top10_coverage, lead missing, dmaf_max_sig, dmaf_frac01, -min_eig
                   (panel_locus_features.py)
  benchmark-only   dR_max_sig, dR_med_sig (needs the in-sample LD; a reference point, not usable in practice)
Per panel and measure: AUROC for discordant with a 2,000-locus bootstrap CI, Spearman with max_abs_dpip, and for
0/1 measures sensitivity, specificity and PPV.

  python discordance_eval.py --fit FIT_ROOT --labels SCORE_DIR --features FEAT_DIR --out OUT_DIR
         [--panels eur_gnomad,eur_gctb,eur_aou,eur_wgsz] [--mode manuscript]
FIT_ROOT/{panel}/{mode}/*.tsv.gz and *.fit.txt; FIT_ROOT/{panel}/checks/*.summary.tsv (optional);
FEAT_DIR/features_{panel}.tsv (optional). Writes OUT/discordance_eval_{mode}.csv and OUT/discordance_loci_{mode}.csv.
"""
import argparse
import glob
import os

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

# measure: (group, kind, sign); sign -1 = lower value means more suspect
MEASURES = {
    "lead_absz": ("baseline", "score", 1), "n_sig": ("baseline", "score", 1),
    "s": ("z-consistency", "score", 1), "kriging_outliers": ("z-consistency", "score", 1),
    "slalom_outliers": ("z-consistency", "score", 1), "slalom_suspicious": ("z-consistency", "flag", 1),
    "unconverged": ("fit", "flag", 1), "check_prior_retry": ("fit", "flag", 1), "n_cs": ("fit", "score", 1),
    "min_cs_purity": ("fit", "score", -1), "cross_panel_dpip": ("fit", "score", 1),
    "coverage": ("data", "score", -1), "top10_coverage": ("data", "score", -1), "lead_missing": ("data", "flag", 1),
    "dmaf_max_sig": ("data", "score", 1), "dmaf_frac01": ("data", "score", 1), "min_eig": ("data", "score", -1),
    "dR_max_sig": ("benchmark-only", "score", 1), "dR_med_sig": ("benchmark-only", "score", 1),
}


def auroc(score, label):
    score, label = np.asarray(score, float), np.asarray(label, bool)
    ok = np.isfinite(score)
    score, label = score[ok], label[ok]
    pos, neg = np.sort(score[label]), score[~label]
    if not len(pos) or not len(neg):
        return np.nan
    lo = np.searchsorted(pos, neg, "left")
    hi = np.searchsorted(pos, neg, "right")
    return float(((len(pos) - hi).sum() + 0.5 * (hi - lo).sum()) / (len(pos) * len(neg)))


def fit_features(d):
    rows, pips = [], {}
    for f in glob.glob(os.path.join(d, "*.fit.txt")):
        L = os.path.basename(f)[:-8]
        h = open(f).readline()
        row = dict(locus=L, unconverged="converged=FALSE" in h,
                   check_prior_retry="check_prior_retry=TRUE" in h)
        t = f[:-8] + ".tsv.gz"
        if os.path.exists(t):
            x = pd.read_csv(t, sep="\t", usecols=["vkey", "pip", "cs", "cs_min_abs_corr"])
            cs = x[x.cs != -1]
            row.update(n_cs=cs.cs.nunique(), min_cs_purity=cs.cs_min_abs_corr.min() if len(cs) else np.nan)
            pips[L] = x.set_index("vkey").pip
        rows.append(row)
    return pd.DataFrame(rows).set_index("locus"), pips


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fit", required=True)
    ap.add_argument("--labels", required=True)
    ap.add_argument("--features")
    ap.add_argument("--out", required=True)
    ap.add_argument("--panels", default="eur_gnomad,eur_gctb,eur_aou,eur_wgsz")
    ap.add_argument("--mode", default="manuscript")
    ap.add_argument("--boot", type=int, default=2000)
    a = ap.parse_args()
    panels = a.panels.split(",")
    fits = {p: fit_features(os.path.join(a.fit, p, a.mode)) for p in panels}
    rng = np.random.default_rng(1)
    rows, regs = [], []
    for p in panels:
        lab = os.path.join(a.labels, f"s_regions_{p}_{a.mode}.csv")
        if not os.path.exists(lab):
            print(f"{p}: no labels ({lab}), skipped")
            continue
        d = pd.read_csv(lab, index_col=0)
        d["discordant"] = d.discordant.astype(bool)
        ff, pips = fits[p]
        d = d.join(ff, how="left")
        # cross-panel disagreement: against the mean PIP of the other panels on shared variants
        others = [q for q in panels if q != p and q != "eur_wgsz" and fits[q][1]]
        cx = {}
        for L, pp in pips.items():
            o = [fits[q][1][L] for q in others if L in fits[q][1]]
            if o:
                m = pd.concat(o, axis=1).mean(axis=1)
                sh = pp.index.intersection(m.index)
                cx[L] = float((pp[sh] - m[sh]).abs().max()) if len(sh) else np.nan
        d["cross_panel_dpip"] = pd.Series(cx)
        cf = glob.glob(os.path.join(a.fit, p, "checks", "*.summary.tsv"))
        if cf:
            c = pd.concat(pd.read_csv(f, sep="\t") for f in cf).set_index("locus")
            d = d.join(c.drop(columns=[x for x in c.columns if x in d.columns or x == "s"], errors="ignore"))
        if a.features and os.path.exists(os.path.join(a.features, f"features_{p}.tsv")):
            fe = pd.read_csv(os.path.join(a.features, f"features_{p}.tsv"), sep="\t").drop_duplicates("locus", keep="last")
            fe = fe.set_index("locus")
            fe["lead_missing"] = ~fe.lead_in_panel.astype(bool)
            d = d.join(fe)
        regs.append(d.assign(panel=p))
        y = d.discordant.to_numpy()
        B = [rng.integers(0, len(d), len(d)) for _ in range(a.boot)]
        for name, (grp, kind, sign) in MEASURES.items():
            if name not in d.columns or d[name].notna().sum() < 10:
                continue
            x = sign * d[name].astype(float).to_numpy()
            ok = np.isfinite(x)
            r = dict(panel=p, group=grp, measure=name, loci=int(ok.sum()), discordant=int(y[ok].sum()),
                     auroc=auroc(x, y),
                     spearman_maxdpip=spearmanr(x[ok], d.max_abs_dpip.to_numpy()[ok]).statistic)
            bs = np.array([auroc(x[b], y[b]) for b in B])
            r.update(auroc_lo=np.nanpercentile(bs, 2.5), auroc_hi=np.nanpercentile(bs, 97.5))
            if kind == "flag":
                f = d[name].fillna(False).astype(bool).to_numpy()
                r.update(flagged=int(f.sum()), sensitivity=f[y].mean(), specificity=(~f[~y]).mean(),
                         ppv=y[f].mean() if f.any() else np.nan)
            rows.append(r)
    out = pd.DataFrame(rows)
    os.makedirs(a.out, exist_ok=True)
    out.round(4).to_csv(os.path.join(a.out, f"discordance_eval_{a.mode}.csv"), index=False)
    pd.concat(regs).to_csv(os.path.join(a.out, f"discordance_loci_{a.mode}.csv"))
    with pd.option_context("display.width", 220, "display.max_columns", 20, "display.max_rows", 200):
        print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
