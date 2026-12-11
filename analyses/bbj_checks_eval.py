#!/usr/bin/env python3
"""BBJ second example: do s, kriging or SLALOM predict where reference LD fails?

Region labels come from score_bbj.py (results/bbj/s_regions_{panel}_{mode}.csv): discordant = an unsupported call
(in-CS PIP > 0.5, benchmark PIP <= 0.1) or a confident region not recovered; max_abs_dpip = largest |PIP - benchmark|.
Checks come from bbj_checks.py (FIT/{panel}/checks/*.summary.tsv). Per panel and check: AUROC for discordant
(continuous scores) or sensitivity/specificity (flags), Spearman with max_abs_dpip, with 2,000 region bootstraps.

  python bbj_checks_eval.py [--fit ~/work/bbj/fit] [--mode kanai]
Writes results/bbj/checks_eval_{mode}.csv and results/bbj/checks_regions_{mode}.csv.
"""
import argparse
import glob
import os

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results", "bbj")


def auroc(score, label):
    score, label = np.asarray(score, float), np.asarray(label, bool)
    pos, neg = score[label], score[~label]
    if not len(pos) or not len(neg):
        return np.nan
    return (np.sum(pos[:, None] > neg[None, :]) + 0.5 * np.sum(pos[:, None] == neg[None, :])) / (len(pos) * len(neg))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fit", default=os.path.expanduser("~/work/bbj/fit"))
    ap.add_argument("--mode", default="kanai")
    ap.add_argument("--res", default=RES, help="score_bbj.py output folder (labels in, results out)")
    ap.add_argument("--panels", default="eas_panukb,eas_gnomad,eas_aou")
    a = ap.parse_args()
    rng = np.random.default_rng(1)
    rows, regs = [], []
    for panel in a.panels.split(","):
        lab = os.path.join(a.res, f"s_regions_{panel}_{a.mode}.csv")
        fs = glob.glob(os.path.join(a.fit, panel, "checks", "*.summary.tsv"))
        if not os.path.exists(lab) or not fs:
            continue
        c = pd.concat(pd.read_csv(f, sep="\t") for f in fs).set_index("locus")
        d = pd.read_csv(lab, index_col=0).drop(columns="s", errors="ignore").join(c, how="inner")
        d["discordant"] = d.discordant.astype(bool)
        d["kriging_any"] = d.kriging_outliers > 0
        regs.append(d.assign(panel=panel))
        y = d.discordant.to_numpy()
        B = [rng.integers(0, len(d), len(d)) for _ in range(2000)]
        for name, kind in [("s", "score"), ("max_abs_z_std_diff", "score"), ("kriging_outliers", "score"),
                           ("slalom_outliers", "score"), ("kriging_any", "flag"), ("slalom_suspicious", "flag")]:
            x = d[name].astype(float).to_numpy()
            r = dict(panel=panel, check=name, regions=len(d), discordant=int(y.sum()),
                     auroc=auroc(x, y), spearman_maxdpip=spearmanr(x, d.max_abs_dpip).statistic)
            bs = np.array([auroc(x[b], y[b]) for b in B])
            r.update(auroc_lo=np.nanpercentile(bs, 2.5), auroc_hi=np.nanpercentile(bs, 97.5))
            if kind == "flag":
                f = x.astype(bool)
                r.update(flagged=int(f.sum()), sensitivity=f[y].mean(), specificity=(~f[~y]).mean(),
                         ppv=y[f].mean() if f.any() else np.nan)
            rows.append(r)
    out = pd.DataFrame(rows)
    out.round(4).to_csv(os.path.join(a.res, f"checks_eval_{a.mode}.csv"), index=False)
    pd.concat(regs).to_csv(os.path.join(a.res, f"checks_regions_{a.mode}.csv"))
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
