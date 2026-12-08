#!/usr/bin/env python3
"""SLALOM's DENTIST-S outlier check (Kanai et al. 2022; github.com/mkanai/slalom) per ancestry, for every LD panel.

At each locus the lead is the variant with the largest |z| in that ancestry and panel. For every other variant, with r
its LD to the lead:  t = (z - r * z_lead)^2 / (1 - r^2), chi-square with 1 df. Outlier (SLALOM's defaults): r^2 > 0.6
and -log10 p > 4. A locus with any outlier is "suspicious". The test assumes one causal variant, so a true second
signal in LD with the lead can also be flagged; and it says little where the ancestry's lead is weak (see z_lead).
Variants: non-palindromic, with a finite z and LD in the panel, as given to SuSiEx and used for s. Read-only; no fits.

  LD_ROOT=... SS_ROOT=... python3 slalom.py [--panels eur_gctb,eas_aou,...] --jobs 8
Writes OUT/slalom_loci.csv (a row per locus and panel) and OUT/slalom_outliers.csv (a row per outlier variant).
"""
import argparse
import os
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.stats import chi2

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "pipeline"))
import ld_io  # noqa: E402

PANELS = "eur_gctb,eur_aou,eur_panukb,eur_gnomad,eas_aou,eas_panukb,eas_gnomad"
R2, NLOGP = 0.6, 4.0


def dentist_s(z, r, lead):
    """-log10 p per variant; NaN at the lead."""
    with np.errstate(divide="ignore", invalid="ignore"):
        t = (z - r * z[lead]) ** 2 / (1 - r ** 2)
    t = np.where(t < 0, np.inf, t)       # |r| > 1, as in SLALOM
    t[lead] = np.nan
    return chi2.logsf(t, 1) / -np.log(10)


def one(job):
    L, panel = job
    m = ld_io.load_master(L)
    ss = ld_io.load_ss(panel[:3], L)
    R, snps = ld_io.load_ld(panel, L)
    ok = [v for v in m.index[~m["palindromic"]] if v in ss.index and v in snps.index and np.isfinite(ss.at[v, "z"])]
    row = dict(locus=L, panel=panel, n_variants=len(ok))
    if len(ok) < 2:
        return row, []
    z = ss.loc[ok, "z"].to_numpy(float)
    lead = int(np.abs(z).argmax())
    pos = snps.index.get_indexer(ok)
    r = R[pos[lead], pos].astype(float)
    nl = dentist_s(z, r, lead)
    hi = r ** 2 > R2
    out = np.flatnonzero(hi & (nl > NLOGP))
    others = hi & ~np.isnan(nl)
    row.update(lead=m.at[ok[lead], "rsid"], z_lead=z[lead], n_r2=int(hi.sum()), n_outliers=len(out),
               max_nlog10p=nl[others].max() if others.any() else np.nan)
    return row, [dict(locus=L, panel=panel, variant=m.at[ok[k], "rsid"], vkey=ok[k], z=z[k], r_to_lead=r[k],
                      z_expected=r[k] * z[lead], nlog10p=nl[k]) for k in out]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--loci-file", default=os.path.join(HERE, "..", "inputs", "loci_250.txt"))
    ap.add_argument("--panels", default=PANELS)
    ap.add_argument("--out", default=os.path.join(HERE, "..", "results", "slalom"))
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    jobs = [(x.strip(), p) for p in a.panels.split(",") for x in open(a.loci_file) if x.strip()]
    with Pool(a.jobs) as pool:
        res = pool.map(one, jobs, chunksize=1)
    t = pd.DataFrame([r for r, _ in res])
    cols = ["locus", "panel", "variant", "vkey", "z", "r_to_lead", "z_expected", "nlog10p"]
    o = pd.DataFrame([x for _, xs in res for x in xs], columns=cols)
    t.to_csv(os.path.join(a.out, "slalom_loci.csv"), index=False)
    o.to_csv(os.path.join(a.out, "slalom_outliers.csv"), index=False)
    g = t.groupby("panel", sort=False)
    print(pd.DataFrame({"loci": g.size(), "suspicious": g.n_outliers.agg(lambda x: int((x > 0).sum())),
                        "outlier_variants": g.n_outliers.sum().astype(int)}).to_string())
    # the calls the benchmark does not support: was the locus, and the variant itself, flagged in either ancestry?
    from score_susiex_panels import PAIRS
    f = os.path.join(HERE, "..", "results", "susiex_panels", "unsupported_calls.csv")
    u = pd.read_csv(f, dtype={"rsid": str})
    bad = t[t.n_outliers > 0].groupby("panel").locus.agg(set).to_dict()
    var = set(zip(o.panel, o.locus, o.variant))
    u["locus_flagged"] = [any(x.locus in bad.get(p, ()) for p in PAIRS[x.pair][1:]) for x in u.itertuples()]
    u["variant_flagged"] = [any((p, x.locus, x.rsid) in var for p in PAIRS[x.pair][1:]) for x in u.itertuples()]
    print("\n" + u[["pair", "locus", "rsid", "pip", "locus_flagged", "variant_flagged"]].to_string(index=False))


if __name__ == "__main__":
    main()
