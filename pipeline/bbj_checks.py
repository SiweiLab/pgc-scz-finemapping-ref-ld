#!/usr/bin/env python3
"""BBJ second example: LD-consistency checks per region and panel, on the exact z and LD given to SuSiE.

  s        susieR estimate_s_rss (in R, with kriging)
  kriging  susieR kriging_rss; a variant is an outlier by susieR's rule (logLR > 2 and |z| > 2)
  SLALOM   DENTIST-S against the lead (largest |z|): outlier if r^2 > 0.6 and -log10 p > 4 (analyses/slalom.py)
Variants: those in the fit output (bbj_fit.py), i.e. the GWAS variants the panel carries; if SuSiE failed in every
mode, the same set rebuilt from the GWAS and the LD.

Writes OUT/{source}/checks/{locus}.tsv.gz (a row per variant) and OUT/{source}/checks/{locus}.summary.tsv (one row).
Resumable. Usage: python bbj_checks.py --source eas_panukb --loci L1[,L2]
Environment as bbj_fit.py.
"""
import argparse
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "analyses"))
import ld_io  # noqa: E402
from bbj_fit import LD_ROOT, MASTER, N, OUT, RSCRIPT, bbj_ss  # noqa: E402
from slalom import R2, NLOGP, dentist_s  # noqa: E402

K_SCRIPT = os.path.join(HERE, "methods", "run_kriging_bbj.R")


def check(source, locus):
    d = os.path.join(OUT, source, "checks")
    summ = os.path.join(d, f"{locus}.summary.tsv")
    if os.path.exists(summ):
        return "skip"
    fit = None
    for m in ("manuscript", "erv_false", "kanai"):       # same variants in every mode
        f = os.path.join(OUT, source, m, f"{locus}.tsv.gz")
        if os.path.exists(f):
            fit = pd.read_csv(f, sep="\t", usecols=["vkey", "z"])
            break
    trait = locus.rsplit("_", 1)[1]
    try:
        R, snps = ld_io.load_ld(source, locus, LD_ROOT, MASTER)
    except FileNotFoundError:
        return "no ld"
    if fit is None:
        # SuSiE failed in every mode: the variants bbj_fit.py would have fitted (GWAS variants the panel carries)
        chrom, start, end = locus.split("_")[:3]
        ss = bbj_ss(trait, f"{chrom.replace('chr', '')}:{start}-{end}")
        ss = ss.loc[snps.index[snps.index.isin(ss.index)]]
        fit = pd.DataFrame({"vkey": ss.index, "z": (ss.beta_marginal / ss.se_marginal).to_numpy()})
    i = pd.Index(snps.index).get_indexer(fit.vkey)
    if (i < 0).any():
        return f"{int((i < 0).sum())} fitted variants missing from the LD"
    R = R[np.ix_(i, i)]
    z = fit.z.to_numpy()
    tmp = tempfile.mkdtemp(prefix="bbjk_", dir=os.environ.get("TMPDIR"))
    try:
        pd.DataFrame({"z": z}).to_csv(os.path.join(tmp, "z.tsv"), sep="\t", index=False)
        R.astype("<f4").tofile(os.path.join(tmp, "R.bin"))
        o = os.path.join(tmp, "k.tsv")
        r = subprocess.run([RSCRIPT, K_SCRIPT, tmp, str(N[trait]), o], capture_output=True, text=True)
        if r.returncode != 0:
            return "R failed: " + " ".join(l for l in r.stderr.splitlines() if l.startswith("Error"))[:300]
        s = float(open(o).readline().split("=")[1])
        k = pd.read_csv(o, sep="\t", comment="#")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    lead = int(np.argmax(np.abs(z)))
    r_lead = R[:, lead].astype(float)
    nlogp = dentist_s(z, r_lead, lead)
    slal = (r_lead ** 2 > R2) & (nlogp > NLOGP)
    out = pd.DataFrame({"vkey": fit.vkey, "z": z, "z_std_diff": k.z_std_diff.to_numpy(), "logLR": k.logLR.to_numpy(),
                        "kriging_outlier": k.outlier.astype(str).str.upper().eq("TRUE").to_numpy(),
                        "r_lead": r_lead, "dentist_nlogp": nlogp, "slalom_outlier": slal})
    os.makedirs(d, exist_ok=True)
    out.to_csv(os.path.join(d, f"{locus}.tsv.gz"), sep="\t", index=False)
    row = dict(locus=locus, source=source, p=len(z), s=s, lead=fit.vkey.iloc[lead], z_lead=z[lead],
               kriging_outliers=int(out.kriging_outlier.sum()), max_abs_z_std_diff=float(np.nanmax(np.abs(out.z_std_diff))),
               slalom_outliers=int(slal.sum()), slalom_suspicious=bool(slal.any()),
               slalom_outliers_r2_095=int((slal & (r_lead ** 2 <= 0.95)).sum()))
    pd.DataFrame([row]).to_csv(summ + ".part", sep="\t", index=False)
    os.replace(summ + ".part", summ)
    return "ok"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", required=True)
    ap.add_argument("--loci", required=True)
    a = ap.parse_args()
    bad = 0
    for L in a.loci.split(","):
        st = check(a.source, L)
        print(f"{L} {a.source}: {st}", flush=True)
        bad += st not in ("ok", "skip", "no fit")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
