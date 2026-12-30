#!/usr/bin/env python3
"""Pan-UKB platelet example: fit SuSiE on Pan-UKB EUR summary statistics with a reference LD panel.

For each locus (from bbj_master.py --cohort PANUKB) and LD source (eur_panukb = in-sample benchmark, eur_gnomad,
eur_gctb, eur_aou):
  - the GWAS variants the panel carries, with beta and se from the PANUKB.{trait}.Kanai2021.SuSiE.tsv.gz table
    (signed to allele2, which the master uses as ref_a1, so ld_io.load_ld returns R on the same scale);
  - susieR 0.14.2 via methods/run_susie_bbj.R, mode manuscript (the manuscript's SuSiE-RSS settings);
  - s = susieR::estimate_s_rss (susier_s.py, exact port), with the same n.
Writes OUT/{source}/{mode}/{locus}.tsv.gz: vkey, beta, se, z, pip, cs, cs_min_abs_corr; and OUT/{source}/s.tsv.
Resumable: a locus whose output exists is skipped.

Usage: python bbj_fit.py --source eur_gnomad [--modes manuscript] [--loci L1,L2] [--jobs 4]
Environment: COHORT (PANUKB), LD_ROOT, BBJ_DIR (GWAS table), BBJ_INPUTS (master, loci), BBJ_OUT, RSCRIPT;
             KEEP_FILE, Z_INPUT=wgs with WGS_Z, N_GWAS (see below)
"""
import argparse
import glob
import os
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ld_io  # noqa: E402
from susier_s import estimate_s_rss  # noqa: E402

H = os.path.expanduser
LD_ROOT = os.environ.get("LD_ROOT", H("~/work/panukb_plt/ld"))
BBJ_DIR = os.environ.get("BBJ_DIR", H("~/work/panukb_plt/finemap"))
INPUTS = os.environ.get("BBJ_INPUTS", H("~/work/panukb_plt/inputs"))
OUT = os.environ.get("BBJ_OUT", H("~/work/panukb_plt/fit"))
RSCRIPT = os.environ.get("RSCRIPT", "Rscript")
# Z_INPUT=wgs (PANUKB): z from the UK Biobank WGS GWAS (WGS_Z table), beta = z * Pan-UKB se; set N_GWAS to its N.
Z_INPUT = os.environ.get("Z_INPUT", "panukb")  # anything but "wgs" uses the Pan-UKB z
WGS_Z = os.environ.get("WGS_Z")
KEEP_FILE = os.environ.get("KEEP_FILE")           # optional: one vkey per line; all other variants are dropped
COHORT = os.environ.get("COHORT", "PANUKB")
R_SCRIPT = os.path.join(HERE, "methods", "run_susie_bbj.R")
MASTER = os.path.join(INPUTS, f"master_{COHORT.lower()}.tsv.gz")
LOCI_FILE = os.path.join(INPUTS, f"loci_{COHORT.lower()}.txt")

# GWAS N. PANUKB: Pan-UKB phenotype manifest n_cases_EUR (continuous-30080-both_sexes-irnt)
N = {"PANUKB": {"Plt": 407992}}[COHORT]
if os.environ.get("N_GWAS"):                      # e.g. 442098 for the UK Biobank WGS platelet GWAS
    N = {t: int(os.environ["N_GWAS"]) for t in N}

_ss_cache = {}


def bbj_ss(trait, region):
    if trait not in _ss_cache:
        f = os.path.join(BBJ_DIR, f"{COHORT}.{trait}.Kanai2021.SuSiE.tsv.gz")
        s = pd.read_csv(f, sep="\t", dtype={"chromosome": str},
                        usecols=["chromosome", "position", "allele1", "allele2", "region", "beta_marginal",
                                 "se_marginal"])
        s["vkey"] = ld_io.make_vkey(s["chromosome"], s["position"], s["allele1"], s["allele2"])
        if KEEP_FILE:                             # variant QC: fit only the listed vkeys
            keep = set(pd.read_csv(KEEP_FILE, header=None, names=["vkey"]).vkey)
            s = s[s.vkey.isin(keep)]
            print(f"{trait}: KEEP_FILE keeps {len(s)} rows", file=sys.stderr)
        if Z_INPUT == "wgs":
            # WGS_Z: vkey, z_panukb, z_wgs on one allele (panukb_wgs_compare.py). The summary statistics' own z
            # equals +-z_panukb, which gives the sign that puts z_wgs on this file's allele.
            w = pd.read_csv(WGS_Z, sep="\t").drop_duplicates("vkey").set_index("vkey")
            s = s[s.vkey.isin(w.index)].copy()
            zs = (s["beta_marginal"] / s["se_marginal"]).to_numpy()
            zp, zw = w.loc[s.vkey, "z_panukb"].to_numpy(), w.loc[s.vkey, "z_wgs"].to_numpy()
            ok = np.abs(zp) > 0.5                 # sign is only reliable away from 0; check agreement there
            rel = np.abs(np.abs(zs[ok]) - np.abs(zp[ok])) / np.abs(zp[ok])
            if np.median(rel) > 0.02:
                sys.exit(f"Z_INPUT=wgs: |z| of the summary statistics and z_panukb disagree (median rel {np.median(rel):.3f})")
            sign = np.where(zs * zp >= 0, 1.0, -1.0)
            s["beta_marginal"] = sign * zw * s["se_marginal"]
            print(f"{trait}: WGS z for {len(s)} rows; |z| agreement median rel {np.median(rel):.4f}", file=sys.stderr)
        _ss_cache.clear()                       # one trait at a time is enough when loci are grouped
        _ss_cache[trait] = s
    s = _ss_cache[trait]
    return s[s["region"] == region].drop_duplicates("vkey", keep=False).set_index("vkey")


def fit_locus(source, locus, modes):
    trait = locus.rsplit("_", 1)[1]
    chrom, start, end = locus.split("_")[:3]
    region = f"{chrom.replace('chr', '')}:{start}-{end}"
    outs = {m: os.path.join(OUT, source, m, f"{locus}.tsv.gz") for m in modes}
    failed = {m: outs[m].replace(".tsv.gz", ".failed.txt") for m in modes}
    # a mode that failed for a reason inherent to the data (recorded below) is not retried
    todo = [m for m in modes if not os.path.exists(outs[m]) and not os.path.exists(failed[m])]
    if not todo:
        return locus, "skip", None, 0
    t0 = time.time()
    try:
        R, snps = ld_io.load_ld(source, locus, LD_ROOT, MASTER)
    except FileNotFoundError:
        return locus, "no_ld", None, 0
    ss = bbj_ss(trait, region)
    keep = snps.index.isin(ss.index)
    R, snps = R[np.ix_(keep, keep)], snps[keep]
    ss = ss.loc[snps.index]
    p = len(ss)
    if p < 2:
        return locus, "too_few", None, p
    z = (ss["beta_marginal"] / ss["se_marginal"]).to_numpy()
    s_val = estimate_s_rss(z, R, N[trait])
    tmp = tempfile.mkdtemp(prefix="bbj_", dir=os.environ.get("TMPDIR"))
    try:
        pd.DataFrame({"beta": ss["beta_marginal"].to_numpy(), "se": ss["se_marginal"].to_numpy()}).to_csv(
            os.path.join(tmp, "ss.tsv"), sep="\t", index=False)
        R.astype("<f4").tofile(os.path.join(tmp, "R.bin"))
        errors = []
        for m in todo:
            o = os.path.join(tmp, f"{m}.tsv")
            r = subprocess.run([RSCRIPT, R_SCRIPT, tmp, str(N[trait]), m, o], capture_output=True, text=True)
            if r.returncode != 0:
                err = " ".join(l for l in r.stderr.splitlines() if l.startswith("Error") or "failed" in l)[:300]
                err = err or r.stderr.strip()[-300:]
                if "residual variance failed" in err:     # susieR: estimated residual variance negative
                    os.makedirs(os.path.dirname(failed[m]), exist_ok=True)
                    with open(failed[m], "w") as fh:
                        fh.write(f"{err}\np={p} s={s_val}\n")
                errors.append(f"R failed ({m}): {err}")
                continue
            head = open(o).readline().strip("# \n")
            res = pd.read_csv(o, sep="\t", comment="#")
            if len(res) != p:
                return locus, f"R returned {len(res)} rows for {p}", s_val, p
            res.insert(0, "vkey", ss.index)
            res.insert(1, "beta", ss["beta_marginal"].to_numpy())
            res.insert(2, "se", ss["se_marginal"].to_numpy())
            res.insert(3, "z", z)
            os.makedirs(os.path.dirname(outs[m]), exist_ok=True)
            part = outs[m] + ".part.gz"
            with open(part.replace(".gz", ".hdr"), "w") as fh:
                fh.write(head + "\n")
            res.to_csv(part, sep="\t", index=False)
            os.replace(part.replace(".gz", ".hdr"), outs[m].replace(".tsv.gz", ".fit.txt"))
            os.replace(part, outs[m])
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    if errors:
        return locus, "; ".join(errors), s_val, p
    return locus, f"ok {time.time() - t0:.0f}s", s_val, p


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", required=True, choices=["eur_panukb", "eur_gnomad", "eur_aou", "eur_gctb", "eur_polyfun"])
    ap.add_argument("--modes", default="manuscript")
    ap.add_argument("--loci")
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--s-file", help="where to write s (default OUT/{source}/s.tsv); one per task on a cluster")
    a = ap.parse_args()
    modes = a.modes.split(",")
    loci = a.loci.split(",") if a.loci else [x.strip() for x in open(LOCI_FILE) if x.strip()]
    loci = sorted(loci, key=lambda L: (L.rsplit("_", 1)[1], L))   # group by trait: one SuSiE table in memory
    s_path = a.s_file or os.path.join(OUT, a.source, "s.tsv")
    os.makedirs(os.path.dirname(s_path), exist_ok=True)
    s_rows = pd.read_csv(s_path, sep="\t") if os.path.exists(s_path) else pd.DataFrame(columns=["locus", "s", "p"])
    bad = []
    with ProcessPoolExecutor(a.jobs) as ex:
        futs = {ex.submit(fit_locus, a.source, L, modes): L for L in loci}
        for i, f in enumerate(as_completed(futs), 1):
            L, status, s_val, p = f.result()
            print(f"[{i}/{len(loci)}] {L}: {status} p={p} s={s_val}", flush=True)
            if s_val is not None:
                s_rows = pd.concat([s_rows[s_rows["locus"] != L], pd.DataFrame([{"locus": L, "s": s_val, "p": p}])])
                s_rows.to_csv(s_path, sep="\t", index=False)
            if not (status.startswith("ok") or status == "skip"):
                bad.append((L, status))
    for L, st in bad:
        print(f"NOT FITTED {L}: {st}", file=sys.stderr)


if __name__ == "__main__":
    main()
