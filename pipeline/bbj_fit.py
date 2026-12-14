#!/usr/bin/env python3
"""BBJ second example: fit SuSiE on BBJ summary statistics with a reference EAS LD panel.

For each locus (from bbj_master.py) and LD source (eas_panukb, eas_gnomad, later eas_aou):
  - the BBJ variants the panel carries, with beta and se from the released SuSiE table (signed to allele2,
    which the master uses as ref_a1, so ld_io.load_ld returns R on the same scale);
  - susieR 0.14.2 with Kanai et al. 2021's settings (methods/run_susie_bbj.R), mode kanai and/or erv_false;
  - s = susieR::estimate_s_rss (susier_s.py, exact port), with the same n.
Writes OUT/{source}/{mode}/{locus}.tsv.gz: vkey, beta, se, z, pip, cs, cs_min_abs_corr; and OUT/{source}/s.tsv.
Resumable: a locus whose output exists is skipped.

Usage: python bbj_fit.py --source eas_panukb [--modes kanai,erv_false] [--loci L1,L2] [--jobs 4]
Environment: COHORT (BBJ; UKBB for the UKBB example, inputs from ukbb_prepare.py), LD_ROOT (default ~/work/bbj/ld), BBJ_DIR (~/work/bbj/finemap), BBJ_INPUTS (~/work/bbj/inputs),
             BBJ_OUT (~/work/bbj/fit), RSCRIPT (Rscript)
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
LD_ROOT = os.environ.get("LD_ROOT", H("~/work/bbj/ld"))
BBJ_DIR = os.environ.get("BBJ_DIR", H("~/work/bbj/finemap"))
INPUTS = os.environ.get("BBJ_INPUTS", H("~/work/bbj/inputs"))
OUT = os.environ.get("BBJ_OUT", H("~/work/bbj/fit"))
RSCRIPT = os.environ.get("RSCRIPT", "Rscript")
# Z_INPUT=hybrid (UKBB only): Kanai's own z where his release has it (CS or PIP > 0.001 variants), elsewhere the
# Neale z times the BOLT-LMM gain (least-squares slope of Kanai's z on Neale's over the released variants); beta =
# z * Neale se. Write such fits to their own BBJ_OUT.
Z_INPUT = os.environ.get("Z_INPUT", "neale")
# Z_INPUT=wgs (PANUKB): z from the UK Biobank WGS GWAS (WGS_Z table), beta = z * Pan-UKB se; set N_GWAS to its N.
WGS_Z = os.environ.get("WGS_Z")
KEEP_FILE = os.environ.get("KEEP_FILE")           # optional: one vkey per line; all other variants are dropped
COHORT = os.environ.get("COHORT", "BBJ")
R_SCRIPT = os.path.join(HERE, "methods", "run_susie_bbj.R")
MASTER = os.path.join(INPUTS, f"master_{COHORT.lower()}.tsv.gz")
LOCI_FILE = os.path.join(INPUTS, f"loci_{COHORT.lower()}.txt")

# GWAS N: the N column of each BBJ GWAS file (hum0197.v3, NHA000162); platelets (BOLT-LMM, no N column):
# median of 1 / (2 p (1-p) SE^2) over common variants at the start of the file.
# UKBB: Neale lab round 2 n_complete_samples, median over the trait's variants (ukbb_prepare.py prints it).
N = {"BBJ": {"Asthma": 175948, "COPD": 166670, "Glaucoma": 177351, "IPF": 178020, "IS": 174686,
             "T2D": 177415, "Plt": 167295},
     "UKBB": {"Plt": 350474},
     # PANUKB: Pan-UKB phenotype manifest n_cases_EUR (continuous-30080-both_sexes-irnt)
     "PANUKB": {"Plt": 407992},
     # FINNGEN: R13 manifest num_cases + num_controls
     "FINNGEN": {"T2D": 89727 + 396292}}[COHORT]
if os.environ.get("N_GWAS"):                      # e.g. 442098 for the UK Biobank WGS platelet GWAS
    N = {t: int(os.environ["N_GWAS"]) for t in N}

_ss_cache = {}


def bbj_ss(trait, region):
    if trait not in _ss_cache:
        f = os.path.join(BBJ_DIR, f"{COHORT}.{trait}.Kanai2021.SuSiE.tsv.gz")
        s = pd.read_csv(f, sep="\t", dtype={"chromosome": str},
                        usecols=lambda c: c in ("chromosome", "position", "allele1", "allele2", "region",
                                                "beta_marginal", "se_marginal", "z_kanai"))
        if Z_INPUT == "hybrid":
            if "z_kanai" not in s:
                sys.exit("Z_INPUT=hybrid needs the z_kanai column (ukbb_prepare.py)")
            zn = s["beta_marginal"] / s["se_marginal"]
            ok = s["z_kanai"].notna()
            gain = float(np.sum(s.z_kanai[ok] * zn[ok]) / np.sum(zn[ok] ** 2))
            z = np.where(ok, s["z_kanai"], gain * zn)
            s["beta_marginal"] = z * s["se_marginal"]
            print(f"{trait}: hybrid z, {int(ok.sum())} of {len(s)} rows Kanai's own, gain {gain:.4f}", file=sys.stderr)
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
    ap.add_argument("--source", required=True, choices=["eas_panukb", "eas_gnomad", "eas_aou", "eur_panukb", "eur_gnomad", "eur_aou", "fin_gnomad", "eur_gctb"])
    ap.add_argument("--modes", default="kanai,erv_false")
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
