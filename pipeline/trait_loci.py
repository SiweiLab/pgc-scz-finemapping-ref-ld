#!/usr/bin/env python3
"""Count and size the EUR significant loci of one Pan-UKB trait, with the platelet locus rule (panukb_loci.py).

The summary statistics are streamed from Pan-UKB's public S3 bucket and never stored: only variants with P < 1e-4 that
pass panukb_loci.py's filters (autosomal, low_confidence_EUR false, MAC >= 100, outside the extended MHC) are kept,
which is all the clumping uses. Binary traits: MAC from the case and control frequencies together.
Locus rule: index P < 5e-8, r2 < 0.1 within 3 Mb, members P < 1e-4 with r2 >= 0.1, 50 kb each side, overlaps merged.

TRAITS: tab-separated, columns filename, n_cases_EUR, n_controls_EUR (empty for quantitative traits).
Writes OUT/loci/{trait}.tsv (one row per locus), OUT/hits/{trait}.tsv.gz (the kept variants) and, last,
OUT/counts/{trait}.tsv (one row). A trait with a counts file is skipped, so failed ones are rerun by resubmitting.

Usage: python trait_loci.py TRAITS OUT --bfile-prefix DIR/1000G.EUR.QC. --plink2 plink2 --start 1 --step 924
"""
import argparse
import os
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np
import pandas as pd

import panukb_loci as pl

URL = "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/"
AWK = r'''BEGIN{FS=OFS="\t"} NR==1{for(i=1;i<=NF;i++)c[$i]=i; q=("af_EUR" in c); lc=c["low_confidence_EUR"]; p=c["neglog10_pval_EUR"];
 b=c["beta_EUR"]; s=c["se_EUR"]; if(!lc||!p||!b||!s||(!q&&!("af_cases_EUR" in c))){print "missing columns">"/dev/stderr"; exit 3}
 print "chr","pos","ref","alt","af","af_cases","beta","se","nlp"; next}
 $lc=="false" && $p!="NA" && $p+0>=4 && $1 ~ /^[0-9]+$/ {
 if(q){f=$c["af_EUR"];fc="NA"}else{fc=$c["af_cases_EUR"];f=(fc*nca+$c["af_controls_EUR"]*nco)/(nca+nco)}
 print $1,$2,$3,$4,f,fc,$b,$s,$p} END{print NR-1 > nfile}'''


def stream(url, nca, nco, out, nfile):
    cmd = (f"curl -sSf --connect-timeout 30 --speed-limit 10000 --speed-time 120 '{url}' | gzip -dc | "
           f"gawk -v nca={nca:.0f} -v nco={nco:.0f} -v nfile={nfile} \"$AWK\" > {out}")
    r = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], env=dict(os.environ, AWK=AWK, LC_ALL="C"),
                       capture_output=True, text=True)
    return None if r.returncode == 0 else r.stderr.strip()[-300:] or f"exit {r.returncode}"


def write_clump_input(d, bfile_prefix, out):
    """As panukb_loci.prep, reading only the 1000G variants at the kept positions."""
    n = 0
    for c in range(1, 23):
        o, s = os.path.join(out, "clump", str(c)), d[d.chr == c]
        if not (s.nlp > -np.log10(5e-8)).any():
            open(o + ".none", "w").close()
            continue
        b = pd.read_csv(f"{bfile_prefix}{c}.bim", sep="\t", header=None, names=["chr", "id", "cm", "pos", "a1", "a2"],
                        dtype={"a1": str, "a2": str})
        b = b[~b.id.duplicated(keep=False) & b.pos.isin(s.pos)]
        b = b.assign(k=[f"{p}:{min(x, y)}:{max(x, y)}" for p, x, y in zip(b.pos, b.a1, b.a2)]).drop_duplicates("k", keep=False)
        k = [f"{p}:{min(x, y)}:{max(x, y)}" for p, x, y in zip(s.pos, s.ref, s.alt)]
        s = s.assign(k=k).drop_duplicates("k", keep=False).merge(b[["k", "id"]], on="k")
        n += len(s)
        if not (s.nlp > -np.log10(5e-8)).any():
            open(o + ".none", "w").close()
            continue
        pd.DataFrame({"ID": s.id, "P": s.nlp}).to_csv(o + ".p", sep="\t", index=False)
    return n


def one(r, a):
    t0, name = time.time(), r.filename.replace(".tsv.bgz", "")
    done = os.path.join(a.out, "counts", name + ".tsv")
    if os.path.exists(done):
        return "skip"
    nca, nco = float(r.n_cases_EUR), 0.0 if pd.isna(r.n_controls_EUR) else float(r.n_controls_EUR)
    tmp = tempfile.mkdtemp(prefix="tl_", dir=os.environ.get("TMPDIR"))
    try:
        hits, nfile = os.path.join(tmp, "hits.tsv"), os.path.join(tmp, "n")
        for i in range(3):
            err = stream(URL + r.filename, nca, nco, hits, nfile)
            if err is None:
                break
            print(f"{name}: attempt {i + 1}: {err}", file=sys.stderr)
            time.sleep(30)
        else:
            raise RuntimeError(err)
        d = pd.read_csv(hits, sep="\t", dtype={"ref": str, "alt": str}, keep_default_na=False, na_values=["NA"])
        nrow = int(open(nfile).read())
        d = d[d.chr.between(1, 22) & d.beta.notna() & (d.se > 0)
              & (2 * np.minimum(d.af, 1 - d.af) * (nca + nco) >= 100)
              & ~((d.chr == 6) & d.pos.between(*pl.MHC))]
        os.makedirs(os.path.join(tmp, "clump"))
        matched = write_clump_input(d, a.bfile_prefix, tmp)
        pl.clump(argparse.Namespace(out=tmp, bfile_prefix=a.bfile_prefix, plink2=a.plink2, threads=a.threads))
        ncl, L = pl.merge_clumps(argparse.Namespace(out=tmp, bfile_prefix=a.bfile_prefix, trait=name))
        if len(L):
            L.to_csv(os.path.join(a.out, "loci", name + ".tsv"), sep="\t", index=False)
        d.to_csv(os.path.join(a.out, "hits", name + ".tsv.gz"), sep="\t", index=False)
        w = L.width_kb if len(L) else pd.Series(dtype=float)
        pd.DataFrame([dict(filename=r.filename, n_cases=nca, n_controls=nco, rows=nrow, hits=len(d),
                           gws_variants=int((d.nlp > -np.log10(5e-8)).sum()), matched_1kg=matched, clumps=ncl, loci=len(L),
                           width_median_kb=w.median(), width_q25_kb=w.quantile(.25), width_q75_kb=w.quantile(.75),
                           width_max_kb=w.max(), loci_over_1mb=int((w > 1000).sum()))]).to_csv(done + ".part", sep="\t", index=False)
        os.replace(done + ".part", done)
        return f"{len(L)} loci, {nrow:,} rows, {time.time() - t0:.0f}s"
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("traits")
    ap.add_argument("out")
    ap.add_argument("--bfile-prefix", required=True)
    ap.add_argument("--plink2", default="plink2")
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--only")
    ap.add_argument("--start", type=int, default=1)
    ap.add_argument("--step", type=int, default=1)
    a = ap.parse_args()
    for x in ("loci", "hits", "counts"):
        os.makedirs(os.path.join(a.out, x), exist_ok=True)
    t = pd.read_csv(a.traits, sep="\t")
    t = t[t.filename == a.only] if a.only else t.iloc[a.start - 1::a.step]
    bad = 0
    for r in t.itertuples():
        try:
            print(r.filename, one(r, a), flush=True)
        except Exception as e:                      # one bad trait must not stop the rest
            print(r.filename, f"FAILED {type(e).__name__}: {e}", flush=True)
            bad += 1
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
