#!/usr/bin/env python3
"""Pan-UKB in-sample benchmark: define loci with the PGC3 rule (Trubetskoy et al. 2022, Methods) and write the
per-trait tables bbj_master.py / bbj_fit.py read (COHORT=PANUKB).

PGC3 rule: LD-independent index SNPs (p < 5e-8, r2 < 0.1 within 3 Mb); a clump runs from the leftmost to the
rightmost variant in LD (r2 >= 0.1) with its index; 50 kb is added on each side and overlapping clumps are merged.
The paper gives no p threshold for clump members: we use p < 1e-4 (PLINK/Ricopili's usual --clump-p2). LD for
clumping: 1000 Genomes Phase 3 EUR (LDSC's 1000G.EUR.QC.{chr} PLINK files), so only variants in that reference
can be an index or a clump member; the loci then take every Pan-UKB variant inside them.

Variants: Pan-UKB EUR, autosomal, low_confidence_EUR false, MAC >= --min-mac (2 * MAF * N), outside the extended
MHC (chr6:25-35 Mb, GRCh37), beta and se present.

Steps (one call each):
  prep    SUMSTATS -> OUT/clump/{chr}.p (ID P, IDs from the 1000G bim, matched on position and alleles) and
          OUT/variants.pkl (all kept variants)
  clump   plink2 --clump per chromosome -> OUT/clump/{chr}.clumps
  loci    clumps -> OUT/loci.tsv (one row per locus), OUT/PANUKB.{trait}.Kanai2021.SuSiE.tsv.gz (beta_marginal,
          se_marginal; pip 0 and cs_id -1 as placeholders: the benchmark is the in-sample fit, not a release)
Usage:
  python panukb_loci.py prep  SUMSTATS OUT --bfile-prefix DIR/1000G.EUR.QC. --n 407992 [--keep VKEYS]
  python panukb_loci.py clump OUT --bfile-prefix DIR/1000G.EUR.QC. --plink2 plink2
  python panukb_loci.py loci  OUT --trait Plt
"""
import argparse
import os
import subprocess
import sys

import numpy as np
import pandas as pd

MHC = (25_000_000, 35_000_000)


def prep(a):
    d = pd.read_csv(a.sumstats, sep="\t", compression="gzip", dtype={"chr": str}, na_values=["NA"],
                    usecols=["chr", "pos", "ref", "alt", "af_EUR", "beta_EUR", "se_EUR", "neglog10_pval_EUR",
                             "low_confidence_EUR"])
    n0 = len(d)
    d = d[d.chr.isin([str(i) for i in range(1, 23)]) & (d.low_confidence_EUR == False)  # noqa: E712
          & d.beta_EUR.notna() & (d.se_EUR > 0) & d.neglog10_pval_EUR.notna()]
    d = d[2 * np.minimum(d.af_EUR, 1 - d.af_EUR) * a.n >= a.min_mac]
    d = d[~((d.chr == "6") & d.pos.between(*MHC))]
    print(f"{n0:,} rows -> {len(d):,} kept (autosomal, high confidence, MAC >= {a.min_mac:g}, outside the MHC)",
          file=sys.stderr)
    if a.keep:
        # variant QC (e.g. qc_keep_v2_vkeys.txt): only listed variants can be an index, a clump member or a locus row
        keep = set(pd.read_csv(a.keep, header=None, dtype=str)[0])
        lo, hi = np.minimum(d.ref, d.alt), np.maximum(d.ref, d.alt)
        d = d[(d.chr + ":" + d.pos.astype(str) + ":" + lo + ":" + hi).isin(keep)]
        print(f"--keep {a.keep}: {len(keep):,} listed, {len(d):,} variants left", file=sys.stderr)
    os.makedirs(os.path.join(a.out, "clump"), exist_ok=True)
    d[["chr", "pos", "ref", "alt", "beta_EUR", "se_EUR", "neglog10_pval_EUR"]].to_pickle(
        os.path.join(a.out, "variants.pkl"))
    nmatch = 0
    for c in range(1, 23):
        b = pd.read_csv(f"{a.bfile_prefix}{c}.bim", sep=r"\s+", header=None, names=["chr", "id", "cm", "pos", "a1", "a2"],
                        dtype={"chr": str, "a1": str, "a2": str})
        b["k"] = [f"{p}:{min(x, y)}:{max(x, y)}" for p, x, y in zip(b.pos, b.a1, b.a2)]
        b = b.drop_duplicates("k", keep=False).drop_duplicates("id", keep=False)
        s = d[d.chr == str(c)]
        k = [f"{p}:{min(x, y)}:{max(x, y)}" for p, x, y in zip(s.pos, s.ref, s.alt)]
        s = s.assign(k=k).drop_duplicates("k", keep=False).merge(b[["k", "id"]], on="k")
        # -log10 p, read by plink2 with --clump-log10 input-only: no underflow, so no ties among the strongest
        pd.DataFrame({"ID": s.id, "P": s.neglog10_pval_EUR}).to_csv(os.path.join(a.out, "clump", f"{c}.p"), sep="\t", index=False)
        nmatch += len(s)
    print(f"{nmatch:,} variants matched to the 1000G EUR reference", file=sys.stderr)


def clump(a):
    for c in range(1, 23):
        o = os.path.join(a.out, "clump", str(c))
        if os.path.exists(o + ".clumps") or os.path.exists(o + ".none"):
            continue
        r = subprocess.run([a.plink2, "--bfile", f"{a.bfile_prefix}{c}", "--clump", "cols=chrom,pos,total,bounds,sp2",
                            o + ".p", "--clump-log10", "input-only", "--clump-log10-p1", str(-np.log10(5e-8)),
                            "--clump-log10-p2", "4", "--clump-r2", "0.1", "--clump-kb", "3000",
                            "--out", o, "--threads", str(a.threads)], capture_output=True, text=True)
        if r.returncode != 0 and "No significant" in (r.stdout + r.stderr):
            open(o + ".none", "w").close()
        elif r.returncode != 0:
            sys.exit(f"chr{c}: plink2 failed\n{r.stdout[-2000:]}\n{r.stderr[-2000:]}")
        print(f"chr{c}: done", file=sys.stderr)


def merge_clumps(a):
    """Clumps of all chromosomes -> (number of clumps, one row per merged locus)."""
    rows = []
    for c in range(1, 23):
        f = os.path.join(a.out, "clump", f"{c}.clumps")
        if not os.path.exists(f):
            continue
        b = pd.read_csv(f"{a.bfile_prefix}{c}.bim", sep=r"\s+", header=None, usecols=[1, 3], names=["id", "pos"])
        pos = b.drop_duplicates("id", keep=False).set_index("id").pos
        k = pd.read_csv(f, sep="\t").rename(columns={"#CHROM": "CHROM"})
        for _, r in k.iterrows():
            mem = [] if pd.isna(r.get("SP2")) or r.get("SP2") == "." else str(r["SP2"]).split(",")
            mem = [m.split("(")[0] for m in mem]          # plink2 may append "(allele)" to each ID
            p = [r["POS"]] + [pos[m] for m in mem if m in pos.index]
            rows.append(dict(chr=c, index=r["ID"], index_pos=r["POS"], P=r["P"], lo=min(p), hi=max(p),
                             n_members=len(mem)))
    if not rows:
        return 0, pd.DataFrame()
    cl = pd.DataFrame(rows)
    cl["start"] = (cl.lo - 50_000).clip(lower=1)
    cl["end"] = cl.hi + 50_000
    out = []
    for c, g in cl.sort_values(["chr", "start"]).groupby("chr", sort=False):
        cur = None
        for _, r in g.iterrows():
            if cur and r.start <= cur["end"]:
                cur["end"] = max(cur["end"], r.end)
                cur["n_index"] += 1
                if r.P < cur["P"]:
                    cur.update(lead=r["index"], P=r.P)
            else:
                if cur:
                    out.append(cur)
                cur = dict(chr=c, start=int(r.start), end=int(r.end), n_index=1, lead=r["index"], P=r.P)
        out.append(cur)
    L = pd.DataFrame(out)
    L["locus"] = [f"chr{c}_{s}_{e}_{a.trait}" for c, s, e in zip(L.chr, L.start, L.end)]
    L["width_kb"] = ((L.end - L.start) / 1e3).round(1)
    return len(cl), L


def loci(a):
    ncl, L = merge_clumps(a)
    v = pd.read_pickle(os.path.join(a.out, "variants.pkl"))
    tab = []
    for r in L.itertuples():
        s = v[(v.chr == str(r.chr)) & v.pos.between(r.start, r.end)]
        tab.append(pd.DataFrame({"chromosome": s.chr, "position": s.pos, "allele1": s.ref, "allele2": s.alt,
                                 "rsid": s.chr + ":" + s.pos.astype(str) + ":" + s.ref + ":" + s.alt,
                                 "region": f"{r.chr}:{r.start}-{r.end}", "beta_marginal": s.beta_EUR,
                                 "se_marginal": s.se_EUR, "pip": 0.0, "cs_id": -1}))
    t = pd.concat(tab)
    L["n_variants"] = L.locus.map(t.assign(locus="chr" + t.region.str.replace(":", "_").str.replace("-", "_")
                                           + f"_{a.trait}").groupby("locus").size())
    L.to_csv(os.path.join(a.out, "loci.tsv"), sep="\t", index=False)
    t.to_csv(os.path.join(a.out, f"PANUKB.{a.trait}.Kanai2021.SuSiE.tsv.gz"), sep="\t", index=False)
    print(f"{ncl} clumps -> {len(L)} loci; width kb median {L.width_kb.median():.0f}, max {L.width_kb.max():.0f}; "
          f"variants per locus median {L.n_variants.median():.0f}, max {L.n_variants.max():.0f}; {len(t):,} rows",
          file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="step", required=True)
    p = sp.add_parser("prep")
    p.add_argument("sumstats")
    p.add_argument("out")
    p.add_argument("--bfile-prefix", required=True)
    p.add_argument("--n", type=float, required=True)
    p.add_argument("--min-mac", type=float, default=100)
    p.add_argument("--keep", help="file of vkeys (chr:pos:A:B, alleles sorted), one per line: keep only these")
    p = sp.add_parser("clump")
    p.add_argument("out")
    p.add_argument("--bfile-prefix", required=True)
    p.add_argument("--plink2", default="plink2")
    p.add_argument("--threads", type=int, default=4)
    p = sp.add_parser("loci")
    p.add_argument("out")
    p.add_argument("--bfile-prefix", required=True)
    p.add_argument("--trait", default="Plt")
    a = ap.parse_args()
    {"prep": prep, "clump": clump, "loci": loci}[a.step](a)


if __name__ == "__main__":
    main()
