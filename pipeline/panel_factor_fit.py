#!/usr/bin/env python3
"""Panel factors, Pan-UKB platelets: degrade the in-sample LD in one way at a time and refit SuSiE.

Everything starts from the benchmark (in-sample LD, QC v1 variants, 843 loci), so a factor's score against the benchmark
is what that property alone costs. Factors (written as pseudo-sources, so qc_ablation_pack.py and score_qc_ablation.py
read them like panels):
  cov_eur_gctb, cov_eur_gnomad, cov_eur_aou   only the variants that panel carries; LD values stay in-sample
  win1mb       LD set to 0 for pairs more than 1 Mb apart, as gnomAD stores it; all variants kept
  gctb_blocks  LD set to 0 between GCTB's LD blocks (ref_b37_1588blocks.pos); all variants kept
  self         nothing changed: must reproduce the benchmark (check only, not in the default list)
A factor that changes nothing at a locus (short locus, single block, full coverage) copies the benchmark fit.

A panel's variants are those of its QC v1 fit, FIT_QC/{panel}/manuscript, or of --variants PANEL=FILE (columns locus,
vkey) when that fit is elsewhere (AoU).

Another QC set: --bench DIR (in-sample fits), --panel-fit DIR (panel fits) and --name CONFIG. A set with the panel frequency
check has one benchmark per panel, so run it per panel, e.g. --bench FIT_ABL/gen_wgs@eur_gnomad --panel-fit FIT_ABL/gen_wgs
--name gen_wgs@eur_gnomad --factors cov_eur_gnomad,win1mb. A --variants list is then limited to the benchmark's variants.

Output: OUT/{name}/{factor}/manuscript/{locus}.tsv.gz + .fit.txt. Resumable. The default name, "all", is QC v1, as in
the scorer. The number of variants and of LD pairs set to 0 is appended to .fit.txt.

Usage: python panel_factor_fit.py --fit-qc FIT_QC --out OUT --loci-file F --blocks ref_b37_1588blocks.pos
         [--variants eur_aou=FILE] [--factors ...] [--start 1 --step 1]
Environment as bbj_fit.py: LD_ROOT, BBJ_INPUTS, RSCRIPT, TMPDIR.
"""
import argparse
import os
import shutil
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bbj_fit as bf  # noqa: E402
import ld_io  # noqa: E402
from qc_ablation_fit import INSAMPLE, paths, run_susie  # noqa: E402

FACTORS = ("cov_eur_gctb", "cov_eur_gnomad", "cov_eur_aou") + ("win1mb", "gctb_blocks")
COV = FACTORS[:3] + ("cov_eur_polyfun",)          # PolyFun covers 822 loci: ask for it by name
WINDOW = 1_000_000


def panel_variants(panel, locus, fit_qc, lists):
    if panel in lists:
        v = set(lists[panel].get(locus, ()))
    else:
        v = set(pd.read_csv(paths(fit_qc, panel, locus)[0], sep="\t", usecols=["vkey"]).vkey)
    if not v:
        raise ValueError(f"{panel}: no variants")
    return v


def cut(factor, bp, chrom, blocks):
    """Boolean matrix of pairs to set to 0."""
    if factor == "win1mb":
        return np.abs(bp[:, None] - bp[None, :]) > WINDOW
    b = blocks[blocks.Chrom == chrom].sort_values("StartBP")
    i = np.searchsorted(b.StartBP.to_numpy(), bp, side="right")     # 0 = before the first block
    return i[:, None] != i[None, :]


def fit_locus(locus, a, lists, blocks):
    t0 = time.time()
    todo = [f for f in a.factors if not os.path.exists(paths(os.path.join(a.out, a.name), f, locus)[0])]
    if not todo:
        return "skip", []
    bt, bh, _ = paths(a.bench, INSAMPLE, locus)
    bench = pd.read_csv(bt, sep="\t")
    ss = bench.set_index("vkey")[["beta", "se", "z"]]
    bp = ss.index.str.split(":").str[1].astype(int).to_numpy()
    chrom, n = int(locus.split("_")[0][3:]), bf.N[locus.rsplit("_", 1)[1]]
    R, log = None, []
    for f in todo:
        i, zero = np.arange(len(ss)), None
        if f in COV:
            v = panel_variants(f[4:], locus, a.panel_fit, lists)
            if a.name != "all" and f[4:] in lists:
                v &= set(ss.index)
            if v - set(ss.index):
                raise ValueError(f"{f}: {len(v - set(ss.index))} panel variants are not in the benchmark")
            i = np.flatnonzero(ss.index.isin(v))
        elif f != "self":
            zero = cut(f, bp, chrom, blocks)
        npair = 0 if zero is None else int(zero.sum()) // 2
        t, h, _ = paths(os.path.join(a.out, a.name), f, locus)
        os.makedirs(os.path.dirname(t), exist_ok=True)
        note = f"# factor={f} variants={len(i)}/{len(ss)} pairs_zeroed={npair}\n"
        if f != "self" and len(i) == len(ss) and npair == 0:
            open(h, "w").write(open(bh).read() + note)
            shutil.copyfile(bt, t + ".part")
            os.replace(t + ".part", t)
            log.append(f"{f} unchanged")
            continue
        if len(i) < 2:
            raise ValueError(f"{f}: {len(i)} variants")
        if R is None:
            R, snps = ld_io.load_ld(INSAMPLE, locus, bf.LD_ROOT, bf.MASTER)
            R, _ = ld_io.subset(R, snps, ss.index)
        X = R[np.ix_(i, i)] if zero is None else np.where(zero, np.float32(0), R)
        del zero
        res, head = run_susie(X, ss.iloc[i], n)
        if res is None:
            raise RuntimeError(f"{f}: {head}")
        open(h, "w").write(head + "\n" + note)
        res.to_csv(t + ".part", sep="\t", index=False, compression="gzip")
        os.replace(t + ".part", t)
        log.append(f"{f} ok p={len(i)}/{len(ss)} zeroed={npair}")
    return f"{time.time() - t0:.0f}s", log


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fit-qc", required=True)
    ap.add_argument("--bench", help="default: FIT_QC")
    ap.add_argument("--panel-fit", help="default: FIT_QC")
    ap.add_argument("--name", default="all")
    ap.add_argument("--out", required=True)
    ap.add_argument("--loci-file", required=True)
    ap.add_argument("--blocks", required=True)
    ap.add_argument("--variants", action="append", default=[], help="PANEL=FILE")
    ap.add_argument("--factors", default=",".join(FACTORS))
    ap.add_argument("--start", type=int, default=1, help="1-based first locus")
    ap.add_argument("--step", type=int, default=1, help="then every STEP-th: an array of STEP tasks covers the file")
    a = ap.parse_args()
    a.bench, a.panel_fit = a.bench or a.fit_qc, a.panel_fit or a.fit_qc
    if bf.KEEP_FILE or bf.Z_INPUT == "wgs" or os.environ.get("SUSIE_MAX_ITER"):
        sys.exit("unset KEEP_FILE, Z_INPUT and SUSIE_MAX_ITER")
    a.factors = a.factors.split(",")
    if set(a.factors) - set(FACTORS + COV + ("self",)):
        sys.exit(f"unknown factors: {sorted(set(a.factors) - set(FACTORS))}")
    lists = {k: pd.read_csv(v, sep="\t").groupby("locus").vkey.agg(list).to_dict()
             for k, v in (x.split("=", 1) for x in a.variants)}
    blocks = pd.read_csv(a.blocks, sep=r"\s+")
    loci = [x.strip() for x in open(a.loci_file) if x.strip()][a.start - 1::a.step]
    bad = 0
    for k, L in enumerate(loci, 1):
        try:
            status, log = fit_locus(L, a, lists, blocks)
        except Exception as err:            # one bad locus must not stop the rest
            status, log = f"FAILED {type(err).__name__}: {err}", []
            bad += 1
        print(f"[{k}/{len(loci)}] {L}: {status} " + "; ".join(log), flush=True)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
