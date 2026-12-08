#!/usr/bin/env python3
"""Export one SuSiEx run (one EUR + EAS LD pair), in the format of results/susiex_eur_panel/.

Reads the run with export_readers.susiex (max PIP over CSs; CSs gated on SuSiEx's own purity >= MIN_PURITY).
  python export_susiex_panels.py TAG WORK TREE OUT_DIR [--loci L1,L2] [--compare PIP_CSV]
Writes OUT_DIR/susiex_{TAG}_noambig_{pip,cs}.csv.gz. Refuses a run with a missing or unfinished locus.
--compare: also require the same variants and PIPs as an earlier export at these loci (the reproduction check).
"""
import argparse
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "pipeline"))
import export_readers as E  # noqa: E402
import run_finemap as D  # noqa: E402

TOL = 1e-4   # reproduction: PIPs are written to 6 significant figures


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in ("tag", "work", "tree", "out_dir"):
        ap.add_argument(x)
    ap.add_argument("--loci")
    ap.add_argument("--compare")
    a = ap.parse_args()
    D.WORK, D.L_OVERRIDE = os.path.expanduser(a.work), None      # export_readers.out_dir reads D.WORK
    E.UNION = os.path.join(os.path.expanduser(a.tree), "union")
    loci = a.loci.split(",") if a.loci else [x.strip() for x in open(os.path.join(HERE, "..", "inputs", "loci_250.txt")) if x.strip()]
    base = E.out_dir("SuSiEx")
    # read_tsv returns [] for an absent file, so absence has to be caught here
    miss = [l for l in loci if not all(os.path.exists(f"{base}/{l}_susiex.{e}") for e in ("snp", "cs", "summary"))]
    if miss:
        sys.exit(f"{a.tag}: {len(miss)} loci without SuSiEx output: {miss}")
    pip, cs = [], []
    for l in loci:
        rows, c, purity, _, _ = E.susiex(l, {})
        if not rows:
            sys.exit(f"{a.tag}: {l}: empty .snp")
        pip += [(l, r[0], float(r[4])) for r in rows]
        cs += [(l, k, len(v), purity[k], ";".join(v)) for k, v in c.items()]
    pip = pd.DataFrame(pip, columns=["locus", "rsid", "pip"])
    cs = pd.DataFrame(cs, columns=["locus", "cs_id", "size", "purity", "members"])
    if pip.pip.isna().any():
        sys.exit(f"{a.tag}: NaN PIPs at {sorted(pip[pip.pip.isna()].locus.unique())}")
    out = os.path.expanduser(a.out_dir)
    os.makedirs(out, exist_ok=True)
    pip.to_csv(f"{out}/susiex_{a.tag}_noambig_pip.csv.gz", index=False)
    cs.to_csv(f"{out}/susiex_{a.tag}_noambig_cs.csv.gz", index=False)
    print(f"{a.tag}: {len(loci)} loci, {len(pip):,} variants, {len(cs)} credible sets at {cs.locus.nunique()} loci")
    if a.compare:
        old = pd.read_csv(a.compare, dtype={"rsid": str})
        j = pip.merge(old[old.locus.isin(loci)], on=["locus", "rsid"], how="outer", suffixes=("", "_old"))
        d = (j.pip - j.pip_old).abs()
        print(f"reproduction: {len(j)} variants, max |dPIP| {d.max():.2g}, unmatched {d.isna().sum()}")
        if not (len(j) and d.max() <= TOL and not d.isna().any()):
            sys.exit("FAIL: this setup does not reproduce the earlier run; new runs would not be comparable with it")


if __name__ == "__main__":
    main()
