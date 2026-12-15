#!/usr/bin/env python3
"""LD for re-defined loci without rebuilding: cut each new locus out of the old locus that contains it.

Variant QC (panukb_loci.py prep --keep) only removes variants, so re-clumping can only shrink, split or drop loci,
and a new locus's variants normally lie inside one old locus. For each source, each new locus's R and snps rows are the old
locus's, restricted to the new master's variants for that locus, in the old R order. A new locus whose variants are not inside exactly
one old locus is listed and skipped (it would need a fresh build).

Output: NEW_LD_ROOT/ld_per_anc_{source}/{new_locus}/{R.npz,snps.tsv.gz}, as ld_io.load_ld reads them, plus
NEW_LD_ROOT/subset_{source}.tsv (new_locus, old_locus, n_old, n_new, status).

Usage: python subset_ld_loci.py OLD_LD_ROOT NEW_LD_ROOT NEW_MASTER --sources eur_panukb,eur_gnomad,eur_gctb
         [--old-loci OLD_LOCI_TXT]
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd


def parse(locus):
    c, s, e = locus.split("_")[:3]
    return c, int(s), int(e)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("old_ld_root")
    ap.add_argument("new_ld_root")
    ap.add_argument("new_master")
    ap.add_argument("--sources", required=True)
    ap.add_argument("--old-loci", help="old locus names, one per line (default: the folders of the first source)")
    a = ap.parse_args()
    m = pd.read_csv(a.new_master, sep="\t", usecols=["locus", "vkey", "bp"], dtype={"locus": str, "vkey": str})
    want = m.groupby("locus").vkey.apply(set)
    span = m.groupby("locus").bp.agg(["min", "max"])
    srcs = a.sources.split(",")
    if a.old_loci:
        old = [x.strip() for x in open(a.old_loci) if x.strip()]
    else:
        old = sorted(os.listdir(os.path.join(a.old_ld_root, f"ld_per_anc_{srcs[0]}")))
    old = pd.DataFrame([(L, *parse(L)) for L in old], columns=["locus", "chr", "start", "end"])
    match = {}
    for L in want.index:
        c = parse(L)[0]
        s, e = span.loc[L, "min"], span.loc[L, "max"]   # by its variants: a window edge may move with no variant there
        hit = old[(old.chr == c) & (old.start <= s) & (old.end >= e)]
        match[L] = hit.locus.iloc[0] if len(hit) == 1 else None
    bad = [L for L, o in match.items() if o is None]
    print(f"{len(want)} new loci; {len(want) - len(bad)} inside one old locus; {len(bad)} not: {bad[:10]}",
          file=sys.stderr)
    for src in srcs:
        rows = []
        for L, o in match.items():
            od = os.path.join(a.old_ld_root, f"ld_per_anc_{src}", o) if o else None
            nd = os.path.join(a.new_ld_root, f"ld_per_anc_{src}", L)
            if o is None or not os.path.exists(os.path.join(od, "snps.tsv.gz")):
                rows.append((L, o, 0, 0, "no old locus" if o is None else "old LD missing"))
                continue
            if os.path.exists(os.path.join(nd, "snps.tsv.gz")):
                rows.append((L, o, -1, -1, "exists"))
                continue
            s = pd.read_csv(os.path.join(od, "snps.tsv.gz"), sep="\t", dtype=str, keep_default_na=False)
            idx = np.flatnonzero(s.vkey.isin(want[L]).to_numpy())
            R = np.load(os.path.join(od, "R.npz"))["R"]
            R = R[np.ix_(idx, idx)]
            os.makedirs(nd, exist_ok=True)
            tmp = f".{os.getpid()}.tmp"                    # snps.tsv.gz lands last: marks the locus done
            np.savez_compressed(os.path.join(nd, "R" + tmp + ".npz"), R=R.astype(np.float32))
            s.iloc[idx].to_csv(os.path.join(nd, "snps" + tmp + ".tsv.gz"), sep="\t", index=False)
            os.replace(os.path.join(nd, "R" + tmp + ".npz"), os.path.join(nd, "R.npz"))
            os.replace(os.path.join(nd, "snps" + tmp + ".tsv.gz"), os.path.join(nd, "snps.tsv.gz"))
            rows.append((L, o, len(s), len(idx), "ok"))
        r = pd.DataFrame(rows, columns=["new_locus", "old_locus", "n_old", "n_new", "status"])
        os.makedirs(a.new_ld_root, exist_ok=True)
        r.to_csv(os.path.join(a.new_ld_root, f"subset_{src}.tsv"), sep="\t", index=False)
        print(f"{src}: {r.status.value_counts().to_dict()}", file=sys.stderr)


if __name__ == "__main__":
    main()
