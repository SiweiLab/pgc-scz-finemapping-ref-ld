#!/usr/bin/env python3
"""PC basis for PC-adjusted AoU LD (corr_bed_aou.py --pcs). Run on the Workbench, in the Hail python.

The .bed files from build_ld_aou.py --export-bed list samples by column index of the Stage A checkpoint
(the .fam holds col_idx, not IDs). This reads the checkpoint's column keys in that order, joins AoU's
genetic-ancestry PCs (ancestry_preds.tsv, pca_features), and writes:
  OUT.npy        n x m orthonormal basis of the first --n-pcs centred PCs, rows in .fam order (ld_corr.pc_basis)
  OUT.summary.txt  n, m, how many samples had PCs, the checks below (no IDs)
Both are participant-derived: keep them on the Workbench's local disk; never copy them to git or out of the workspace.

Checks: the checkpoint has --expected-n columns, every one has PCs, and one exported .fam lists 0..n-1 in order.

  python pc_basis_aou.py --ckpt gs://.../panukb/eur_targets.mt --bed-dir gs://.../panukb/eur_bed \\
      --expected-n 267101 --n-pcs 16 --out ~/work/panukb/pcs/eur_pc16
"""
import argparse
import ast
import os
import sys

import hail as hl
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ld_corr import pc_basis  # noqa: E402

ANC = "gs://vwb-aou-datasets-controlled/v9/wgs/short_read/snpindel/aux/ancestry/ancestry_preds.tsv"

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--ckpt", required=True)
ap.add_argument("--bed-dir", required=True, help="the --export-bed dir; one .fam is checked against the column order")
ap.add_argument("--expected-n", type=int, required=True)
ap.add_argument("--n-pcs", type=int, default=16, help="first m of the 16 pca_features")
ap.add_argument("--ancestry-preds", default=ANC)
ap.add_argument("--out", required=True)
a = ap.parse_args()

hl.init(default_reference="GRCh38", tmp_dir="/tmp/pc_basis_hail", quiet=True)
mt = hl.read_matrix_table(a.ckpt)
cols = mt.cols().key_by().select("s").to_pandas()          # column order = the order export_bed indexed
n = len(cols)
assert n == a.expected_n, f"checkpoint has {n} columns, expected {a.expected_n}"

fams = sorted(f["path"] for f in hl.hadoop_ls(a.bed_dir) if f["path"].endswith(".fam"))
assert fams, f"no .fam under {a.bed_dir}"
with hl.hadoop_open(fams[0]) as fh:
    fam_idx = [int(line.split()[1]) for line in fh]
assert fam_idx == list(range(n)), f"{fams[0]} does not list column indices 0..{n - 1} in order"

with hl.hadoop_open(a.ancestry_preds) as fh:
    anc = pd.read_csv(fh, sep="\t", dtype={"research_id": str}, usecols=["research_id", "pca_features"])
pcs = anc.set_index("research_id").pca_features.map(lambda v: np.array(ast.literal_eval(v) if isinstance(v, str) else v, float))
cols["s"] = cols["s"].astype(str)
have = cols["s"].isin(pcs.index)
assert have.all(), f"{int((~have).sum())} checkpoint samples have no PCs in {a.ancestry_preds}"
P = np.stack(pcs.loc[cols["s"]].to_numpy())[:, :a.n_pcs]
assert P.shape == (n, a.n_pcs) and np.isfinite(P).all()

Q = pc_basis(P)
os.makedirs(os.path.dirname(os.path.expanduser(a.out)) or ".", exist_ok=True)
np.save(os.path.expanduser(a.out) + ".npy", Q)
dev = float(np.abs(Q.T @ Q - np.eye(Q.shape[1])).max())
with open(os.path.expanduser(a.out) + ".summary.txt", "w") as fh:
    fh.write(f"samples {n}; PCs used {a.n_pcs}; basis columns {Q.shape[1]}; max |Q'Q - I| {dev:.2e}\n"
             f".fam checked: {os.path.basename(fams[0])} lists 0..{n - 1}\n"
             f"PC sd (first {a.n_pcs}): {np.round(P.std(0), 5).tolist()}\n")
print(open(os.path.expanduser(a.out) + ".summary.txt").read())
