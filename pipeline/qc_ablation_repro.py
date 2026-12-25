#!/usr/bin/env python3
"""Do unseeded none/all fits from qc_ablation_fit.py reproduce the existing fits? Exit 1 if not.
Usage: python qc_ablation_repro.py NEW_ROOT SOURCE none=FIT_DIR all=FIT_QC_DIR   (every locus found under NEW_ROOT)
Pass: same variants in the same order, max |PIP difference| <= 1e-4, same CS membership, same converged flag."""
import glob
import os
import sys

import pandas as pd

new, src = sys.argv[1:3]
bad = n = 0
for cfg, old in (x.split("=", 1) for x in sys.argv[3:]):
    for f in sorted(glob.glob(os.path.join(new, cfg, src, "manuscript", "*.tsv.gz"))):
        g = os.path.join(old, src, "manuscript", os.path.basename(f))
        x, y = pd.read_csv(f, sep="\t"), pd.read_csv(g, sep="\t")
        c = ["converged=FALSE" in open(p.replace(".tsv.gz", ".fit.txt")).read() for p in (f, g)]
        same = x.vkey.equals(y.vkey)
        d = (x.pip - y.pip).abs().max() if same else float("nan")
        ok = same and d <= 1e-4 and (x.cs != -1).equals(y.cs != -1) and c[0] == c[1]
        n += 1
        bad += not ok
        print("PASS" if ok else "FAIL", cfg, src, os.path.basename(f)[:-7], f"p={len(x)} max|dPIP|={d:.2g}")
print(f"{n - bad} of {n} reproduced")
sys.exit(1 if bad or not n else 0)
