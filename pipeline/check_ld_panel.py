#!/usr/bin/env python3
"""Check one LD panel's allele coding against another panel of the same ancestry, through ld_io.

Both are loaded signed to the master's ref_a1, so on shared non-palindromic variants they should agree in sign. Two
numbers: sign agreement over the pairs with |r| > --min-r in both panels, and the correlation of r over the pairs above
it in either. Pairs stored as exactly 0 (gnomAD beyond 1 Mb, GCTB across blocks) are absent, not evidence, and are left
out. A panel coded on the wrong allele fails at once; a single miscoded variant shows up in `flipped`, the variants
that disagree in sign on most of their pairs.

  LD_ROOT=... python check_ld_panel.py eur_panukb eur_gctb [--loci L1,L2 | --loci-file F] [--out F.csv]
Exits 1 if sign agreement < --min-agree, or r < --min-corr, pooled over the loci.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ld_io  # noqa: E402


def one(panel, ref, locus, min_r):
    (Ra, a), (Rb, b) = ld_io.load_ld(panel, locus), ld_io.load_ld(ref, locus)
    v = [k for k in a.index if k in b.index and not a.at[k, "palindromic"]]
    A, B = ld_io.subset(Ra, a, v)[0], ld_io.subset(Rb, b, v)[0]
    big = (np.abs(A) > min_r, np.abs(B) > min_r)
    off = ~np.eye(len(v), dtype=bool)
    either, both = (big[0] | big[1]) & (A != 0) & (B != 0) & off, big[0] & big[1] & off
    same = (np.sign(A) == np.sign(B)) & both
    n = both.sum(1)
    flipped = [k for k, t, s in zip(v, n, same.sum(1)) if t >= 5 and s < 0.5 * t]
    iu, n2, s2 = np.triu(either), both.sum() / 2, same.sum() / 2
    x, y = A[iu].astype(float), B[iu].astype(float)
    return (dict(locus=locus, panel=panel, ref=ref, n_panel=len(a), n_ref=len(b), n_shared=len(v), n_pairs=len(x),
                 nonfinite=int((~np.isfinite(Ra)).sum()),
                 sign_agree=float(s2 / n2) if n2 else np.nan,
                 corr=float(np.corrcoef(x, y)[0, 1]) if len(x) > 2 else np.nan,
                 n_flipped=len(flipped), flipped=";".join(flipped)),
            # sums for the pooled correlation
            np.array([n2, s2, len(x), x.sum(), y.sum(), (x * x).sum(), (y * y).sum(), (x * y).sum()], float))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("panel")
    ap.add_argument("ref")
    ap.add_argument("--loci")
    ap.add_argument("--loci-file", default=os.path.join(HERE, "..", "inputs", "loci_250.txt"))
    ap.add_argument("--min-r", type=float, default=0.3)
    ap.add_argument("--min-agree", type=float, default=0.99)
    ap.add_argument("--min-corr", type=float, default=0.9)
    ap.add_argument("--out")
    a = ap.parse_args()
    loci = a.loci.split(",") if a.loci else [x.strip() for x in open(a.loci_file) if x.strip()]
    rows, S = [], np.zeros(8)
    for L in loci:
        r, s = one(a.panel, a.ref, L, a.min_r)
        rows.append(r)
        S += s
    t = pd.DataFrame(rows)
    if a.out:
        t.to_csv(a.out, index=False)
    n2, s2, n, x, y, xx, yy, xy = S
    agree = s2 / n2
    corr = (xy - x * y / n) / np.sqrt((xx - x * x / n) * (yy - y * y / n))
    print(f"{a.panel} vs {a.ref}: {len(loci)} loci, {int(n):,} pairs, sign agreement {agree:.4f}, r {corr:.4f}, "
          f"lowest locus {t.sign_agree.min():.4f}, flipped variants {t.n_flipped.sum()}, non-finite {t.nonfinite.sum()}")
    # written so that NaN fails
    if not (agree >= a.min_agree and corr >= a.min_corr and t.nonfinite.sum() == 0):
        sys.exit(f"FAIL: {a.panel} does not match {a.ref}")


if __name__ == "__main__":
    main()
