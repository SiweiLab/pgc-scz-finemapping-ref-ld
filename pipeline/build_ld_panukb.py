#!/usr/bin/env python3
"""Pan-UKB in-sample LD for the benchmark loci, written in the layout ld_io.py reads.

Reads the public Pan-UKB LD release (GRCh37) directly from S3 with panukb_ld.py (no Hail, no cluster):
only the 4096-row blocks a locus touches are downloaded, and only the row prefix that is needed.

For each locus: the master table's variants are matched to the Pan-UKB variant index on
(chr, position, unordered {allele1, allele2}), the sub-matrix is cut, symmetrized and rescaled to a
correlation (Pan-UKB's matrix is Xadj'Xadj/n on genotypes residualized on covariates, so its diagonal is
0.98-1.0, not 1), and written to OUT/ld_per_anc_{source}/{locus}/{R.npz,snps.tsv.gz}.

Coding allele: Pan-UKB's LD is of the alternate-allele dosage, so src_a1 = alt and src_a2 = ref. This is the
assumption to check against another panel on the same variants (e.g. eas_aou); a wrong choice flips the sign of
every pair involving a recoded variant.

Usage:
  python build_ld_panukb.py OUT_DIR --pop EAS [--flavor panukb|gnomad] [--source eas_panukb] [--loci L1,L2 | --loci-file F] [--workers N]
Resumable: a locus with R.npz already present is skipped. Exits non-zero if any locus was not built.
European gnomAD: --pop NFE --flavor gnomad --source eur_gnomad. gnomAD stores no pair more than 1 Mb apart (zeros).
Needs: numpy, pandas, lz4 (pip install lz4), curl.
"""
import argparse
import os
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ld_io  # noqa: E402
from panukb_ld import PanUKB  # noqa: E402


def build_locus(P, locus, out_root, source, master):
    d = os.path.join(out_root, f"ld_per_anc_{source}", locus)
    if os.path.exists(os.path.join(d, "R.npz")) and os.path.exists(os.path.join(d, "snps.tsv.gz")):
        return "skip", 0, 0
    m = ld_io.load_master(locus, master)
    chrom = locus.split("_")[0].replace("chr", "")
    v = P.variants(chrom, int(m["bp"].min()), int(m["bp"].max()))
    pk = pd.DataFrame({"pos": [x[0] for x in v], "ref": [x[1][0] for x in v], "alt": [x[1][1] for x in v],
                       "rsid_pan": [x[2] for x in v], "af": [x[3] for x in v], "idx": [x[4] for x in v],
                       "an": [x[5] for x in v]})
    pk = pk[pk["ref"].str.len().ge(1) & pk["alt"].str.len().ge(1)]
    pk["vkey"] = ld_io.make_vkey(pd.Series(chrom, index=pk.index), pk["pos"], pk["ref"], pk["alt"])
    pk = pk[pk["vkey"].isin(m.index)]
    dup = pk["vkey"].duplicated(keep=False)
    pk = pk[~dup].sort_values("idx")                       # ambiguous duplicates dropped, not guessed
    if pk.empty:
        return "none", 0, int(dup.sum())
    R = P.matrix(pk["idx"].to_numpy())
    dg = np.sqrt(np.diag(R))
    R = R / np.outer(dg, dg)
    mm = m.loc[pk["vkey"]]
    sign = ld_io.allele_sign(pk["alt"], pk["ref"], mm["ref_a1"], mm["ref_a2"])
    keep = sign != 0
    R, pk, mm, sign = R[np.ix_(keep, keep)], pk[keep], mm[keep], sign[keep]
    snps = pd.DataFrame({"vkey": pk["vkey"].to_numpy(), "rsid": mm["rsid"].to_numpy(),
                         "src_a1": pk["alt"].to_numpy(), "src_a2": pk["ref"].to_numpy(), "sign": sign,
                         "pos": pk["pos"].to_numpy(), "alt_af": pk["af"].to_numpy(), "panukb_idx": pk["idx"].to_numpy()})
    if pk["an"].notna().all():                              # gnomAD: AN = 2 x called samples at the variant
        snps["an"] = pk["an"].to_numpy()
    os.makedirs(d, exist_ok=True)
    tmp = f".{os.getpid()}.tmp"                          # write beside, then rename: snps.tsv.gz lands last
    np.savez_compressed(os.path.join(d, "R" + tmp + ".npz"), R=R.astype(np.float32))
    os.replace(os.path.join(d, "R" + tmp + ".npz"), os.path.join(d, "R.npz"))
    snps.to_csv(os.path.join(d, "snps" + tmp + ".tsv.gz"), sep="\t", index=False)
    os.replace(os.path.join(d, "snps" + tmp + ".tsv.gz"), os.path.join(d, "snps.tsv.gz"))
    return "ok", len(snps), int(dup.sum())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out_dir")
    ap.add_argument("--pop", default="EAS", choices=["AFR", "AMR", "CSA", "EAS", "EUR", "MID", "NFE", "FIN"],
                    help="NFE (non-Finnish European) and FIN (Finnish) are gnomAD only: gnomAD has no EUR matrix")
    ap.add_argument("--flavor", default="panukb", choices=["panukb", "gnomad"],
                    help="panukb: Pan-UKB in-sample LD; gnomad: gnomAD v2.1.1 common.adj LD")
    ap.add_argument("--source", help="output source name (default: {pop}_{flavor}, lower case)")
    ap.add_argument("--loci", help="comma-separated locus names")
    ap.add_argument("--loci-file", default=os.path.join(HERE, "..", "inputs", "loci_250.txt"))
    ap.add_argument("--master")
    ap.add_argument("--cache", default=os.path.join(os.environ.get("TMPDIR", "/tmp"), "panukb_cache"))
    ap.add_argument("--workers", type=int, default=4, help="parallel block downloads per locus")
    a = ap.parse_args()
    if (a.flavor, a.pop) in (("gnomad", "EUR"), ("panukb", "NFE"), ("panukb", "FIN")):
        sys.exit(f"no {a.pop} matrix in {a.flavor}: European is NFE in gnomAD, EUR in Pan-UKB")
    source = a.source or f"{a.pop.lower()}_{a.flavor}"
    loci = a.loci.split(",") if a.loci else [x.strip() for x in open(a.loci_file) if x.strip()]
    P = PanUKB(a.pop, a.cache, a.flavor)
    bad = []
    for i, L in enumerate(loci, 1):
        t = time.time()
        try:
            status, n, ndup = build_locus(P, L, a.out_dir, source, a.master)
        except Exception as e:  # noqa: BLE001
            status, n, ndup = f"FAILED {e!r}", 0, 0
        print(f"[{i}/{len(loci)}] {L}: {status} n={n} dup_dropped={ndup} {time.time() - t:.1f}s", flush=True)
        if status not in ("ok", "skip"):
            bad.append(L)
    if bad:
        sys.exit(f"{len(bad)} of {len(loci)} loci not built: {bad}")


if __name__ == "__main__":
    main()
