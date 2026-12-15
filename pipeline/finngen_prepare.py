#!/usr/bin/env python3
"""FinnGen third example: turn FinnGen's released in-sample fine-mapping (R13, Kanai's pipeline: 3 Mb regions, in-sample
LD, SuSiE L = 10 and FINEMAP) into the per-trait tables the BBJ scripts read (bbj_master.py, bbj_fit.py, score_bbj.py
with --cohort FINNGEN).

Input (IN_DIR): finngen_R13_{endpoint}.SUSIE.snp.bgz and finngen_R13_{endpoint}.FINEMAP.snp.bgz, from
gs://finngen-public-data-r13/finemap/full/{susie,finemap}/. Every variant of each region is listed, with the GWAS input
(beta, se; regenie, effect allele = allele2 = alt) and the in-sample result.

Output (OUT_DIR):
  FINNGEN.{trait}.Kanai2021.SuSiE.tsv.gz    chromosome, position (GRCh37), allele1, allele2, rsid, region, maf,
                                            beta_marginal, se_marginal, pip, cs_id
  FINNGEN.{trait}.Kanai2021.FINEMAP.tsv.gz  the same, with FINEMAP's prob and cs (the noise floor)
  liftover_{trait}.tsv                      counts of variants dropped by the lift
Positions are lifted GRCh38 -> GRCh37 (the build of Pan-UKB and gnomAD v2.1.1 LD), alleles complemented on a
minus-strand mapping. Dropped: unmapped, multi-mapped, off-chromosome, and two variants landing on one GRCh37 site and
allele pair. `region` keeps FinnGen's GRCh38 region string: it is a label (the locus name), not a coordinate range.
SuSiE credible sets FinnGen flags low_purity (min r^2 < 0.25, i.e. min |r| < 0.5) get cs_id -1, as in BBJ's release.

Usage: python finngen_prepare.py IN_DIR OUT_DIR --endpoint T2D [--trait T2D]
"""
import argparse
import os

import numpy as np
import pandas as pd
from pyliftover import LiftOver

COMP = str.maketrans("ACGT", "TGCA")


def lift(d, lo):
    pos, strand, why = [], [], []
    for c, p in zip(d["chromosome"], d["position"]):
        r = lo.convert_coordinate(f"chr{c}", int(p) - 1)
        if not r:
            pos.append(-1); strand.append(""); why.append("unmapped")
        elif len(r) > 1:
            pos.append(-1); strand.append(""); why.append("multi_mapped")
        elif r[0][0] != f"chr{c}":
            pos.append(-1); strand.append(""); why.append("off_chromosome")
        else:
            pos.append(r[0][1] + 1); strand.append(r[0][2]); why.append("ok")
    d = d.assign(pos37=pos, strand=strand, status=why)
    minus = d.strand == "-"
    d.loc[minus, "allele1"] = d.loc[minus, "allele1"].str.translate(COMP)
    d.loc[minus, "allele2"] = d.loc[minus, "allele2"].str.translate(COMP)
    return d


def read(path, cols):
    d = pd.read_csv(path, sep="\t", compression="gzip", usecols=cols, dtype={"chromosome": str})
    if "chromosome" in d:
        d["chromosome"] = d["chromosome"].str.replace("chr", "", regex=False)
    return d


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("in_dir")
    ap.add_argument("out_dir")
    ap.add_argument("--endpoint", required=True)
    ap.add_argument("--trait", help="trait name in the output files (default: the endpoint)")
    a = ap.parse_args()
    trait = a.trait or a.endpoint
    os.makedirs(a.out_dir, exist_ok=True)
    base = ["region", "v", "rsid", "chromosome", "position", "allele1", "allele2", "maf", "beta", "se", "prob"]
    s = read(os.path.join(a.in_dir, f"finngen_R13_{a.endpoint}.SUSIE.snp.bgz"), base + ["cs", "low_purity"])
    f = read(os.path.join(a.in_dir, f"finngen_R13_{a.endpoint}.FINEMAP.snp.bgz"), ["region", "v", "prob", "cs"])
    auto = s["chromosome"].str.fullmatch(r"\d+")
    print(f"{trait}: {len(s):,} SuSiE rows, {s.region.nunique()} regions; {int((~auto).sum()):,} non-autosomal dropped")
    s = s[auto]
    lo = LiftOver("hg38", "hg19")
    u = s.drop_duplicates("v")[["v", "chromosome", "position", "allele1", "allele2"]]
    u = lift(u, lo)
    key = u.chromosome + ":" + u.pos37.astype(str) + ":" + [":".join(sorted(x)) for x in zip(u.allele1, u.allele2)]
    ok = u.status == "ok"
    n_v = u[ok].groupby(key[ok]).v.nunique()
    coll = ok & key.map(n_v).gt(1)
    u.loc[coll, "status"] = "grch37_collision"
    counts = u.status.value_counts()
    counts.rename_axis("status").rename("variants").to_csv(os.path.join(a.out_dir, f"liftover_{trait}.tsv"), sep="\t")
    print(f"{trait}: lift of {len(u):,} variants: " + ", ".join(f"{k} {v:,}" for k, v in counts.items()))
    u = u[u.status == "ok"].set_index("v")
    s = s[s.v.isin(u.index)]
    s = s.assign(position=u.pos37.reindex(s.v).to_numpy(), allele1=u.allele1.reindex(s.v).to_numpy(),
                 allele2=u.allele2.reindex(s.v).to_numpy())
    lowp = s["low_purity"].astype(str).str.upper().isin(["TRUE", "1", "1.0"])   # FinnGen stores 1.0 / 0.0
    cs = np.where(lowp | s.cs.isna(), -1, s.cs).astype(int)
    print(f"{trait}: SuSiE CSs {s[s.cs != -1].groupby(['region', 'cs']).ngroups}, "
          f"low purity {s[(s.cs != -1) & lowp].groupby(['region', 'cs']).ngroups} (set to -1)")
    out = pd.DataFrame({"chromosome": s.chromosome, "position": s.position, "allele1": s.allele1, "allele2": s.allele2,
                        "rsid": s.rsid, "region": s.region.str.replace("chr", "", regex=False), "maf": s.maf,
                        "beta_marginal": s.beta, "se_marginal": s.se, "pip": s.prob, "cs_id": cs})
    out.to_csv(os.path.join(a.out_dir, f"FINNGEN.{trait}.Kanai2021.SuSiE.tsv.gz"), sep="\t", index=False)
    fm = out.drop(columns=["pip", "cs_id"]).assign(v=s.v.to_numpy(), reg=s.region.to_numpy()).merge(
        f.rename(columns={"prob": "pip", "cs": "cs_id"}), left_on=["reg", "v"], right_on=["region", "v"],
        how="left", suffixes=("", "_f"))
    miss = int(fm.pip.isna().sum())
    fm = fm.assign(cs_id=fm.cs_id.fillna(-1).astype(int))
    fm[out.columns].to_csv(os.path.join(a.out_dir, f"FINNGEN.{trait}.Kanai2021.FINEMAP.tsv.gz"), sep="\t", index=False)
    print(f"{trait}: {out.region.nunique()} regions, {len(out):,} rows written; FINEMAP rows missing for {miss:,}")


if __name__ == "__main__":
    main()
