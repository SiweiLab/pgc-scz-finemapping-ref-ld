#!/usr/bin/env python3
"""UKBB third example: build BBJ-style per-trait tables from Kanai's UKBB release 1.1 and Neale lab summary statistics.

The UKBB release (finucanelab.org/data, UKBB_94traits_release1.1) lists every variant of each fine-mapped region
(..._regions.bed.gz) but keeps marginal beta/se only for variants in a 95% CS or with PIP > 0.001
(UKBB_94traits_release1.bed.gz). The input statistics for the other variants come from Neale lab round 2 (same
361K white British samples, least squares instead of BOLT-LMM, effect allele alt as in Kanai's release), so the
inputs are close to but not exactly Kanai's: the per-region agreement is written to {COHORT}.{trait}.zcheck.tsv.

Variants kept: those of Kanai's region list that Neale has, with MAC >= 100 (Kanai's release removed variants and
CSs with MAC < 100, so they have no benchmark PIP), outside the MHC (chr6:25-36 Mb, also removed by Kanai), in
regions where SuSiE succeeded. Benchmark PIP: Kanai's in-sample SuSiE (and FINEMAP) PIP where released, else 0
(PIP <= 0.001), cs_id -1.

Output, in OUT_DIR (the layout bbj_master.py, bbj_fit.py and score_bbj.py read, with COHORT=UKBB):
  UKBB.{trait}.Kanai2021.{SuSiE,FINEMAP}.tsv.gz  chromosome position allele1 allele2 rsid region beta_marginal
                                                 se_marginal pip cs_id z_kanai (Kanai's own z where released, else
                                                 empty; bbj_fit.py Z_INPUT=hybrid uses it)
  UKBB.{trait}.zcheck.tsv                        per region: variants with Kanai's z, corr, slope, max |dz|
Usage: python ukbb_prepare.py RELEASE_DIR NEALE_TSV_BGZ OUT_DIR --trait Plt

--sumstats panukb (the in-sample design): SUMSTATS is a Pan-UKB flat file (e.g. continuous-30080-both_sexes-irnt.tsv.bgz)
and the EUR columns are used (beta_EUR, se_EUR, af_EUR; low_confidence_EUR dropped; MAC from --n). Output prefix
PANUKB. Pan-UKB's EUR LD comes from the same individuals, so SuSiE on these z with Pan-UKB EUR LD is the in-sample
benchmark; Kanai's PIPs are kept in the pip/cs_id columns as a secondary comparison.
"""
import argparse
import os
import subprocess
import sys

import numpy as np
import pandas as pd

RCOLS = ["chromosome", "start", "end", "cohort", "trait", "region", "variant", "success_finemap", "success_susie"]
VCOLS = ("chromosome start end variant rsid allele1 allele2 minorallele cohort model_marginal method trait region "
         "maf beta_marginal se_marginal chisq_marginal pip cs_id beta_posterior sd_posterior LD_HWE LD_SV").split()


def grep_trait(path, trait, col):
    """Rows of a gzipped tsv whose column `col` (1-based) equals trait: awk is far faster than pandas here."""
    p = subprocess.run(f"gzip -cd '{path}' | awk -F'\\t' '${col}==\"{trait}\"'", shell=True, capture_output=True,
                       text=True, check=True)
    return p.stdout


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("release_dir")
    ap.add_argument("neale")
    ap.add_argument("out_dir")
    ap.add_argument("--trait", required=True)
    ap.add_argument("--min-mac", type=float, default=100)
    ap.add_argument("--sumstats", choices=["neale", "panukb"], default="neale")
    ap.add_argument("--n", type=float, help="GWAS N for the MAC filter with --sumstats panukb (Pan-UKB manifest "
                                             "n_cases_EUR)")
    a = ap.parse_args()
    if "_" in a.trait:
        sys.exit("locus names end in _{trait}: use a trait name without underscores")
    from io import StringIO
    prefix = "PANUKB" if a.sumstats == "panukb" else "UKBB"
    reg = pd.read_csv(StringIO(grep_trait(os.path.join(a.release_dir, "UKBB_94traits_release1_regions.bed.gz"),
                                          a.trait, 5)), sep="\t", header=None, names=RCOLS, dtype=str)
    rel = pd.read_csv(StringIO(grep_trait(os.path.join(a.release_dir, "UKBB_94traits_release1.bed.gz"), a.trait, 12)),
                      sep="\t", header=None, names=VCOLS, dtype={"chromosome": str})
    print(f"{a.trait}: {reg.region.nunique()} regions, {len(reg)} region variants; {len(rel)} released rows",
          file=sys.stderr)
    bad = reg.groupby("region").success_susie.apply(lambda x: (x != "TRUE").any())
    reg = reg[~reg.region.map(bad)]
    c = reg.region.str.split(":").str[0].str.replace("chr", "", regex=False)
    s = reg.region.str.split(":").str[1].str.split("-").str[0].astype(int)
    e = reg.region.str.split(":").str[1].str.split("-").str[1].astype(int)
    mhc = (c == "6") & (s < 36_000_000) & (e > 25_000_000)
    print(f"dropped {int(bad.sum())} regions where SuSiE failed, {reg[mhc].region.nunique()} overlapping the MHC",
          file=sys.stderr)
    reg = reg[~mhc].copy()
    reg["v"] = reg.variant.str.replace("chr", "", regex=False)
    reg["region"] = reg.region.str.replace("chr", "", regex=False)

    if a.sumstats == "panukb":
        if not a.n:
            sys.exit("--sumstats panukb needs --n")
        ne = pd.read_csv(a.neale, sep="\t", compression="gzip", dtype={"chr": str}, na_values=["NA"],
                         usecols=["chr", "pos", "ref", "alt", "af_EUR", "beta_EUR", "se_EUR", "low_confidence_EUR"])
        ne = ne[(ne.low_confidence_EUR == False) & ne.beta_EUR.notna()]  # noqa: E712
        ne = pd.DataFrame({"variant": ne.chr + ":" + ne.pos.astype(str) + ":" + ne.ref + ":" + ne.alt,
                           "minor_AF": np.minimum(ne.af_EUR, 1 - ne.af_EUR), "n_complete_samples": a.n,
                           "beta": ne.beta_EUR, "se": ne.se_EUR})
        ne["tstat"] = ne.beta / ne.se
    else:
        ne = pd.read_csv(a.neale, sep="\t", compression="gzip",
                         usecols=["variant", "minor_AF", "n_complete_samples", "beta", "se", "tstat"])
    ne = ne[ne.variant.isin(set(reg.v))]
    ne = ne[(2 * ne.minor_AF * ne.n_complete_samples >= a.min_mac) & (ne.se > 0) & np.isfinite(ne.tstat)]
    d = reg.merge(ne, left_on="v", right_on="variant", suffixes=("", "_n"))
    print(f"{len(d)} of {len(reg)} region variants kept (in the sumstats, MAC >= {a.min_mac:g}); "
          f"N median {ne.n_complete_samples.median():.0f}", file=sys.stderr)
    p = d.v.str.split(":", expand=True)
    out = pd.DataFrame({"chromosome": p[0], "position": p[1].astype(int), "allele1": p[2], "allele2": p[3],
                        "region": d.region, "beta_marginal": d.beta, "se_marginal": d.se, "v": d.v})

    rel["v"] = rel.variant.str.replace("chr", "", regex=False)
    rel["region"] = rel.region.str.replace("chr", "", regex=False)
    rs = rel.drop_duplicates("v").set_index("v").rsid
    out["rsid"] = out.v.map(rs).fillna(out.v)
    os.makedirs(a.out_dir, exist_ok=True)
    cols = ["chromosome", "position", "allele1", "allele2", "rsid", "region", "beta_marginal", "se_marginal",
            "pip", "cs_id", "z_kanai"]
    zk = rel.drop_duplicates(["region", "v"]).set_index(["region", "v"])
    zk = (zk.beta_marginal / zk.se_marginal)
    for meth, tag in (("SUSIE", "SuSiE"), ("FINEMAP", "FINEMAP")):
        r = rel[rel.method == meth].drop_duplicates(["region", "v"]).set_index(["region", "v"])
        k = pd.MultiIndex.from_arrays([out.region, out.v])
        o = out.assign(pip=r.pip.reindex(k).fillna(0).to_numpy(),
                       cs_id=r.cs_id.reindex(k).fillna(-1).astype(int).to_numpy(),
                       z_kanai=zk.reindex(k).to_numpy())
        o = o.sort_values(["region", "position"])
        o[cols].to_csv(os.path.join(a.out_dir, f"{prefix}.{a.trait}.Kanai2021.{tag}.tsv.gz"), sep="\t", index=False)
        miss = len(r) - int(r.index.isin(k).sum())
        print(f"{tag}: {len(r)} released rows, {miss} not among the kept variants "
              f"(PIP sum lost {r.pip[~r.index.isin(k)].sum():.2f})", file=sys.stderr)

    # agreement of the Neale z with Kanai's BOLT/SAIGE z, per region, at the released variants
    r = rel[rel.method == "SUSIE"].merge(out[["region", "v", "beta_marginal", "se_marginal"]], on=["region", "v"],
                                         suffixes=("_k", "_n"))
    r["zk"] = r.beta_marginal_k / r.se_marginal_k
    r["zn"] = r.beta_marginal_n / r.se_marginal_n
    zc = r.groupby("region").apply(lambda g: pd.Series({
        "n": len(g), "corr": g.zk.corr(g.zn) if len(g) > 2 else np.nan,
        "slope": np.polyfit(g.zn, g.zk, 1)[0] if len(g) > 2 else np.nan,
        "max_abs_dz": (g.zk - g.zn).abs().max(), "max_abs_zk": g.zk.abs().max()}), include_groups=False)
    zc.to_csv(os.path.join(a.out_dir, f"{prefix}.{a.trait}.zcheck.tsv"), sep="\t")
    print(f"z check over {len(r)} variants: corr {r.zk.corr(r.zn):.4f}, slope {np.polyfit(r.zn, r.zk, 1)[0]:.3f}, "
          f"median region max|dz| {zc.max_abs_dz.median():.2f}", file=sys.stderr)


if __name__ == "__main__":
    main()
