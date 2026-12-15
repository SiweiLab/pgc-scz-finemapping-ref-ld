#!/usr/bin/env python3
"""Per (panel, locus) LD-mismatch features that are not s, kriging or SLALOM, for analyses/discordance_eval.py.

Computed where the LD lives (Randi; the Workbench for AoU). Output is one summary row per locus, no LD.

  lead_absz                   largest GWAS |z| in the locus (a signal-strength baseline, not a mismatch measure)
  n_gwas, n_panel, coverage   GWAS variants in the locus; those the panel carries; the ratio
  lead_in_panel               the GWAS lead (largest |z|) is in the panel
  top10_coverage              fraction of the 10 largest-|z| GWAS variants in the panel
  dmaf_max_sig, dmaf_med_sig  largest and median |MAF_GWAS - MAF_panel| over panel variants with |z| > 4 (NaN if none)
  dmaf_frac01                 fraction of panel variants with |MAF_GWAS - MAF_panel| > 0.1
  min_eig                     smallest eigenvalue of the panel R on the panel variants (p <= --max-eig-p, else NaN)
  dR_max_sig, dR_med_sig      with --insample-ld-root: largest and median |R_panel - R_in-sample| over pairs of shared
                              variants with |z| > 4 (benchmark-only: needs the in-sample LD)
MAF is folded (min(f, 1 - f)), so it needs no allele orientation; a flip near 0.5 is missed.

Usage: python panel_locus_features.py --source eur_gnomad --ld-root LD --master MASTER --gwas GWAS_TABLE --af AF_TSV
         --loci LOCI_TXT --out OUT_TSV [--insample-ld-root LD --insample-source eur_panukb] [--wgs-z WGS_Z] [--keep VKEYS]
  GWAS_TABLE: PANUKB.Plt.Kanai2021.SuSiE.tsv.gz (beta_marginal, se_marginal); AF_TSV: vkey, maf_gwas.
  --keep VKEYS: restrict the GWAS variants (and so coverage, lead, |z| sets) to a QC list.
  --wgs-z (vkey, z_panukb, z_wgs): use |z_wgs| for the |z| > 4 sets, as the WGS-z arm fits.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ld_io  # noqa: E402

AF_COLS = ("alt_af", "eur_af", "eas_af", "eur_maf", "af")
COLS = ["locus", "lead_absz", "n_gwas", "n_panel", "coverage", "lead_in_panel", "top10_coverage", "dmaf_max_sig", "dmaf_med_sig",
        "dmaf_frac01", "n_sig", "min_eig", "dR_max_sig", "dR_med_sig"]


def panel_maf(ld_root, source, locus):
    s = pd.read_csv(os.path.join(ld_root, f"ld_per_anc_{source}", locus, "snps.tsv.gz"), sep="\t",
                    dtype={"vkey": str})
    col = next((c for c in AF_COLS if c in s.columns), None)
    if col is None:
        return pd.Series(np.nan, index=s.vkey)
    f = pd.to_numeric(s[col], errors="coerce").to_numpy()
    return pd.Series(np.minimum(f, 1 - f), index=s.vkey.to_numpy())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", required=True)
    ap.add_argument("--ld-root", required=True)
    ap.add_argument("--master", required=True)
    ap.add_argument("--gwas", required=True)
    ap.add_argument("--af", required=True)
    ap.add_argument("--loci", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--insample-ld-root")
    ap.add_argument("--insample-source", default="eur_panukb")
    ap.add_argument("--wgs-z")
    ap.add_argument("--keep", help="vkeys, one per line: only these GWAS variants count (the variant QC the fits used)")
    ap.add_argument("--max-eig-p", type=int, default=6000)
    a = ap.parse_args()
    loci = [x.strip() for x in open(a.loci) if x.strip()]
    g = pd.read_csv(a.gwas, sep="\t", dtype={"chromosome": str},
                    usecols=["chromosome", "position", "allele1", "allele2", "region", "beta_marginal", "se_marginal"])
    g["vkey"] = ld_io.make_vkey(g.chromosome, g.position, g.allele1, g.allele2)
    g["absz"] = (g.beta_marginal / g.se_marginal).abs()
    if a.keep:
        g = g[g.vkey.isin(set(pd.read_csv(a.keep, header=None, dtype=str)[0]))]
    if a.wgs_z:
        w = pd.read_csv(a.wgs_z, sep="\t").drop_duplicates("vkey").set_index("vkey").z_wgs.abs()
        g = g[g.vkey.isin(w.index)].copy()
        g["absz"] = w.loc[g.vkey].to_numpy()
    af = pd.read_csv(a.af, sep="\t").drop_duplicates("vkey").set_index("vkey").maf_gwas
    done = set()
    if os.path.exists(a.out):
        done = set(pd.read_csv(a.out, sep="\t").locus)
    first = not os.path.exists(a.out)
    for i, L in enumerate(loci, 1):
        if L in done:
            continue
        c, s0, e0 = L.split("_")[:3]
        gl = g[g.region == f"{c.replace('chr', '')}:{s0}-{e0}"].drop_duplicates("vkey", keep=False).set_index("vkey")
        row = dict(locus=L, n_gwas=len(gl), lead_absz=float(gl.absz.max()) if len(gl) else np.nan)
        try:
            R, snps = ld_io.load_ld(a.source, L, a.ld_root, a.master)
        except FileNotFoundError:
            row.update(n_panel=0)
            pd.DataFrame([row]).reindex(columns=COLS).to_csv(a.out, sep="\t", index=False, mode="a", header=first)
            first = False
            continue
        keep = snps.index.isin(gl.index)
        R, snps = R[np.ix_(keep, keep)], snps[keep]
        v = snps.index
        z = gl.loc[v, "absz"].to_numpy()
        top = gl.absz.sort_values(ascending=False)
        row.update(n_panel=len(v), coverage=len(v) / max(len(gl), 1),
                   lead_in_panel=bool(len(top) and top.index[0] in v),
                   top10_coverage=float(np.mean(top.index[:10].isin(v))) if len(top) else np.nan)
        pm = panel_maf(a.ld_root, a.source, L).reindex(v).to_numpy()
        d = np.abs(af.reindex(v).to_numpy() - pm)
        sig = z > 4
        row.update(dmaf_max_sig=np.nanmax(d[sig]) if sig.any() and np.isfinite(d[sig]).any() else np.nan,
                   dmaf_med_sig=np.nanmedian(d[sig]) if sig.any() and np.isfinite(d[sig]).any() else np.nan,
                   dmaf_frac01=float(np.nanmean(d > 0.1)) if np.isfinite(d).any() else np.nan,
                   n_sig=int(sig.sum()))
        if len(v) <= a.max_eig_p and len(v) > 1:
            row["min_eig"] = float(np.linalg.eigvalsh(R.astype(np.float64))[0])
        if a.insample_ld_root and sig.sum() > 1:
            try:
                Ri, si = ld_io.load_ld(a.insample_source, L, a.insample_ld_root, a.master)
                vs = [x for x in v[sig] if x in si.index]
                if len(vs) > 1:
                    ip = pd.Series(np.arange(len(v)), index=v)[vs].to_numpy()
                    ii = pd.Series(np.arange(len(si)), index=si.index)[vs].to_numpy()
                    dR = np.abs(R[np.ix_(ip, ip)] - Ri[np.ix_(ii, ii)])[np.triu_indices(len(vs), 1)]
                    row.update(dR_max_sig=float(dR.max()), dR_med_sig=float(np.median(dR)))
            except FileNotFoundError:
                pass
        pd.DataFrame([row]).reindex(columns=COLS).to_csv(a.out, sep="\t", index=False, mode="a", header=first)
        first = False
        if i % 50 == 0:
            print(f"{a.source}: {i}/{len(loci)}", file=sys.stderr, flush=True)
    print(f"{a.source}: done -> {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
