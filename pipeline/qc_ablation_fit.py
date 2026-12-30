#!/usr/bin/env python3
"""One-filter-at-a-time variant QC, Pan-UKB platelets: refit SuSiE at each locus under every QC configuration.

The LD and GWAS rows are loaded once per (locus, source); each configuration keeps a subset of the variants and is
fitted with methods/run_susie_bbj.R (mode manuscript), exactly as bbj_fit.py does. A configuration that keeps the
same variants as one already fitted at that locus (including the --seed trees) copies that fit.

Every configuration uses the original 843 loci: variants are dropped, loci are never re-defined.

Configurations (CONFIGS): the filters (qc_flags.py columns, plus paf10) each one drops.
  General filters, usable with any GWAS and panel: indel, ambig, paf10 (|MAF_GWAS - MAF_panel| > 0.1, folded; a flip
  near 0.5 is missed), multi, info95/info99, maf01.
  UK Biobank only, because its participants also have WGS: daf10 (|AF imputed - AF WGS| > 0.1), nowgs (not in WGS).
  none, all            already fitted (fit/, fit_qc/): given as --seed, copied. all = QC v1 = indel ambig daf10 nowgs
  only_X               one filter alone
  gen                  the general set: indel + ambig + paf10; gen_loo_X: without X (gen_loo_paf10 = indel + ambig)
  loo_X                QC v1 without X
  gen_wgs              gen plus daf10 and nowgs: what WGS adds to the general set
  all_ambig40          QC v2's variants on the original loci
Cumulative order: none > only_indel > gen_loo_paf10 > gen > gen_wgs; UK Biobank only: gen_loo_paf10 > loo_nowgs > all.
paf10 depends on the panel, so for those configurations the in-sample benchmark gets one fit per panel, CONFIG@PANEL.
For CONFIG@PANEL the in-sample fit needs the panel's frequencies: from its snps.tsv.gz under LD_ROOT, or, for a panel
whose LD is elsewhere (AoU), from --paf-drop PANEL=FILE (vkeys failing paf10, one per line). Panels with neither are
skipped and listed.
PolyFun's files carry no allele frequencies, so eur_polyfun can only have the configurations without paf10.

Output: OUT/{config}/{source}/manuscript/{locus}.tsv.gz + .fit.txt (or .failed.txt), the layout score_bbj.py reads.
Resumable: existing outputs are skipped.

Usage: python qc_ablation_fit.py --source eur_gnomad --flags qc_flags.tsv.gz --out OUT --loci L1,L2 | --loci-file F
         [--configs c1,c2] [--seed none=FIT_DIR --seed all=FIT_QC_DIR] [--paf-drop eur_aou=FILE] [--jobs 1]
Environment as bbj_fit.py: LD_ROOT, BBJ_DIR, BBJ_INPUTS, RSCRIPT, TMPDIR.
"""
import argparse
import multiprocessing
import os
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bbj_fit as bf  # noqa: E402
import ld_io  # noqa: E402
from panel_locus_features import panel_maf  # noqa: E402

V1 = ("indel", "ambig", "nowgs", "daf10")
CONFIGS = {"none": (), "all": V1}
CONFIGS.update({f"only_{x}": (x,) for x in V1 + ("multi", "info95", "info99", "maf01")})
CONFIGS.update({f"loo_{x}": tuple(y for y in V1 if y != x) for x in V1})
GEN = ("indel", "ambig", "paf10")
CONFIGS["only_paf10"] = ("paf10",)
CONFIGS["gen"] = GEN
CONFIGS.update({f"gen_loo_{x}": tuple(y for y in GEN if y != x) for x in GEN})
CONFIGS["gen_wgs"] = GEN + ("daf10", "nowgs")
CONFIGS["all_ambig40"] = ("indel", "ambig40", "nowgs", "daf10")
INSAMPLE = "eur_panukb"
PANELS = ("eur_gctb", "eur_gnomad", "eur_aou")
PAF = 0.1
FLAGS = None    # QC flags, inherited by the worker processes (fork)


def gwas_rows(region, trait="Plt"):
    """This region's rows only: building vkeys for the whole table takes minutes."""
    f = os.path.join(bf.BBJ_DIR, f"{bf.COHORT}.{trait}.Kanai2021.SuSiE.tsv.gz")
    out = []
    for c in pd.read_csv(f, sep="\t", chunksize=500_000, dtype={"chromosome": str},
                         usecols=["chromosome", "position", "allele1", "allele2", "region", "beta_marginal", "se_marginal"]):
        out.append(c[c.region == region])
    s = pd.concat(out)
    s["vkey"] = ld_io.make_vkey(s.chromosome, s.position, s.allele1, s.allele2)
    return s.drop_duplicates("vkey", keep=False).set_index("vkey")


def paf_fail(panel, locus, vk, drops):
    """Boolean per vkey: the panel carries it and its MAF differs from the GWAS's by more than PAF. None = unknown."""
    if panel in drops:
        return vk.isin(drops[panel])
    if not os.path.exists(os.path.join(bf.LD_ROOT, f"ld_per_anc_{panel}", locus, "snps.tsv.gz")):
        return None
    pm = panel_maf(bf.LD_ROOT, panel, locus).reindex(vk).to_numpy()
    if not np.isfinite(pm).any():
        raise ValueError(f"{panel}/{locus}: no allele frequency for any variant")
    return np.nan_to_num(np.abs(FLAGS.maf_gwas.reindex(vk).to_numpy() - pm), nan=0.0) > PAF


def paths(root, source, locus):
    b = os.path.join(root, source, "manuscript", locus)
    return b + ".tsv.gz", b + ".fit.txt", b + ".failed.txt"


def run_susie(R, ss, n):
    """(table, header) or (None, error). The same input files and call as bbj_fit.fit_locus."""
    tmp = tempfile.mkdtemp(prefix="qcabl_", dir=os.environ.get("TMPDIR"))
    try:
        ss[["beta", "se"]].to_csv(os.path.join(tmp, "ss.tsv"), sep="\t", index=False)
        R.astype("<f4").tofile(os.path.join(tmp, "R.bin"))
        o = os.path.join(tmp, "o.tsv")
        r = subprocess.run([bf.RSCRIPT, bf.R_SCRIPT, tmp, str(n), "manuscript", o], capture_output=True, text=True)
        if r.returncode:
            return None, r.stderr.strip()[-300:] or f"exit {r.returncode}"
        head = open(o).readline().strip("# \n")
        res = pd.read_csv(o, sep="\t", comment="#")
        if len(res) != len(ss):
            return None, f"R returned {len(res)} rows for {len(ss)}"
        return pd.concat([ss.reset_index()[["vkey", "beta", "se", "z"]], res], axis=1), head
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def fit_locus(source, locus, configs, seeds, drops, out):
    t0 = time.time()
    # (output name, config, panel whose frequencies paf10 uses)
    jobs = []
    for c in configs:
        if "paf10" in CONFIGS[c] and source == INSAMPLE:
            jobs += [(f"{c}@{p}", c, p) for p in PANELS]
        else:
            jobs.append((c, c, source))
    todo = [j for j in jobs if not any(os.path.exists(p) for p in (paths(os.path.join(out, j[0]), source, locus)[0],
                                                                  paths(os.path.join(out, j[0]), source, locus)[2]))]
    if not todo:
        return locus, "skip", []
    trait = locus.rsplit("_", 1)[1]
    c, s, e = locus.split("_")[:3]
    R, snps = ld_io.load_ld(source, locus, bf.LD_ROOT, bf.MASTER)
    g = gwas_rows(f"{c.replace('chr', '')}:{s}-{e}", trait)
    k = snps.index.isin(g.index)
    R, vk = R[np.ix_(k, k)], snps.index[k]
    g = g.loc[vk]
    ss = pd.DataFrame({"beta": g.beta_marginal, "se": g.se_marginal, "z": g.beta_marginal / g.se_marginal}, index=vk)
    ss.index.name = "vkey"
    fl = FLAGS.reindex(vk)
    # 20 indels have flags but no maf_gwas (REF/ALT also listed reversed, so the key was ambiguous): they pass maf01, paf10
    if fl.indel.isna().any():
        raise ValueError(f"{int(fl.indel.isna().sum())} variants without QC flags")
    done = {}   # variant set -> (table path, header path)
    for root in list(seeds.values()) + [os.path.join(out, j[0]) for j in jobs if j not in todo]:
        t, h, _ = paths(root, source, locus)
        if os.path.exists(t) and os.path.exists(h):
            done.setdefault(tuple(pd.read_csv(t, sep="\t", usecols=["vkey"]).vkey), (t, h))
    log = []
    for name, cfg, panel in todo:
        bad = np.zeros(len(vk), bool)
        for x in CONFIGS[cfg]:
            b = paf_fail(panel, locus, vk, drops) if x == "paf10" else fl[x].to_numpy() == 1
            if b is None:
                bad = None
                break
            bad |= b
        if bad is None:
            log.append((name, "no_panel_freq", 0))
            continue
        t, h, fail = paths(os.path.join(out, name), source, locus)
        os.makedirs(os.path.dirname(t), exist_ok=True)
        i = np.flatnonzero(~bad)
        key = tuple(vk[i])
        if len(i) < 2:
            open(fail, "w").write(f"too few variants: {len(i)}\n")
            log.append((name, "too_few", len(i)))
            continue
        if key in done:
            src = done[key]
            shutil.copyfile(src[1], h)
            shutil.copyfile(src[0], t + ".part")
            os.replace(t + ".part", t)
            log.append((name, "copied", len(i)))
            continue
        res, head = run_susie(R[np.ix_(i, i)], ss.iloc[i], bf.N[trait])
        if res is None:
            # only errors inherent to the data are recorded as final; others (memory, ...) are retried on rerun
            if "residual variance" in head:
                open(fail, "w").write(head + "\n")
            log.append((name, f"FAILED {head}", len(i)))
            continue
        open(h, "w").write(head + "\n")
        res.to_csv(t + ".part", sep="\t", index=False, compression="gzip")
        os.replace(t + ".part", t)
        done[key] = (t, h)
        log.append((name, "ok", len(i)))
    return locus, f"{time.time() - t0:.0f}s", log


def main():
    global FLAGS
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", required=True, choices=(INSAMPLE,) + PANELS + ("eur_polyfun",))
    ap.add_argument("--flags", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--loci")
    ap.add_argument("--loci-file")
    ap.add_argument("--configs", default=",".join(CONFIGS))
    ap.add_argument("--seed", action="append", default=[], help="CONFIG=FIT_DIR holding {source}/manuscript/")
    ap.add_argument("--paf-drop", action="append", default=[], help="PANEL=FILE")
    ap.add_argument("--jobs", type=int, default=1)
    a = ap.parse_args()
    if bf.KEEP_FILE or bf.Z_INPUT == "wgs" or os.environ.get("SUSIE_MAX_ITER"):
        sys.exit("unset KEEP_FILE, Z_INPUT and SUSIE_MAX_ITER: this driver sets the variants itself")
    configs = a.configs.split(",")
    if set(configs) - set(CONFIGS):
        sys.exit(f"unknown configs: {sorted(set(configs) - set(CONFIGS))}")
    seeds = dict(x.split("=", 1) for x in a.seed)
    drops = {k: set(pd.read_csv(v, header=None)[0]) for k, v in (x.split("=", 1) for x in a.paf_drop)}
    loci = a.loci.split(",") if a.loci else [x.strip() for x in open(a.loci_file) if x.strip()]
    FLAGS = pd.read_csv(a.flags, sep="\t").set_index("vkey")
    bad = 0
    if a.jobs > 1:
        ld_io.load_master(loci[0], bf.MASTER)   # cached before the fork, so workers share it
    with ProcessPoolExecutor(a.jobs, mp_context=multiprocessing.get_context("fork")) as ex:   # workers inherit FLAGS
        futs = {ex.submit(fit_locus, a.source, L, configs, seeds, drops, a.out): L for L in loci}
        for n, f in enumerate(as_completed(futs), 1):
            L = futs[f]
            try:
                _, status, log = f.result()
            except Exception as err:            # one bad locus must not stop the rest
                status, log = f"FAILED {type(err).__name__}: {err}", []
                bad += 1
            bad += sum(s.startswith("FAILED") for _, s, _ in log)
            print(f"[{n}/{len(loci)}] {L} {a.source}: {status} " + "; ".join(f"{c} {s} p={p}" for c, s, p in log), flush=True)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
