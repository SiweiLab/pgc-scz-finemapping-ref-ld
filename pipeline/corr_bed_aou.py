#!/usr/bin/env python3
"""Stages C + D of build_ld_aou.py from its --export-bed output, without Hail.

For each chromosome: copy {c}.bed/.bim/.fam/.rows.tsv from the bucket to local disk (the next chromosome
is fetched while the current one computes), check the .bim against the row table, then for each locus
take its rows in key order (the order Stage B collects them in), decode ALT dosage as int8 (missing = -1)
and run ld_corr.corr in a pool of worker processes, writing the same extract files as build_ld_aou.py.
Then align_ld_aou.py, as Stage D.

Run it in finemap_env (numpy 2.4.x), not the Hail cluster's python: its numpy 2.0.2 corrupts the heap in
corr() with several BLAS threads at about 22k variants (results/bbj_eas_aou/REPORT.md).

Acceptance: --compare DIR (a build_ld_aou.py --out tree, e.g. the serial build) compares every locus built
in both: identical snps tables, R to max |delta| <= 1e-6. It also checks, per locus, that the decoded
dosages give the row table's allele frequency, which catches a REF/ALT swap that R alone would not show
(swapping every variant leaves R unchanged).

Usage:
  python corr_bed_aou.py --bed-dir gs://.../panukb/eur_bed --out ~/work/panukb/aou_build_bed \\
      --ancestry-code eur --expected-n 267101 --targets-dir T --master M [--loci L1,L2 | --chroms chr10] \\
      [--workers 4 --threads 8] [--compare ~/work/panukb/aou_build] [--resume]
Genotypes stay on the master's local disk (--local-dir) and are deleted per chromosome; nothing with
sample IDs is read (the .fam holds column indices).
"""
import argparse
import os
import subprocess
import sys
import threading
import time
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait

HERE = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser()
ap.add_argument("--bed-dir", required=True, help="build_ld_aou.py --export-bed dir (gs:// or local)")
ap.add_argument("--out", required=True)
ap.add_argument("--ancestry-code", default="eas")
ap.add_argument("--expected-n", type=int, required=True)
ap.add_argument("--targets-dir", required=True, help="build_hg38_targets.py output (intervals.tsv)")
ap.add_argument("--master", default=None, help="master table for align_ld_aou.py")
ap.add_argument("--loci", default=None, help="comma-separated loci (default: every locus in intervals.tsv)")
ap.add_argument("--chroms", default=None, help="comma-separated chromosomes, e.g. chr10")
ap.add_argument("--workers", type=int, default=4)
ap.add_argument("--threads", type=int, default=8, help="BLAS threads per worker")
ap.add_argument("--mem-gb", type=float, default=70.0,
                help="submit a locus only while the estimated peak memory of the loci in flight plus its own stays under this "
                     "(ld_corr.peak_bytes); a locus above it runs alone")
ap.add_argument("--local-dir", default=os.path.expanduser("~/work/bed_local"))
ap.add_argument("--pcs", default=None,
                help="n x m .npy, rows in .fam order: orthonormal basis of the centred PCs (pc_basis_aou.py). The LD is then "
                     "the correlation after regressing the PCs out of the genotypes. Participant-level: local disk only")
ap.add_argument("--compare", default=None, help="an earlier build_ld_aou.py --out tree to check against")
ap.add_argument("--resume", action="store_true", help="skip loci whose extract npz already exists")
ap.add_argument("--no-align", action="store_true")
a = ap.parse_args()
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = str(a.threads)           # before numpy loads, here and in the spawned workers

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, HERE)
from ld_corr import corr, write_locus, peak_bytes  # noqa: E402

_Q = {}


def basis():
    """--pcs, memory-mapped once per worker process; None without --pcs."""
    if a.pcs and "Q" not in _Q:
        _Q["Q"] = np.load(a.pcs, mmap_mode="r")
    return _Q.get("Q")

OUT = os.path.expanduser(a.out)
AC = a.ancestry_code.lower()
LOGS = os.path.join(OUT, "logs")
TC_PATH = os.path.join(LOGS, "per_locus_time_bed.csv")
MAGIC = bytes([0x6C, 0x1B, 0x01])


def say(*x):
    s = time.strftime("%H:%M:%S ") + " ".join(str(v) for v in x)
    print(s, flush=True)
    with open(os.path.join(LOGS, "corr_bed.log"), "a") as fh:
        fh.write(s + "\n")


def lut(alt_is_a1):
    """byte -> 4 samples' ALT dosage. PLINK packs sample 0 in the low bits; codes 00 = hom A1, 01 = missing,
    10 = het, 11 = hom A2."""
    code = {0: 2, 1: -1, 2: 1, 3: 0} if alt_is_a1 else {0: 0, 1: -1, 2: 1, 3: 2}
    return np.array([[code[(b >> (2 * j)) & 3] for j in range(4)] for b in range(256)], dtype=np.int8)


def read_dosage(bed, idx, n, n_rows, alt_is_a1):
    nb = (n + 3) // 4
    mm = np.memmap(bed, dtype=np.uint8, mode="r", offset=3, shape=(n_rows, nb))
    raw = np.asarray(mm[idx])
    del mm
    return lut(alt_is_a1)[raw].reshape(len(idx), nb * 4)[:, :n]


def work(L, bed, idx, n, n_rows, alt_is_a1, rows):
    """One locus: decode, check AF, corr, write. Runs in a worker process."""
    t0 = time.time()
    G = read_dosage(bed, idx, n, n_rows, alt_is_a1)
    t1 = time.time()
    ok = G >= 0
    af = np.where(ok, G, 0).sum(1, dtype=np.float64) / (2.0 * ok.sum(1))
    d_af = float(np.abs(af - rows["af"].to_numpy()).max())
    if d_af > 1e-9:
        raise ValueError(f"{L}: decoded AF differs from the row table by {d_af:.3g} (REF/ALT or row order)")
    Q = basis()
    if Q is not None and Q.shape[0] != G.shape[1]:
        raise ValueError(f"{L}: --pcs has {Q.shape[0]} rows, the .bed {G.shape[1]} samples")
    R = corr(G, Q=Q)
    del G
    write_locus(OUT, AC, L, rows, R)
    return dict(locus=L, n=len(idx), read_s=round(t1 - t0, 1), corr_s=round(time.time() - t1, 1), max_abs_daf=d_af)


def fetch(c, dest):
    """Copy chromosome c's files to dest (no-op for a local --bed-dir). Returns the local dir."""
    if not a.bed_dir.startswith("gs://"):
        return a.bed_dir
    os.makedirs(dest, exist_ok=True)
    src = a.bed_dir.rstrip("/")
    subprocess.run(["gsutil", "-q", "stat", f"{src}/{c}.done"], check=True)
    subprocess.run(["gsutil", "-q", "-m", "cp"] + [f"{src}/{c}.{x}" for x in ("bed", "bim", "fam", "rows.tsv")]
                   + [dest + "/"], check=True)
    return dest


def load_chrom(c, d):
    """Row table and .bim for chromosome c; checks they agree row for row and the .bed size."""
    rows = pd.read_csv(f"{d}/{c}.rows.tsv", sep="\t", dtype={"vkey": str, "locus_ids_str": str, "contig": str,
                                                              "ref": str, "alt": str}, float_precision="round_trip")
    bim = pd.read_csv(f"{d}/{c}.bim", sep=r"\s+", header=None, dtype=str, names=["chr", "id", "cm", "pos", "a1", "a2"])
    n = sum(1 for _ in open(f"{d}/{c}.fam"))
    assert n == a.expected_n, f"{c}: .fam has {n} samples, expected {a.expected_n}"
    assert len(bim) == len(rows), f"{c}: .bim {len(bim)} rows, row table {len(rows)}"
    assert (bim["id"].to_numpy() == rows["vkey"].to_numpy()).all(), f"{c}: .bim and row table differ in order"
    assert (bim["pos"].astype(int).to_numpy() == rows["position"].to_numpy()).all(), f"{c}: positions differ"
    if (bim["a1"].to_numpy() == rows["alt"].to_numpy()).all() and (bim["a2"].to_numpy() == rows["ref"].to_numpy()).all():
        alt_is_a1 = True
    elif (bim["a1"].to_numpy() == rows["ref"].to_numpy()).all() and (bim["a2"].to_numpy() == rows["alt"].to_numpy()).all():
        alt_is_a1 = False
    else:
        raise ValueError(f"{c}: .bim alleles match neither REF/ALT orientation")
    with open(f"{d}/{c}.bed", "rb") as fh:
        assert fh.read(3) == MAGIC, f"{c}: not a variant-major .bed"
    assert os.path.getsize(f"{d}/{c}.bed") == 3 + len(rows) * ((n + 3) // 4), f"{c}: .bed size"
    rows["ids"] = rows["locus_ids_str"].str.split(",")
    return rows, n, alt_is_a1


def compare(built):
    """Every locus built here and in --compare: identical snps tables, R max |delta| <= 1e-6."""
    ref = os.path.expanduser(a.compare)
    acc = []
    for L in built:
        fo = os.path.join(ref, "extract", L, f"{L}_{AC}_R.npz")
        if not os.path.exists(fo):
            continue
        fn = os.path.join(OUT, "extract", L, f"{L}_{AC}_R.npz")
        so = open(os.path.join(ref, "extract", L, f"{L}_{AC}_snps.tsv")).read()
        sn = open(os.path.join(OUT, "extract", L, f"{L}_{AC}_snps.tsv")).read()
        Ro, Rn = np.load(fo)["R"], np.load(fn)["R"]
        d = float(np.abs(Rn.astype(np.float64) - Ro.astype(np.float64)).max()) if Ro.shape == Rn.shape else np.inf
        acc.append(dict(locus=L, n=Rn.shape[0], same_snps=sn == so, max_abs_delta=d,
                        identical=bool(Ro.shape == Rn.shape and (Ro == Rn).all())))
    acc = pd.DataFrame(acc)
    acc.to_csv(os.path.join(OUT, "bed_acceptance.csv"), index=False)
    if acc.empty:
        say("[accept] no locus in both trees")
        return False
    ok = bool(acc["same_snps"].all() and (acc["max_abs_delta"] <= 1e-6).all())
    say(f"[accept] {len(acc)} loci vs {ref}: snps identical {int(acc['same_snps'].sum())}, bit-identical R "
        f"{int(acc['identical'].sum())}, max |delta| {acc['max_abs_delta'].max():.3g} -> {'PASS' if ok else 'FAIL'}")
    return ok


def main():
    os.makedirs(LOGS, exist_ok=True)
    tg = pd.read_csv(os.path.join(a.targets_dir, "intervals.tsv"), sep="\t")
    loci = a.loci.split(",") if a.loci else tg["locus"].tolist()
    if a.chroms:
        keep = set(a.chroms.split(","))
        loci = [L for L in loci if L.split("_")[0] in keep]
    if a.resume:
        loci = [L for L in loci if not os.path.exists(os.path.join(OUT, "extract", L, f"{L}_{AC}_R.npz"))]
    by_chr = {}
    for L in loci:
        by_chr.setdefault(L.split("_")[0], []).append(L)
    chroms = sorted(by_chr, key=lambda c: int(c[3:]))
    say(f"{len(loci)} loci on {len(chroms)} chromosomes; {a.workers} workers x {a.threads} BLAS threads")
    if a.pcs:
        Q = np.load(a.pcs, mmap_mode="r")
        assert Q.shape[0] == a.expected_n, f"--pcs has {Q.shape[0]} rows, expected {a.expected_n}"
        dev = float(np.abs(np.asarray(Q).T @ np.asarray(Q) - np.eye(Q.shape[1])).max())
        assert dev < 1e-6, f"--pcs is not orthonormal (max |Q'Q - I| {dev:.2g})"
        say(f"PC-adjusted LD: {Q.shape[1]} covariate directions from {a.pcs}")

    done, failed = [], []
    pending = []                                    # (chrom, local dir, futures)
    inflight = {}                                   # future -> (locus, estimated peak bytes)
    prefetch = {}

    def start_fetch(c):
        box = {}
        t = threading.Thread(target=lambda: box.update(d=fetch(c, os.path.join(a.local_dir, c))), daemon=True)
        t.start()
        prefetch[c] = (t, box)

    def finish(c, d, futs):
        for L, f in futs:
            try:
                r = f.result()
                done.append(L)
                pd.DataFrame([r]).to_csv(TC_PATH, mode="a", index=False, header=not os.path.exists(TC_PATH))
                say(f"[C] {L}: {r['n']:,} variants, read {r['read_s']} s, corr {r['corr_s']} s")
            except Exception as e:  # noqa: BLE001 -- unattended: log, carry on
                failed.append(L)
                say(f"[FAIL] {L}: {type(e).__name__}: {str(e)[:300]}")
        if a.bed_dir.startswith("gs://"):
            subprocess.run(["rm", "-rf", d])

    t_all = time.time()
    with ProcessPoolExecutor(max_workers=a.workers, mp_context=__import__("multiprocessing").get_context("spawn")) as ex:
        if chroms:
            start_fetch(chroms[0])
        for i, c in enumerate(chroms):
            t, box = prefetch.pop(c)
            t0 = time.time()
            t.join()
            if "d" not in box:
                failed.extend(by_chr[c])
                say(f"[FAIL] {c}: fetch failed")
                continue
            d = box["d"]
            rows, n, alt_is_a1 = load_chrom(c, d)
            say(f"[B] {c}: {len(rows):,} rows x {n:,} samples, ALT is A1: {alt_is_a1} (waited {time.time() - t0:.0f} s)")
            if i + 1 < len(chroms):                 # fetch the next chromosome while this one's submission waits on memory
                start_fetch(chroms[i + 1])
            futs = []
            for L in sorted(by_chr[c], key=lambda L: -int(rows["ids"].map(lambda x: L in x).sum())):
                m = rows["ids"].map(lambda x: L in x).to_numpy()
                if not m.any():
                    failed.append(L)
                    say(f"[FAIL] {L}: no rows")
                    continue
                est = peak_bytes(int(m.sum()), n)
                for f in [f for f in inflight if f.done()]:
                    del inflight[f]
                while inflight and sum(e for _, e in inflight.values()) + est > a.mem_gb * 1e9:
                    wait(list(inflight), return_when=FIRST_COMPLETED)     # memory guard: let a running locus finish first
                    for f in [f for f in inflight if f.done()]:
                        del inflight[f]
                sub = rows.loc[m, ["vkey", "contig", "position", "ref", "alt", "af", "call_rate"]].reset_index(drop=True)
                f = ex.submit(work, L, f"{d}/{c}.bed", np.flatnonzero(m), n, len(rows), alt_is_a1, sub)
                inflight[f] = (L, est)
                futs.append((L, f))
            pending.append((c, d, futs))
            while len(pending) > 2:                 # up to three chromosome dirs on disk: two computing, one fetched
                finish(*pending.pop(0))
        while pending:
            finish(*pending.pop(0))
    say(f"[time] C: {time.time() - t_all:.0f} s; built {len(done)}, failed {len(failed)}")

    if done and not a.no_align:
        cmd = [sys.executable, os.path.join(HERE, "align_ld_aou.py"), "--loci", ",".join(done),
               "--extract-dir", os.path.join(OUT, "extract"), "--out-dir", OUT, "--anc", AC,
               "--targets-dir", a.targets_dir] + (["--master", a.master] if a.master else [])
        subprocess.run(cmd, check=True)
    ok = compare(done) if a.compare else True
    if failed:
        say(f"[FAIL] {len(failed)} loci not built: {','.join(failed)}")
    sys.exit(0 if ok and not failed else 2)


if __name__ == "__main__":
    main()
