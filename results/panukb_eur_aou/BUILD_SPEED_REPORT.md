# Report: slow `build_ld_aou.py` for AoU EUR (Pan-UKB platelet, 843 loci)

Purpose: hand-off so another Claude can propose a faster design. Nothing here has been changed in the repo; the run is still going with the original code.

## Task

Build in-sample LD (signed Pearson r of ALT dosage) for 843 loci from the AoU v9 ACAF splitMT, EUR samples (n = 267,101), on the AoU Researcher Workbench Dataproc cluster. Entry point: `pipeline/run_bbj_aou.sh` with `AOU_STUDY=panukb`, which calls `pipeline/build_ld_aou.py`. Repo: SiweiLab/pgc-scz-finemapping-ref-ld, run from commit a0f1808 (worktree `~/work/wt_panukb`). After build come fit (SuSiE), checks (s, kriging, SLALOM) and export.

## What build_ld_aou.py does

- **Stage A (Hail, once):** read ACAF splitMT, filter to the target variants of all loci, keep GT for the 267,101 samples, run `variant_qc`, flag low-call-rate / monomorphic rows, and checkpoint a MatrixTable to `gs://<workspace bucket>/panukb/eur_targets.mt` (96 GB, 2,845,611 variants x 267,101 samples, 975 partitions). Done. It took 2 h 29 min for the scan plus 11 min for filter counts. It is reused (`--skip-a`).
- **Stage B (Hail to driver), per unit:** `hl.filter_intervals` on the checkpoint, then `BlockMatrix.write_from_entry_expr(or_else(GT.n_alt_alleles(), -1))` to HDFS, then read the BlockMatrix back in 1,024-row pieces with `.to_numpy()` into one int8 numpy array on the driver, then delete it. A unit is one chromosome only if its int8 matrix is at most `--collect-gb` (default 2 GB, about 7.5k variants at this sample size). Almost every locus exceeds that, so in practice every locus is its own unit, collected one after another (`units_for`, `run_units`, `run_unit`, `collect`).
- **Stage C (numpy, driver):** `corr()` replicates `hl.row_correlation` (mean-impute, centre, scale, chunked X @ X.T in float64, stored float32). It takes 4 to 240 s per locus and is not the bottleneck.
- **Stage D:** write `{L}_eur_R.npz`, snps and .z, then `align_ld_aou.py`.
- The script is serial. `--resume` skips loci whose R.npz exists.

## The problem

Stage B dominates the build. Measured collect time is about 0.10 s per variant, roughly constant:

- pilot loci: 2,932 variants in 318 s, 3,310 in 465 s, 4,480 in 506 s
- over 60 loci: mean 320 s, max 1,814 s; a 12,420-variant locus took about 3,900 s when the cluster was shared with a benchmark
- remaining work is about 3 million locus-variants, which is about 3.5 days serial for build alone. As of 2026-12-12 01:25, 62 of 843 regions were built (the 3 pilot loci plus 59), at about 12 loci per hour recently.
- Fit and checks follow. In the BBJ run, `checks` alone took 3.7 h for 245 regions of about 10k variants; EUR regions here go up to about 22k variants.

Per-locus times are in `~/work/panukb/aou_build/logs/per_locus_time.csv`.

## Environment

- Dataproc cluster `jupyterlabsparkclusterforaouspark20261123`, us-central1-a. Master `n2-standard-32` (32 cores, 125 GB RAM, 250 GB+ disk), where the driver and numpy run. Workers: 2 permanent `n2-standard-4` plus up to 20 SPOT (preemptible) `n2-standard-4`, giving 22 nodes of 4 vCores and about 15 GB YARN memory each, about 88 vCores in total. Autoscaling policy `ld-finemap-autoscale` caps secondary workers at 20, with a 240 s cooldown, and it is at the cap now.
- The Hail driver JVM holds about 22 GB RSS on the master; numpy needs a few GB per batch. The master is otherwise nearly idle (load about 1 out of 32).
- Python env `~/envs/finemap_env`; requires `PYTHONNOUSERSITE=1` (a stray `dateutil` in `~/.local` breaks pandas). `WORKSPACE_BUCKET` and `GOOGLE_PROJECT` must be set.
- Hail 0.2.135. Previous runs of the same script for PGC loci (RUN_ORDER.md section 3): EAS (12,374 samples) and EUR (the same 267,101 samples) for 250 loci, default `--collect-gb 2`, cluster autoscaled 2 to about 21 nodes. No wall-clock times are recorded in the repo.

## What I tested (benchmark, 2026-12-11)

I took 7 already-built chr10 loci (21,696 variants), collected them in a single `filter_intervals` over the union of their intervals (one batch), then ran `corr` per locus, while the real build was running.

- **Correctness:** R and snps tables are bit-for-bit identical to the serial build for all 7 loci (max |diff| = 0). A batched collect is safe.
- **Speed:** the batch took 3,388 s, about 0.156 s per variant under contention. During that window the real build slowed far more (a 12,420-variant locus took 3,894 s; a 1,358-variant locus 1,054 s). The two jobs together processed about 46k variants in about 5,340 s, about 0.12 s per variant overall, roughly what one job does alone.
- **Reading:** the cluster appears saturated. Running two jobs concurrently added no total throughput, so batching loci into one request probably does not help much, and my earlier idea that small requests leave the cluster idle was not supported. I did not test batching while the cluster was otherwise idle, so a gain of up to about 1.5x is not ruled out.
- Hail stages in the log show `(0 + 4) / 4` tasks during a small collect, i.e. 1 to 2 checkpoint partitions per locus.

## Open questions for a better design

1. Where does the 0.10 s per variant go: decoding the 267k-sample entries from the checkpoint, the BlockMatrix write to HDFS, or the driver-side `to_numpy` reads? I did not profile these separately. (Throughput is about 2.5 MB/s of int8 dosage, which is very low for I/O alone.)
2. Is the checkpoint layout the problem? It has 975 partitions in genomic order with the full 267k-sample entry array per row, so every locus read decodes full rows. Would re-writing a compact int8 dosage representation (for example one BlockMatrix, or int8 Parquet or zarr, for all 2.85M variants, written once from the checkpoint) make per-locus reads cheap? Total size would be about 760 GB int8, which is probably too big for local disk, but it could sit in the bucket or HDFS.
3. Could the correlation be computed on the cluster instead? Hail's `hl.row_correlation` (the original `hail_ld.py` path), or `BlockMatrix` `X @ X.T` per locus, never collects genotypes to the driver. Untested here at 267k samples. The numpy replacement was added in `build_ld_aou.py`; the repo does not say why.
4. Is the 2-to-1 sample count helpful? Computing LD on a random subset of the EUR samples would be much cheaper, but it changes the science (the manuscript's AoU-267k panel is the full set), so it is not an option unless the owner agrees.
5. Can the SPOT cap (20) or machine type be raised? That is a cost decision for the user.
6. Reorder or chunk work so one pass reads each checkpoint partition once for all loci overlapping it (one Hail job per chromosome writing per-locus int8 slices to the bucket), then run numpy correlation in parallel workers on the 32-core master. The memory limit is the driver's int8 matrix (the largest chromosome has about 150k+ variants x 267k = 40 GB+), so this likely needs batches of about 10 to 15 GB.

## Constraints

- No individual-level data may leave the Workbench or enter git. The checkpoint holds genotypes and sample IDs as column keys and stays in the workspace bucket. Only summary tables (PIPs, credible sets, s, check summaries, filter counts without the allele-frequency min/max columns, pilot acceptance) go to the results branch `aou-eur-panukb-results`.
- Any change must reproduce the serial output: `R.npz` bit-identical (or at least max |delta| <= 1e-6 as the pilot acceptance requires) and the same variant order and signs.
- The running build holds a lock at `~/work/panukb/.lock`; it resumes after interruption but loses the in-flight locus.

## Key files

- `pipeline/build_ld_aou.py` (478 lines): `units_for`, `run_units`, `run_unit`, `collect`, `corr`, `write_locus`.
- `pipeline/run_bbj_aou.sh`: stage driver (check, pilot, build, fit, checks, export).
- `pipeline/hail_ld.py`: the older per-locus `hl.row_correlation` implementation.
- `RUN_ORDER.md` section 3: how the PGC EAS and EUR LD was built.
- Logs: `~/work/panukb_aou.log`, `~/work/panukb/aou_build/logs/{onepass.log,per_locus_time.csv,hail.log}`.
- Benchmark script (not in the repo): `/tmp/claude-1000/s/962607426113/scratchpad/build_ld_aou_bench.py`; its log is `~/work/panukb_bench.log` and its outputs `~/work/panukb_bench/`.
