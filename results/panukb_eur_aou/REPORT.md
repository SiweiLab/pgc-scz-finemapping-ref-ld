# Pan-UKB platelet fine-mapping on AoU EUR in-sample LD: run report

Run of `pipeline/run_bbj_aou.sh` with `AOU_STUDY=panukb` on the All of Us Researcher Workbench Dataproc cluster,
11-14 Dec 2026. 843 autosomal Pan-UKB platelet
loci, AoU v9 ACAF splitMT, 267,101 EUR samples, in-sample LD. No LD, genotype or sample file left the Workbench; this
directory holds statistics only. Companion note on why the first build was too slow: `BUILD_SPEED_REPORT.md`.

## Stage results

| stage | result |
|---|---|
| Stage A | checkpoint of 2,845,611 variants x 267,101 samples in the workspace bucket (not in git) |
| pilot | 3 loci PSD (min eigenvalue -5e-7 to -4e-9); median row correlation with Pan-UKB LD 0.992 / 0.991 / 0.992 (`pilot_acceptance.csv`) |
| build | 843 of 843 loci. 62 by the original per-locus path, 781 by the PLINK `.bed` path (see notes), 0 failed |
| fit | 843 of 843 loci, mode `manuscript`, susieR 0.14.2, 0 `NOT FITTED` (but see convergence below) |
| checks | 843 of 843 (s, kriging, SLALOM) |
| export | `panukb_eur_aou_results.tar.gz` (60 MB) in the workspace bucket; no LD or sample files in it |

## Numbers

- Variants fitted: 2,588,044 (median 1,939 per locus, max 32,659). Of 2,969,342 targets, 2,721,788 passed the call-rate and
  monomorphic filters (`filter_counts_per_locus.csv`); the rest of the difference to 2,588,044 is variants dropped at
  alignment for a duplicate variant key (a few percent of a locus's variants).
- s (`s_eur_aou.tsv`): median 0.027, IQR 0.018-0.039, max 0.268; 13 loci have s > 0.1.
- Credible sets: 837 of 843 loci have at least one, 2,633 in total; 1,411 variants have PIP > 0.9; the median over loci of
  the maximum PIP is 0.97.
- Kriging flags at least one outlier in 363 loci. SLALOM flags 174 loci as suspicious (`slalom_outliers > 0`).
  These are check outputs, not exclusions; nothing was filtered on them.

## Caveat: convergence

164 of the 843 fits (19%) stopped at the 100-iteration cap with `converged=FALSE` (see `fit/manuscript/*.fit.txt`; the other
679 report `converged=TRUE`). Their PIPs and credible sets are the state at iteration 100. I did not rerun them with more
iterations or look at whether their results differ from the converged loci. Treat them as unconverged until that is done.

## Run notes

- The original per-locus build (`build_ld_aou.py`) read the 96 GB checkpoint locus by locus and managed only 62 loci
  before it segfaulted. The `bed` stage (`export_bed`, `corr_bed_aou.py`, branch `bed-memory-fix`) exports the
  checkpoint once as PLINK `.bed` per chromosome and computes the correlation from local copies. `bed_test` on 36 chr10 loci
  that the first path had built gave identical `snps` and bit-identical `R` (max |delta| 0). The 781 remaining loci took
  about 2.8 hours of correlation, then about 1.5 hours of alignment. The .bed code is on `bed-memory-fix`, not on this branch.
- The three largest loci (chr11:46.3-51.6M, chr20:29.4-34.5M, chr3:46.7-52.9M, 21-24k variants) failed in the parallel fit
  (8 jobs; the log kept only the tail of the R error). They fitted when rerun one at a time (34-45 minutes each). I think
  memory was the cause (one fit at this size held 63 GB), but did not confirm it.
- `checks` ran 2 jobs at a time for the first hour because of a setting in my launch script (`OMP_NUM_THREADS`, which `nproc`
  reads), then 6 jobs. The largest locus (chr8:8.0-11.9M, an R step of about 4.5 CPU-hours) was the last to finish.
- Run with `PYTHONNOUSERSITE=1`; the Hail python is the cluster's, the fits use `~/envs/finemap_env`.

## Files

- `fit/manuscript/{locus}.tsv.gz`: per-variant `vkey, beta, se, z, pip, cs, cs_min_abs_corr` (Pan-UKB's public summary statistics and
  the fitted PIPs); `{locus}.fit.txt`: convergence line.
- `fit/checks/{locus}.summary.tsv`: one row per locus.
- `s_eur_aou.tsv`, `filter_counts_per_locus.csv` (allele-frequency min/max columns removed), `pilot_acceptance.csv`.
