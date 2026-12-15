# AoU EUR refit with PC-adjusted LD on the QC'd variant set (Pan-UKB platelets, 843 loci)

AoU EUR LD rebuilt as the correlation of genotypes after regressing out 16 genetic-ancestry PCs
(`ld_corr.corr(G, Q=...)`, one pass), then SuSiE refit (susieR 0.14.2, manuscript mode) on the same QC'd variant set
as the QC refit (`aou-eur-panukb-qc-results`, `qc_keep_vkeys.txt`, 2,135,681 vkeys). Unadjusted LD and its extracts were not changed.

**Headline: the PC adjustment is a no-op at this scale.** LD changes by about 1e-5 (max 1.9e-4); the same 15 loci
fail to converge; median s is unchanged (0.012813 both); the largest PIP change in any locus is 0.005.

## Run
- Commit: pipeline code at `619d570` (tip of `origin/panukb-gnomad-eas-ld`). The runs were made from local merge
  commit `38e426e` (619d570 + unpushed local merges/commits that touch only `analyses/` and `results/bbj_eas_aou/`);
  `pipeline/` is identical to 619d570. This branch is based on 619d570.
- Wall times (UTC, 2026-12-14/15):
  - PC basis (Hail): 1,290 s (21 min 30 s).
  - Pilot (3 loci, no alignment): 244 s.
  - LD build: 23:46:59 to 03:42:43 = 3 h 55 min 44 s (correlation stage 9,029 s = 2 h 30 min; alignment about 1 h 25 min).
  - Fit: 03:42:56 to 05:06:32 = 1 h 23 min 36 s over two passes (see Unexpected): pass 1 52 min 42 s, pass 2 29 min 52 s.
- LD: **843 built, 0 failed**, all 843 in `aou_build_pc/ld_v2/eur_aou/` (`R.npz` and `snps.tsv.gz` each). `bed_local_pc` was empty at the end.
- Fit: **843 fitted, 0 failed, 0 skipped**; no `.failed.txt`. Log showed `KEEP_FILE keeps 2135681 rows`; LD read from
  `LD_ROOT=~/work/panukb/ld_pc` (symlink to `aou_build_pc/ld_v2/eur_aou`). Every `.fit.txt` reports susieR=0.14.2.
- Export: `panukb_eur_aou_fit_qc_pc_results.tar.gz` (47 MB) in the workspace bucket; the export check passed.

## PC basis (`eur_pc16.summary.txt`)
```
samples 267101; PCs used 16; basis columns 16; max |Q'Q - I| 8.88e-16
.fam checked: chr1.fam lists 0..267100
PC sd (first 16): [0.00377, 0.00468, 0.0031, 0.00721, 0.0023, 0.00147, 0.00306, 0.01405, 0.01138, 0.00164, 0.0013, 0.00095, 0.00101, 0.00097, 0.00098, 0.00196]
```

## Pilot (adjusted vs unadjusted extract, same snps tables: identical in all 3)
| locus | p | max abs dR | median abs dR | frac dR>0.01 | min eig adjusted | min eig unadjusted |
|---|---|---|---|---|---|---|
| chr10_101080163_101589089_Plt | 2932 | 1.25e-4 | 1.02e-5 | 0 | -4.8e-7 | -5.1e-7 |
| chr12_22060024_22660292_Plt | 3310 | 9.06e-5 | 9.60e-6 | 0 | -2.9e-8 | -2.5e-8 |
| chr16_1653840_2275673_Plt | 4480 | 1.93e-4 | 9.64e-6 | 0 | -1.4e-8 | -4.2e-9 |

Stop conditions (|dR| > 0.2, min eigenvalue < -1e-4) were not close.

## LD change over all 843 loci (`ld_change_per_locus.csv`; aligned `ld_v2` adjusted vs unadjusted, snps tables identical in every locus)
- max_abs_dR per locus: median 8.8e-5, max 1.87e-4 (min 6.1e-5). No locus above 2e-4; none above 0.2.
- median_abs_dR per locus: median 9.5e-6, max 1.1e-5. Fraction of pairs with |dR| > 0.01: 0 in every locus.
- Min eigenvalue of the adjusted R (the 724 loci with p <= 5000; 119 larger loci left blank): minimum -9.6e-7; none below -1e-4.
- Five loci that changed most (max_abs_dR): chr7_18075497_18640659_Plt (1.87e-4), chr1_149826370_151509092_Plt (1.71e-4),
  chr11_113057077_114166950_Plt (1.39e-4), chr3_15484199_16129917_Plt (1.39e-4), chr3_167245498_167565386_Plt (1.37e-4).
- The size is what noise alone gives: 16 PCs each correlate with a variant at about 1/sqrt(n), so the correction to a
  pairwise r is of order 16/n = 6e-5. These PCs carry essentially no local-LD structure in these regions.

## Convergence (converged=FALSE in `.fit.txt`)
| run | not converged (of 843) |
|---|---|
| unfiltered, unadjusted LD | 164 |
| QC, unadjusted LD | 15 |
| QC, PC-adjusted LD (this run) | 15 |

None of the 15 converge with PC-adjusted LD; it is the same 15 loci, and no locus newly fails.

## s and PIPs
| | median s | mean s | median variants/locus |
|---|---|---|---|
| unfiltered | 0.02676 | 0.03219 | 1,939 |
| QC, unadjusted | 0.012813 | 0.014607 | 1,510 |
| QC, PC-adjusted | 0.012813 | 0.014607 | 1,510 |

Per-locus s differs from the QC refit by a median of 2e-5 (relative), max 3.8e-4. Max |dPIP| within a locus vs the QC refit:
median 4.4e-5, max 4.8e-3; no locus above 0.1.

## Unexpected
- **Disk filled during the first fit pass.** 128 GB each for `aou_build` and `aou_build_pc` (68 GB `extract` + 61 GB `ld_v2` each)
  left 1.4 GB free. The fit scratch (`R.bin`) hit "Not enough free space", the main process died, and the worker pool
  finished its queue without anyone collecting results. Consequences, all handled: (1) loci whose scratch write failed were refit in
  pass 2, which ran with `TMPDIR=/dev/shm` (RAM; nothing deleted); (2) `s.tsv`, rewritten after each result, was truncated
  to 194 rows, and most loci's s was never logged. The merged s table was rebuilt by recomputing s for every locus with the pipeline's own
  `estimate_s_rss` on the same QC'd z and the adjusted R. It reproduces the 193 values recorded in the truncated table to 2e-9; each locus's variants
  and row count match its fit file. For one locus (chr8_8038230_11945516_Plt, p = 23,172) the recomputation was stopped as too slow and the value
  recorded in pass 2 (also in the log) is used. All 843 `.tsv.gz` pass `gzip -t` and have p rows. I would still call this fit "complete but not
  a single clean pass".
- The PC adjustment changes almost nothing (above). If an effect was expected, the PCs may not carry the local structure Pan-UKB's covariate adjustment removes; this was not investigated.
- `$FINEMAP_ENV` was unset (used `~/envs/finemap_env`) and `PYTHONNOUSERSITE=1` was used throughout, as instructed.
- `aou_build_pc/extract` (68 GB, pre-alignment) was kept; it can be deleted to free space if the LD is not to be rebuilt.

## Contents
`fit/eur_aou/manuscript/*.tsv.gz` (vkey, beta, se, z, pip, cs, cs_min_abs_corr) and `*.fit.txt`; `s_eur_aou.tsv` (locus, s, p);
`ld_change_per_locus.csv` (locus, p, max_abs_dR, median_abs_dR, frac_pairs_dR_gt_0.01, min_eig_pc; summary numbers only).
No LD, genotypes, PCs, sample IDs or PC basis.
