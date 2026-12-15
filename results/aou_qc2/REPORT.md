# AoU EUR SuSiE refit on the re-clumped, QC'd Pan-UKB platelet loci (keep list v2)

Refit of 833 loci with AoU EUR LD (267,101 samples), manuscript mode (susieR 0.14.2), following
`pipeline/prompts/aou_panukb_qc2_refit.md`. Only summary results are in this directory: per-locus PIP tables
and `.fit.txt`, the s table and the subset table. No LD, SNP tables or sample files.

## Commit used
- The fit ran from the Workbench checkout of `panukb-gnomad-eas-ld` at **a2bfb71**. That checkout was 4 commits
  ahead of and 5 behind `origin/panukb-gnomad-eas-ld`, so a2bfb71 is not on the remote.
- This branch is based on `origin/panukb-gnomad-eas-ld` at **ce67c5d**. It adds only the files here and none of
  the 4 local-only commits.

## Wall times
- LD subset (`subset_ld_loci.py`): finished 17:18:50 UTC on 2026-12-15. The start time was not logged, so no duration.
- Fit: 19:08:07 to 20:07:30 UTC, 59 min for the stage (8 regions at a time).
  Summed per-locus fit time is 39,520 s. The longest locus is `chr8_8038230_11945473_Plt` at 3,553 s.
- Export: 10 s, 53 MB tarball in the bucket (`panukb/panukb_eur_aou_fit_qc2_results.tar.gz`).

## Loci fitted / failed / skipped
- Subset: 833 new loci, all inside one old locus, `eur_aou: {'ok': 833}`.
- Fitted: **833 / 833**. Each has a `.tsv.gz` and a `.fit.txt`. Failed at the end: **0** (no `.failed.txt`). Skipped with p=0: **0**.
- One transient failure during the run: `chr8_8038230_11945473_Plt` (p=28,954), "R failed (manuscript)" with only the Rfast
  hint as message. The stage retried it and it fitted (ok, 3,553 s).
- `panukb_qc2_fit.log` also lists three `NOT FITTED` lines for `chr11_46294354_51642021`, `chr20_29371325_34491768`
  and `chr3_46663120_52861172`. Those names are not loci of this refit (the qc2 loci are `chr11_46294354_51621060`,
  `chr20_29457723_34491768` and `chr3_46663120_52861172`) and they match failures of the earlier 843-locus run in the
  shared `fit_eur_aou.log`. All three qc2 loci fitted ok.

## Convergence
| | converged=FALSE | loci |
|---|---|---|
| first QC refit (`fit_qc`) | 15 | 843 |
| this refit (`fit_qc2`) | **22** | 833 |

Both large loci `chr8_8038230_11945473_Plt` and `chr3_46663120_52861172` hit niter=100 without converging.
The 22 are not broken down by locus overlap with the 15.

## s and variants per locus
| | median s | median variants per locus | loci |
|---|---|---|---|
| first QC refit (`fit_qc`) | 0.01281 | 1,510 | 843 |
| this refit (`fit_qc2`) | **0.01488** | **1,766** | 833 |

Variants per locus is p in `s_eur_aou.tsv` (variants in the fit). `subset_eur_aou.tsv` has old and new variant counts per locus.

## Unexpected
- The qc2 loci have more variants per locus (median 1,766 vs 1,510), likely because A/T and C/G SNPs are now kept; median s is higher too.
- The `NOT FITTED` lines in the qc2 fit log are stale (see above).
- 7 more loci did not converge than in the first QC refit (22 vs 15).
