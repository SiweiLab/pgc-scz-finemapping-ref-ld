# Convergence check

Read-mostly. No fit was rerun with more iterations and no existing output was changed. The only new fits are the ones described in Part 2b.
Tables sit next to this file. No LD, genotypes or sample IDs are included.

## Part 1: did the SCZ SuSiE fits converge?

### Where the summaries are

`gs://dataproc-staging-wb-buoyant-lentil-3458/manuscript_final_2026-09/fine_mapping_runs/`
(`$WORKSPACE_BUCKET` is not set on this machine. This is the bucket that holds `manuscript_final_2026-09/`.)
There is nothing under `~/work` for these arms. There are no `primary_*` directories, and no `*_susie_gctb_aou_summary.tsv` anywhere on local disk.

`run_susie_rss.R` is called only for the `EUR-SuSiE-RSS` arm, with analysis name `eur`. It writes `{locus}/eur_susie_gctb_aou_summary.tsv`.

| run (under `fine_mapping_runs/`) | files found | loci | converged=FALSE |
|---|---|---|---|
| `primary_2026-09/EUR-SuSiE-RSS` | 250 | 250 | 0 |
| `b34_noambig_2026-09/EUR-SuSiE-RSS` | 250 | 250 | 0 |
| `primary_v2_2026-09/primary/EUR-SuSiE-RSS` | 250 | 250 | 0 |
| `primary_v2_2026-09/noambig/EUR-SuSiE-RSS` | 250 | 250 | 0 |

- 1000 files in total, and all 1000 say `converged=TRUE`. The four runs cover the same 250 loci.
- No run is missing its summaries.
- `eur` is the only analysis name found. No other LD-panel arm wrote a `*_susie_gctb_aou_summary.tsv` into the bucket.
  The other `susieR` fits are run in `run_susie_bbj.R` (Pan-UKB and BBJ arms, discussed in Part 2). `bbj_fit.py` writes them to `*.fit.txt` under local `~/work/bbj` and `~/work/panukb`, not to the bucket.
- Which of these four runs the manuscript uses is something I did not determine. The bucket README only describes `primary_2026-09`. All four give the same answer.

Tables: `part1_susie_convergence_by_run.tsv`, `part1_susie_unconverged_loci.tsv` (empty).

### Other methods

| method | records convergence? |
|---|---|
| SuSiE-merged (`run_susie_merged.R`) | **Yes**, a `converged` column in `{locus}_susie_summary.tsv`. 14 runs × 250 loci = 3500 files (primary, v2 primary and noambig, b34, L-sweeps L1/3/5, cov095). **All TRUE, 0 FALSE.** Table: `part1_susie_merged_convergence_by_run.tsv`. |
| MultiSuSiE (`run_multisusie.py`) | Only printed to stdout (`converged=...`). Not in the `_cs.tsv` or `_pip.tsv` outputs. I found no per-locus logs in the bucket, so it is **not recoverable** from the stored outputs. |
| SuSiEx | The `.summary`, `.cs` and `.snp` files hold no convergence field. `run_params.py` sets max_iter=100 and tol=1e-4. **Not recorded.** |
| MESuSiE | `_mesusie_config.tsv` and `_pip.tsv` only. **Not recorded.** |
| CARMA | `.rds`, `_pip.tsv` and `_outliers.tsv`. I did not open the `.rds`. No convergence log. **Not recorded.** |
| FINEMAP / RSparsePro | Not checked for a convergence flag. FINEMAP writes `.log_sss`, which I did not read. |

I opened the SuSiEx `.summary` file but only listed the others, so for MESuSiE, CARMA, FINEMAP and RSparsePro "not recorded" means "not in the stored output files", not "inspected and absent".

## Part 2: Pan-UKB platelets, AoU EUR LD (`~/work/panukb/fit/eur_aou/manuscript`)

843 loci. 164 stopped at 100 iterations (converged=FALSE) and 679 converged (median 7 iterations).
All have sigma2 = 1 (residual variance not estimated). `check_prior_retry` is FALSE for all 843.

### 2a. Converged vs unconverged

| | unconverged (164) | converged (679) |
|---|---|---|
| variants, median | 3999.5 | 1703 |
| region width bp, median | 682,419 | 277,457 |
| max abs z, median | 10.31 | 6.75 |
| s, median | 0.0500 | 0.0235 |
| kriging outliers, median (mean) | 1 (2.11) | 0 (0.59) |
| share with at least one kriging outlier | 73.2% | 35.8% |
| max abs kriging deviation, median | 24.5 | 11.3 |
| SLALOM suspicious flag | 40.9% | 15.8% |
| credible sets, median | 7 | 1 |
| check_prior_retry | 0% | 0% |

Unconverged loci are larger, have larger z and larger s, more kriging outliers and more credible sets. These variables are correlated with each other, and I did not separate them.
Credible-set count is an outcome of the fit, not an independent predictor.
Tables: `compare_converged_vs_not.tsv`, `per_locus_fit_diagnostics.tsv`.
The mean columns on the `*_frac` rows of `compare_converged_vs_not.tsv` are copies of the median columns.

### 2b. Refits with `track_fit=TRUE`

Sample: 55 unconverged loci have fewer than 3,000 variants. I drew 5 at random with `random_state=1`: chr9_117595562, chr2_60528843, chr19_49049665, chr1_236637145 and chr11_122299638 (796 to 1941 variants).
Call: `susie_rss(z, R, n=407992, L=10, coverage=0.95, min_abs_corr=0.1, max_iter=100, track_fit=TRUE)` in susieR 0.14.2, same inputs as the manuscript fit.
Check: all 5 reproduce the manuscript fit (100 iterations, not converged, PIPs agree to under 5e-7).
Note on the trace: in susieR `trace[[i]]` is the state at the start of iteration i. I realigned it so row k is the state after iteration k, matching `elbo[k]`.

**ELBO.** In all 5 loci it rises monotonically: 0 decreasing steps in 99. No oscillation and no fall.
It is still rising at iteration 100, and the per-iteration gain at the end is far above the 1e-3 tolerance:

| locus | ELBO gain per iteration at iter 100 | total gain over 100 iterations |
|---|---|---|
| chr9_117595562 (796) | 1.15 | 1717 |
| chr2_60528843 (1153) | 0.078 | 592 |
| chr19_49049665 (1854) | 0.081 | 336 |
| chr1_236637145 (1885) | 11.2 | 3384 |
| chr11_122299638 (1941) | 16.9 | 6132 |

**Top-alpha variant per effect.** There are 126 changes of an effect's top variant across the 5 loci. 111 are in iterations 2 to 20, 15 in iterations 21 to 100, and only 3 after iteration 50 (all chr2). Changes between early iterations partly reflect near-uniform alpha at the start, so I would not read much into them.
Swap pairs are mostly not LD neighbours: 72% have |r| < 0.2, 24% have |r| > 0.8, and 37% are more than 50 kb apart. chr19 and chr1 are the exception, with median |r| of 0.92 and 0.70. Only 2 of the 126 changes involve a kriging outlier.
So effects jump between distant, unrelated variants early on. They do not trade places across the whole run.
Table: `part2b_swap_events.tsv`.

**What the effects look like at iteration 100** (`part2b_final_effects.tsv`, `part2b_final_top_pairs_highLD.tsv`):
- Several effects sit on the same few variants. chr9: 10 effects on 4 variants, 5 of them on one indel and 3 on another. chr11: 10 effects on 3 variants.
- Those variants are in near-perfect LD but have very different z:
  - chr11: r = 0.999 between |z| 6.95 and |z| 1.02, with V between 0.17 and 0.32 for 9 of the 10 effects.
  - chr9: r = 0.994 to 0.997 between |z| 4.60 and |z| 0.06 to 0.10.
  - chr1: r = 0.998 between z = -6.10 and z = -0.28.
  - chr2: r = -0.94 between z = 5.28 and z = -0.24.
- chr19 differs. Its 8 variants are in high LD (r 0.73 to 0.99) with z all of the same sign, 6 to 8, apart from one indel (z = -0.55) carrying 3 effects.
  Its ELBO gain is the smallest (0.08 per iteration), so it is the nearest to stopping.

Kriging does not flag these variants, with one exception: in chr1 a variant carrying an effect (1:236805893, effect 2) is the locus's single kriging outlier. chr9, chr2 and chr11 have no kriging outliers at all, so the discordant pairs above are not caught by it.
The pattern fits discordant z and LD: pairs of variants that the LD says are nearly the same signal but whose z differ a lot. With the residual variance fixed at 1, the model seems to keep adding opposing effects there. That is my reading of the numbers. I did not test it.

**Refit without kriging outliers.** Only 2 of the 5 loci have a kriging outlier.
- chr19 (1 outlier, 19:49246487, z = -2.0, r with the lead 0.06): the refit with 1853 variants stops at 100 iterations, not converged. The ELBO trajectory is identical (gain 0.081 per iteration at the end).
- chr1 (1 outlier, 1:236805893, z = -3.0, deviation -21.8): the refit with 1884 variants also stops at 100 iterations, not converged (gain 10.2 per iteration at the end).
- chr9, chr2 and chr11 have no kriging outliers. Removing them changes nothing, so I did not run a refit for them.

So removing the kriging outliers did not make any of the loci I could test converge.

### Limits

- n = 5 loci, picked at random from 55. It is not a representative sample of the 164.
- I did not run longer fits, so I cannot say how many iterations convergence would need.
- I did not test whether discordant z and LD causes the non-convergence.
