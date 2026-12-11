# BBJ second example on AoU EAS LD: run report and first look

Run of `pipeline/run_bbj_aou.sh` (check, pilot, build, fit, checks, export) on the All of Us Researcher Workbench,
Hail cluster, branch `panukb-gnomad-eas-ld` at `f81e37a`, 9-11 Dec 2026. 245 autosomal BBJ regions, AoU v9 ACAF
splitMT, 12,374 EAS samples. No LD, genotype or sample file left the Workbench; this directory holds statistics only.

## Stage results

| stage | result |
|---|---|
| check | ok |
| pilot | PASS at all 3 loci: PSD (min eigenvalue about -2e-7); median row correlation with Pan-UKB EAS 0.985 / 0.984 / 0.978 for IS / Plt / COPD (pooled 0.981); `pilot_acceptance.csv` |
| build | 245 of 245 regions |
| fit | 245 regions fitted in both modes (`kanai`, `erv_false`); 0 `NOT FITTED` |
| checks | 245 regions |
| export | `bbj_eas_aou_results.tar.gz` (112 MB) in the workspace bucket; no LD or sample files in it |

## Run notes

- The `build` stage segfaulted twice, in `chr4_51436212_59265816_Plt` (22,053 variants, the largest region), right
  after the Hail extraction. Cause: the Hail cluster's python (`/opt/conda/default`, numpy 2.0.2) corrupts the heap in
  `corr()` with 4 BLAS threads at about 22k variants (`double free or corruption`, reproduced on synthetic
  genotypes; fine with 1 thread, and fine with numpy 2.4.6 in `finemap_env`). Fix used, no code change: rerun with
  `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1` (the script reads both). The stage resumes. The first 169 regions were built
  at 4 threads, before the crash; the crash is memory corruption, not a wrong answer, and the pilot at 4 threads matched
  Pan-UKB at about 0.98. Other regions above about 18k variants may be exposed to the same bug at 4 threads.
- `~/envs/finemap_env` was built from `environment/finemap_env.yml`. The MultiSuSiE pip step failed (git checkout) and
  had replaced conda's numpy; numpy was reinstalled from conda. MultiSuSiE is absent; this run does not use it.
- Run with `PYTHONNOUSERSITE=1` (a stray `dateutil` in `~/.local` breaks pandas in the env otherwise).
- `checks` ran at `JOBS=4` and took about 3.7 hours; the machine had 32 cores and about 60% idle CPU. The cost is the
  cubic eigendecompositions in `estimate_s_rss` and `kriging_rss`. Memory (about 15-20 GB per 22k-variant job) is the limit
  on raising `JOBS`.

## First look (not the scoring of `analyses/score_bbj.py`, which has not been run on this fit)

`analyses/bbj_aou_vs_published.py`, `erv_false` mode, compared with BBJ's published in-sample SuSiE (Kanai 2021) on
the variants both carry. Per-region values: `per_region_vs_published.csv`.

- Every AoU variant is in the published region; the panel carries a median 64% of the published variants.
- PIP Pearson r per region: median 0.94 (IQR 0.77-0.985). Lead variant identical in 163 of 245 regions.
- 95% CSs: 326 published, 406 AoU; 281 of the 326 published CSs (86%) share a variant with an AoU CS. Equal CS count in
  183 regions; published CS but no AoU CS in 8 regions, the reverse in 6.
- PIP > 0.9: 38 published, 107 AoU, 32 both. The AoU fit is more confident than the in-sample fit.
- Weakest agreement is in T2D and Plt (median PIP r 0.92 and 0.94; lead identical in 59% and 66%). The five lowest-r
  regions (r 0.01-0.16) all have an AoU variant at PIP 1.0 against a published maximum of 0.10-0.30, and up to 9 AoU CSs
  against 1-3.
- `checks`: `s` median 0.012 (max 0.19, `chr12_108863663_114909176_Plt`); kriging outliers median 2 per region
  (max 12); SLALOM flags outliers in 31 regions, more than 10 in four: `chr2_101474129_104474129_Asthma` (69),
  `chr12_108863663_114909176_Plt` (46), `chr6_51150185_54150185_Plt` (33), `chr7_127760507_130760507_Plt` (31).
- Across regions, PIP r with the published fit correlates with `s` (Spearman -0.35), kriging outliers (-0.17) and SLALOM
  outliers (-0.16). The five worst regions individually do not stand out on these checks. A cause for their PIP-1.0
  calls is not established; the missing 36% of published variants and the sample difference are untested candidates.

Not done: the `kanai` mode comparison, `score_bbj.py`, `bbj_checks_eval.py`.

## Files

`fit/{erv_false,kanai}/<locus>.tsv.gz` per-variant BBJ beta/se/z, PIP and credible-set label; `fit/<mode>/<locus>.fit.txt` SuSiE
convergence line; `fit/checks/<locus>.summary.tsv` per-region `s`, kriging and SLALOM summaries;
`filter_counts_per_locus.csv` variant-filter counts (the EAS allele-frequency min/max columns are dropped); `pilot_acceptance.csv`.
No LD matrices, genotypes or sample IDs.
