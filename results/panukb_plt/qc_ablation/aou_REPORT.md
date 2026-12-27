# AoU EUR, one QC filter at a time (Pan-UKB platelets): run report

Workbench prompt: `pipeline/prompts/aou_panukb_qc_ablation.md`. Definitions: `DESIGN.md`. Counts of 1-19 are written "<20".

## Run
- **Code:** `panukb-gnomad-eas-ld` at the merge of `4096bfc` (local HEAD `2db76bd`). Origin has since added `5789ca8`, which
  relaxes the `qc_ablation_fit.py` guard to accept 20 indels with flags but no `maf_gwas`. No locus hit that guard here
  (0 failed), so the fits are unaffected.
- **Machine:** 32 vCPU, 125 GB RAM, one node (the two Dataproc workers have 4 vCPU / 15.5 GB each and cannot see the LD, so unused).
- **Jobs and wall time (2026-12-25 15:22 to 2026-12-27 01:38, 34 h 15 min):**
  | phase | loci | jobs |
  |---|---|---|
  | small, p <= 8,000 | 787 | 8 |
  | tier 1, 8,000 < p <= 12,000 | 32 | 8 |
  | tier 2, 12,000 < p <= 20,000 | 18 | 3 |
  | tier 3, 20,000 < p < 30,000 | 5 | 2 |
  | tier 4, chr8_8038230_11945516_Plt (p = 32,660) | 1 | 1 (29,634 s) |
- The prompt's two-phase large run (`JOBS_LARGE` for all 56) was replaced by these tiers to stay under 70% of free memory.
  Same command, same seeds, resumable; nothing was refitted. No out-of-memory kill occurred.

## Reproduction (step 3)
6 of 6 reproduced (3 loci, `none` and `all`; max |dPIP| 1e-8).

## Pack (step 7)
Exit 0. All 21 configurations: 843 fitted, 0 failed, 0 missing. 21 files `{config}/eur_aou.tsv.gz`, header
`locus vkey pip cs converged`; copied to `$WORKSPACE_BUCKET/panukb/fit_abl_packed/`. No failed loci.

## Unconverged loci per configuration (of 843)
| config | n | config | n | config | n |
|---|---|---|---|---|---|
| none | 164 | only_ambig | 159 | loo_ambig | 23 |
| only_indel | 59 | only_multi | 161 | loo_indel | 36 |
| only_nowgs | 150 | only_paf10 | 50 | loo_nowgs | 24 |
| only_daf10 | 78 | only_info95 | 86 | loo_daf10 | 41 |
| only_info99 | 27 | only_maf01 | 153 | gen | <20 |
| gen_loo_ambig | <20 | gen_loo_indel | 48 | gen_loo_paf10 | 50 |
| gen_wgs | <20 | all (QC v1) | <20 | all_ambig40 | 22 |

`none` is in the expected 162-164 and `all` below 20 (expected 15).

## Which frequency does AoU support? (step 6)
Variants where the imputed and WGS frequencies of UK Biobank disagree by more than 0.1; AoU frequency is closer to:
| type | shared | discordant | closer to WGS | closer to imputed | within 0.05 of WGS | within 0.05 of imputed | neither |
|---|---|---|---|---|---|---|---|
| SNP | 2,370,926 | 751 | 616 (82.0%) | 135 (18.0%) | 593 (79.0%) | 110 (14.6%) | 48 (6.4%) |
| indel | 139,555 | 1,783 | 1,609 (90.2%) | 174 (9.8%) | 1,595 (89.5%) | 133 (7.5%) | 55 (3.1%) |

AoU supports the WGS frequency, for SNPs (82.0%) about as much as gnomAD (83.6% of 2,049) and for indels (90.2%) far more
than gnomAD (48.7% of 6,204). Full rows: `af_triangulation_eur_aou.tsv`.

## Unexpected
- Slower than projected: the small phase took 5 h and the 56 large loci about 29 h; one single-threaded R fit on the
  p = 32,660 locus took 8.2 h while 31 cores sat idle.
- Memory per fit was below the 50 x p^2 estimate (about 35 GB resident at p = 32,660).
