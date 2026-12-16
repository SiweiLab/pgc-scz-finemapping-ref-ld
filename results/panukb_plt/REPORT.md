# Pan-UKB platelet benchmark: does biobank reference LD replicate in-sample single-ancestry fine-mapping?

The single-ancestry example next to the SCZ multi-ancestry work. Benchmark: SuSiE-RSS on Pan-UKB EUR platelet z with
Pan-UKB EUR (in-sample) LD over 843 PGC3-rule loci, using the SCZ manuscript's SuSiE-RSS settings. Each reference panel
gets the same z and settings with its own LD. All numbers are in `report_tables.md`, which `report_tables.py`
rebuilds from the CSVs here. Don't copy numbers into this file.

## Panels
| source | panel | n | notes |
|---|---|---|---|
| `eur_aou` | All of Us EUR WGS | 267,101 | Workbench; matches the manuscript's AoU-267k |
| `eur_gctb` | GCTB UKB imputed | 10k | shares UKB imputation with the benchmark; block-diagonal LD (cross-block r = 0) |
| `eur_gnomad` | gnomAD v2.1.1 NFE genomes | 7,718 | no LD beyond 1 Mb |
| `eur_wgsz` | UKB WGS z with Pan-UKB LD | – | tests WGS z as an alternative benchmark (it is not usable); before QC in `manuscript/bench_ms_incs_wgsz*` (all WGS-matched variants, Randi `fit_wgsz`), QC v1 in `qc1/bench_qc_incs_wgsz*`, QC v2 in the `qc2/` sets |

## Analyses
- **Before QC** (`manuscript/`): all Pan-UKB variants. AoU and gnomAD fall far short of the benchmark. That's partly
  because UKB imputed v3 frequencies are wrong at some indels and SNPs, and the benchmark shares those errors. GCTB
  shares them too, so it looks almost in-sample.
- **Primary, QC v1** (`qc1/`): SNPs only, no A/T or C/G, present in UKB WGS (GCST90474501), |ΔAF| ≤ 0.1. That keeps
  2,135,681 of 2,970,242 variants. Original 843 loci; the in-sample benchmark refitted on the same variants. It matches
  the SCZ primary analysis (no palindromic SNPs).
- **Sensitivity, QC v2** (`qc2/`): keeps A/T and C/G SNPs with MAF < 0.4 and re-clumps to 833 loci. AUPRC doesn't go up.
- **Subsets** (suffixes): `_gws` still genome-wide significant after QC, `_624`/`_625` significant in both Pan-UKB and
  UKB WGS, `_allconv` every panel converged, `_iter500` the 15 unconverged AoU loci refitted with 500 iterations.
  `_dropunconv` (before QC, QC v1 and QC v2) keeps every locus, but a panel's unconverged fits make no calls, as if the
  analyst discarded them. Positives stay the same for every panel; the plot legends show converged loci per panel.
- **Discordance** (`qc*/discordance/`): which per-locus measures flag discordant loci (s, kriging, SLALOM, fit
  behaviour, data checks), as AUROC with a bootstrap CI.

## Definitions (`analyses/score_bbj.py`, same as SCZ Supp Fig 12)
- Regions: autosomal loci with a benchmark 95% CS that every panel fitted.
- Positives: variants in a benchmark 95% CS (`*_incs`, used throughout), or benchmark PIP > 0.1 (no suffix).
- Call: a member of one of the run's 95% CSs with PIP above the threshold. AUPRC runs over every positive, including
  variants the panel lacks.
- Recovered: a single-CS benchmark region (max PIP ≥ 0.1) where the run has exactly one CS with the same top variant.
- Unsupported call: in-CS PIP > 0.5 where the benchmark PIP is ≤ 0.1.
- Discordant locus: has an unsupported call, or a confident signal not recovered.
- The benchmark is not scored against itself (it would be 1 by construction). Tied recall points keep their highest
  precision (fixed 2026-12-15, commit 9ca6810).

## Layout
`{analysis}/{score set}/`: `summary_`, `comparisons_`, `per_trait_`, `pr_curve_`, `unsupported_`, `s_` and
`s_regions_{panel}_` CSVs (mode `manuscript`), plus a `.log` with the printed tables next to each set.
`qc*/discordance/`: `discordance_eval_manuscript.csv` (per measure) and `discordance_loci_manuscript.csv` (per locus).
`archive/kanai_settings/`: superseded runs with Kanai et al. settings (`kanai`, `erv_false`), kept for the record.
`miami_plt.*`: Pan-UKB vs UKB WGS platelet GWAS.

Participant-level data, LD and fit trees stay outside git, in `~/work/panukb_plt` (laptop), Randi scratch and the Workbench.

## Regenerate
- Scores and discordance tables: `bash run_scores.sh` (every command, about 5 min). Once the AoU QC1 branch lands,
  `bash analyses/ingest_aou_qc1.sh` adds the AoU checks and features and the `_iter500` sets.
- Inputs: s, kriging and SLALOM summaries come from Randi (`bbj_checks_slurm.sh`) and the Workbench;
  per-locus features from `pipeline/panel_locus_features.py`.
- Tables: `python3 report_tables.py > report_tables.md`.
- Figures: `bash figures/make_panukb_plots.sh` writes `figures/output/panukb_{before,after}_qc_{pr,s}.png` (gitignored):
  precision-recall and exact recovery for all four arms (unconverged fits make no calls; converged/total in the
  legend), and s by arm and convergence (Mann-Whitney U, converged vs unconverged). After QC = QC v1.
- Manuscript text draft: `manuscript_text_draft.md`.

## AoU QC1 checks (ingested 2026-12-16)
From branch `aou-eur-panukb-qc1-checks` (8824409; prompt `pipeline/prompts/aou_panukb_qc1_checks.md`) via
`analyses/ingest_aou_qc1.sh`. The Workbench report is `qc1/aou_qc1_REPORT.md`. The 500-iteration refit is in
`qc1/iter500_loci.csv` and the `_iter500` score sets: 10 of the 15 unconverged AoU loci converge, but all 15 stay
discordant with the same unsupported calls, so more iterations don't fix them. Still empty for AoU: `dR_*`, which needs
the in-sample LD on the Workbench and is a benchmark-only reference anyway.
