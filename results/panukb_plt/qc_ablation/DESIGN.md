# Filters and factors: what influences recovery of in-sample signals

Pan-UKB platelets, SuSiE-RSS, benchmark = Pan-UKB z with Pan-UKB in-sample LD. Decided 2026-12-25: every comparison uses
the original 843 loci. Variants are dropped, loci are never re-defined (the re-clumped 833-locus QC v2 is retired as a
comparison; its variant rule is tested on the 843 loci as `all_ambig40`).

- **Filter:** drops variants. The user can apply it to any panel. The in-sample benchmark is refitted with the same filter.
- **Panel factor:** a property of the reference LD. The variants and z stay the same.
- **Diagnostic:** flags a locus after fitting. It changes nothing by itself.

## Filters (`pipeline/qc_ablation_fit.py`)
| filter | rule | who can use it |
|---|---|---|
| `indel` | SNPs only | anyone |
| `ambig` | drop A/T and C/G SNPs (`ambig40`: only MAF >= 0.4) | anyone |
| `paf10` | drop \|MAF GWAS - MAF panel\| > 0.1 | anyone with GWAS frequencies and an ancestry-matched panel |
| `multi` | drop positions with more than one variant | anyone |
| `info95`, `info99` | imputation INFO | anyone whose GWAS reports INFO |
| `maf01` | MAF >= 1% | anyone |
| `daf10` | drop \|AF imputed - AF WGS\| > 0.1 | UK Biobank only |
| `nowgs` | drop variants absent from UKB WGS | UK Biobank only |

Being present in the panel is always required: a variant without reference LD can't be fitted.

Each filter alone; the general set (`gen` = indel + ambig + paf10) and QC v1 without each filter; and in order:
1. General: none > SNPs only > no A/T or C/G > GWAS-panel frequency check (`gen`) > UKB WGS checks (`gen_wgs`).
2. UK Biobank only: SNPs, no A/T or C/G > imputed-WGS frequency check (`loo_nowgs`) > present in WGS (`all` = QC v1).

`gen_wgs` against `gen` tests whether the UKB-only checks add anything to what other users can do. `paf10` can do little
for GCTB, which shares UKB's imputation and so its frequency errors.

## Panel factors
| factor | how it is isolated | where | status |
|---|---|---|---|
| panel size | AoU EUR downsampled | AoU only (needs genotypes) | planned |
| ancestry match | AoU EUR with a growing share of other ancestries, same n | AoU only | planned |
| PC-adjusted LD | AoU EUR, 16 PCs regressed out, QC v1 | AoU only | done: concordance unchanged |
| variant coverage | in-sample LD limited to each panel's variants | Randi | planned |
| LD range | in-sample LD cut at 1 Mb (gnomAD) or at GCTB blocks | Randi | planned |

AoU-only factors are measured within AoU (AoU against AoU with one change), never against another panel.
Factors that need genotypes can't be changed for gnomAD or GCTB.

## Diagnostics
s, kriging, SLALOM, convergence, disagreement between panels: `../qc1/discordance/`. The 500-iteration refit is a
fitting setting, not a filter: concordance unchanged.

## Scoring (`analyses/score_qc_ablation.py`)
Both sides always get the same filter (decided 2026-12-25).
- **Which filter helps:** matched benchmark, the in-sample fit redone with the panel's filter, so only the LD differs.
- **Which panel is best:** QC v1 on both the panel and the benchmark.
- **What a filter costs:** the share of in-sample signals it removes, reported next to its score.
- The fixed QC v1 benchmark is not used to judge filters: it also penalises a different variant set. In-sample LD itself
  scores AUPRC 0.83 against it without QC, 0.86 with indels dropped, 0.28 with INFO >= 0.99.
- Within a panel, every configuration is scored on the same loci: those of the 843 with a benchmark credible set under
  every configuration.
- Changes from `none` and `all` with paired bootstrap CIs over loci, also for odd and even chromosomes separately.
