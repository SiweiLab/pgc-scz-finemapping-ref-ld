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
1. General (Figure 1b): none > GWAS-panel frequency check > SNPs only > no A/T or C/G (`gen`) > UKB WGS checks (`gen_wgs`).
2. UK Biobank only: SNPs, no A/T or C/G > imputed-WGS frequency check (`loo_nowgs`) > present in WGS (`all` = QC v1).

`gen_wgs` against `gen` tests whether the UKB-only checks add anything to what other users can do. `paf10` can do little
for GCTB, which shares UKB's imputation and so its frequency errors.

## Panel factors
| factor | how it is isolated | where | status |
|---|---|---|---|
| panel size | AoU EUR downsampled | AoU only (needs genotypes) | planned |
| ancestry match | AoU EUR with a growing share of other ancestries, same n | AoU only | planned |
| PC-adjusted LD | AoU EUR, 16 PCs regressed out, QC v1 | AoU only | done: concordance unchanged |
| variant coverage | in-sample LD limited to each panel's variants | Randi | done |
| LD range | in-sample LD cut at 1 Mb (gnomAD) or at GCTB blocks | Randi | done |

AoU-only factors are measured within AoU (AoU against AoU with one change), never against another panel.
Factors that need genotypes can't be changed for gnomAD or GCTB.

## Diagnostics
s, kriging, SLALOM, convergence, disagreement between panels: `../qc1/discordance/`. The 500-iteration refit is a
fitting setting, not a filter: concordance unchanged.

## Scoring (`analyses/score_qc_ablation.py`)
Both sides always get the same filter (decided 2026-12-25).
- **Which filter helps:** matched benchmark, the in-sample fit redone with the panel's filter, so only the LD differs.
- **How panels compare:** the same QC on both the panel and the benchmark: all filters (`gen_wgs`, main) or QC v1.
- **What a filter costs:** the share of in-sample signals it removes, reported next to its score.
- The fixed QC v1 benchmark is not used to judge filters: it also penalises a different variant set. In-sample LD itself
  scores AUPRC 0.83 against it without QC, 0.86 with indels dropped, 0.28 with INFO >= 0.99.
- Within a panel, every configuration is scored on the same loci: those of the 843 with a benchmark credible set under
  every configuration. The INFO and MAF filters leave many loci without one: 825 loci without those three filters (main),
  769 with them (used for the INFO and MAF rows).
- Changes from `none` and `all` with paired bootstrap CIs over loci, also for odd and even chromosomes separately.

## Results (825 loci; INFO and MAF rows 769; figures and legends: `FIGURE_LEGENDS.md`)
Change in AUPRC from no QC, matched benchmark (`qc_ablation_825loci.csv`, `qc_ablation.csv`), and in-sample signals removed:

| filter | AoU | gnomAD | GCTB | signals removed |
|---|---|---|---|---|
| GWAS vs panel frequency | +0.225 | +0.126 | 0 | <1% |
| no indels | +0.235 | +0.108 | +0.008 | 10% |
| no A/T, C/G | +0.016 | +0.009 | -0.005 | 14% |
| imputed vs WGS frequency (UKB only) | +0.148 | +0.061 | +0.001 | <1% |
| present in WGS (UKB only) | +0.066 | +0.055 | +0.024 | 8% |
| MAF >= 1% (769) | +0.019 | +0.024 | +0.047 | 13% |
| INFO >= 0.95 (769) | +0.154 | +0.094 | +0.092 | 20% |
| INFO >= 0.99 (769) | +0.376 | +0.294 | +0.117 | 51% |

AUPRC with no QC > all filters: AoU 0.276 > 0.767, gnomAD 0.154 > 0.497, GCTB 0.739 > 0.775.

Where the rest is lost, all filters on both sides (`panel_factors_gen_wgs.csv`; QC v1: `panel_factors.csv`). Missing variants
are counted first; "different LD" is the remainder, whatever its cause:

| panel | AUPRC | missing variants | different LD | different LD, QC v1 |
|---|---|---|---|---|
| GCTB | 0.775 | 0.119 | 0.106 | 0.106 |
| AoU | 0.767 | 0.056 | 0.177 | 0.219 |
| gnomAD | 0.497 | 0.237 | 0.266 | 0.300 |

In-sample LD with one cut, at the loci it changes: 1 Mb 0.53 (99 loci), GCTB blocks 0.80 (203 loci).

### PolyFun, locus groups, WGS z (added 2026-12-30)
PolyFun (UKB, ~337k British; `*_polyfun*.csv`): 822 of 843 loci fit in one of its 3 Mb windows. On the 804 loci shared by all
panels, all filters: PolyFun 0.907 (missing variants 0.083, different LD 0.009), GCTB 0.797, AoU 0.786, gnomAD 0.543. It has no
allele frequencies, so the GWAS vs panel frequency check can't be run for it.

Locus groups (AUPRC, all filters; uncut / crosses a GCTB block, <= 1 Mb / > 1 Mb): GCTB 0.851 / 0.766 / 0.638,
AoU 0.807 / 0.828 / 0.649, gnomAD 0.617 / 0.601 / 0.259.

Genotype source (`wgsz_by_panel.csv`, `analyses/score_wgsz.py`; QC v1, 716 loci): each z scored against that z with Pan-UKB LD.

| panel | imputed z | WGS z |
|---|---|---|
| PolyFun | 0.904 | 0.916 |
| GCTB | 0.788 | 0.763 |
| gnomAD (WGS) | 0.489 | 0.497 |

gnomAD's gap to GCTB changes by +0.033 (-0.017 to 0.079) and to PolyFun by -0.005 (-0.054 to 0.039): no detectable gain from
matching a WGS panel to a WGS GWAS after QC v1. Caveat: the WGS-z reference itself uses imputed LD, and AoU isn't tested yet.
