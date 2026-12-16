# AoU EUR, first QC refit (primary analysis): LD-mismatch measures and a non-convergence test

Summary rows and PIP tables only. No LD, genotypes or sample IDs.

## Commit used
- Pipeline: `origin/panukb-gnomad-eas-ld` at **61ff3ec**, run from a separate worktree.
- One local, uncommitted edit to `pipeline/bbj_fit.py` for the iter500 refit: the line
  `Z_INPUT = os.environ.get("Z_INPUT", "neale")` was added.
  Commit `ce67c5d` ("Drop BBJ, FinnGen and Kanai-UKBB from scope") removed that definition but left the uses at
  `bbj_fit.py` lines 68 and 78, so `bbj_fit.py` at 61ff3ec stops with `NameError: name 'Z_INPUT' is not defined`.
  "neale" is the old default, and the original 843-locus fits used it. **The definition needs restoring on
  `panukb-gnomad-eas-ld`.**
- The fits in `fit_qc` (the 100-iteration fits) are those of `aou-eur-panukb-qc-results`.

## Wall times (UTC, 2026-12-15 to 12-16)
| step | wall time |
|---|---|
| checks (s, kriging, SLALOM) | 21:40:08 to 00:09:54, 2 h 30 min |
| features, single process | 21:40 to about 02:03, 349 loci done, then stopped |
| features, 6 parallel chunks of the other 494 loci (2 threads each) | 02:02 to 02:28, 26 min |
| iter500 refit of the 15 loci (2 jobs) | 00:10:00 to 03:52:07, 3 h 42 min |

The first iter500 launch crashed within seconds on the `Z_INPUT` error above, and was relaunched at 00:10 after the edit.
The longest iter500 locus was `chr3_46663120_52861172_Plt` at 7,332 s.

## Rows per output, failures
| output | rows | failed loci |
|---|---|---|
| `checks/*.summary.tsv` | 843 (one file per locus) | 0 |
| `features_eur_aou.tsv` | 843, all unique, none missing | 0 |
| `iter500/eur_aou/manuscript/` | 15 `.tsv.gz` and 15 `.fit.txt`; `s.tsv` has 15 rows | 0 |

The checks log lists `ok` for every region. No log showed an error. Features was run as one process and then as 6 chunks
with separate output files, which were concatenated (the single-process rows first). The merged file was checked
for 843 unique loci.

## Feature summaries (843 loci)
- `coverage`: median 0.947.
- `dmaf_max_sig`: median 0.0192; populated for 842 of 843. The one NaN is `chr2_53665906_53765906_Plt`, which has no
  significant variants (`n_sig` = 0). So it is not all NaN.
- `min_eig`: median -1.1e-8; NaN for 60 loci. The cause was not checked.
- `dR_max_sig` and `dR_med_sig` are NaN for every locus, because the script computes them only with `--insample-ld-root`,
  which this run did not pass.

## Non-convergence test: 15 loci, 100 vs 500 iterations
Credible sets (CS) are the distinct non-negative `cs` labels in the PIP table.

| locus | niter @100 | conv @100 | CS @100 | niter @500 | conv @500 | CS @500 |
|---|---|---|---|---|---|---|
| chr11_122299638_122633684 | 100 | FALSE | 5 | 500 | FALSE | 5 |
| chr11_123470_664864 | 100 | FALSE | 9 | 139 | TRUE | 9 |
| chr17_33711168_34437848 | 100 | FALSE | 8 | 483 | TRUE | 10 |
| chr18_20243019_21757575 | 100 | FALSE | 10 | 123 | TRUE | 10 |
| chr1_171179508_172652510 | 100 | FALSE | 9 | 500 | FALSE | 9 |
| chr1_234675135_234815256 | 100 | FALSE | 5 | 194 | TRUE | 4 |
| chr1_77938959_78766854 | 100 | FALSE | 10 | 127 | TRUE | 10 |
| chr1_92312649_94156148 | 100 | FALSE | 7 | 470 | TRUE | 7 |
| chr20_61972739_62477114 | 100 | FALSE | 5 | 500 | FALSE | 5 |
| chr3_46663120_52861172 | 100 | FALSE | 8 | 499 | TRUE | 8 |
| chr4_6688289_7179891 | 100 | FALSE | 7 | 224 | TRUE | 7 |
| chr5_122600778_122942586 | 100 | FALSE | 3 | 206 | TRUE | 3 |
| chr6_134703830_136269886 | 100 | FALSE | 8 | 500 | FALSE | 9 |
| chr7_124338204_124943698 | 100 | FALSE | 5 | 500 | FALSE | 5 |
| chr7_50763338_50932700 | 100 | FALSE | 9 | 106 | TRUE | 9 |

- **10 of 15 converge** with a 500-iteration cap; 5 still do not (niter = 500).
- Credible sets: 108 in total at 100 iterations, 110 at 500. Three loci change: chr17_33711168 (8 to 10),
  chr1_234675135 (5 to 4), chr6_134703830 (8 to 9, still unconverged). The other 12 are unchanged.
- Two of the ten that converge do so at 483 and 499 iterations, close to the cap.

## Unexpected
- The `Z_INPUT` bug in `bbj_fit.py` at the branch tip (see above).
- The `dR_*` columns are empty by design for this command.
- The single-process features run was slow (about 55 loci per hour); splitting the remaining loci across 6 processes took 26 min.
