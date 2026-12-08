# SuSiEx with public LD panels (run on the All of Us Workbench, 2026-12-08)

Branch `panukb-gnomad-eas-ld`. Joint EUR + EAS SuSiEx, noambig, `run_params.py` unchanged. Six LD pairs scored against the in-sample benchmark; `gctb` and `euraou` come from `results/susiex_eur_panel/`, the other four were fitted here. Summary tables only: no LD matrices, genotypes or sample IDs. Numbers are from `summary.csv`, `unsupported_calls.csv`, `s_vs_error.csv`, `check_*.csv` and `score.txt`.

## Checks
- **Sanity row:** `gctb` reads auprc 0.8723 and 112/122 recovered, as in the paper.
- **Reproduction:** primary pair (eur_gctb + eas_aou) refitted at 3 loci (chr12_29898169_29948269, chr3_36834083_36998583, chr8_38014506_38344506; 910 variants): max |dPIP| = 0, 0 unmatched.
- **Allele-sign check vs AoU, all 250 loci (`check_*.csv`):**

| panel | pairs | sign agreement (pooled) | min per-locus sign agreement | r (pooled) | flipped variants | non-finite |
|---|---|---|---|---|---|---|
| eur_panukb | 29,548,192 | 1.0000 | 1.000000 | 0.9985 | 0 | 0 |
| eur_gnomad | 28,500,489 | 1.0000 | 1.000000 | 0.9992 | 0 | 0 |
| eas_panukb | 25,973,469 | 1.0000 | 0.999711 | 0.9941 | 0 | 0 |
| eas_gnomad | 22,893,808 | 1.0000 | 0.999995 | 0.9968 | 0 | 0 |

  Four EAS loci have per-locus agreement just below 1 (eas_panukb: chr13_56254696_57477696, chr1_177082006_177428006, chr5_49406710_50161710; eas_gnomad: chr16_89387975_90079975); no variant is listed as flipped. Lowest per-locus r: eur_panukb 0.9433, eur_gnomad 0.9913, eas_panukb 0.9054, eas_gnomad 0.9528.
- **Loci fitted:** 250/250 for each of the four new pairs, FAILED=0; 193 loci have a benchmark credible set and are scored (176 span <= 1 Mb).

## Results, all 193 scored loci
`auprc_allpos` is the column to compare panels on: plain `auprc` does not penalise a panel for missing variants (they differ only for `euraou`, which lacks 3 positives).

| pair | EUR LD + EAS LD | loci | auprc_allpos | auprc | positives_seen | recovered/122 | fp50 | fp90 | extra_cs | median s EUR | median s EAS | AUPRC diff vs gctb, 95% boot CI | rec gained/lost | rec_p |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| gctb | eur_gctb + eas_aou | 193 | 0.8723 | 0.8723 | 389/389 | 112 | 2 | 2 | 3 | 0.0016 | 0.0035 | ref | ref | ref |
| euraou | eur_aou + eas_aou | 193 | 0.8386 | 0.8451 | 386/389 | 111 | 5 | 4 | 5 | 0.0008 | 0.0035 | [-0.116, 0.037] | 5 / 6 | 1.00 |
| gctb_panukb | eur_gctb + eas_panukb | 193 | 0.8942 | 0.8942 | 389/389 | 110 | 0 | 0 | 1 | 0.0016 | 0.0015 | [-0.039, 0.082] | 3 / 5 | 0.73 |
| panukb_panukb | eur_panukb + eas_panukb | 193 | 0.9190 | 0.9190 | 389/389 | 108 | 0 | 0 | 5 | 0.0013 | 0.0015 | [-0.017, 0.117] | 5 / 9 | 0.42 |
| gctb_gnomad | eur_gctb + eas_gnomad | 193 | 0.8709 | 0.8709 | 389/389 | 111 | 2 | 2 | 3 | 0.0016 | 0.0107 | [-0.044, 0.036] | 4 / 5 | 1.00 |
| gnomad_gnomad | eur_gnomad + eas_gnomad | 193 | 0.8024 | 0.8024 | 389/389 | 108 | 8 | 8 | 6 | 0.0013 | 0.0107 | [-0.159, 0.015] | 6 / 10 | 0.45 |

## Results, loci spanning <= 1 Mb (gnomAD stores no LD beyond 1 Mb)

| pair | EUR LD + EAS LD | loci | auprc_allpos | auprc | positives_seen | recovered/116 | fp50 | fp90 | extra_cs | median s EUR | median s EAS | AUPRC diff vs gctb, 95% boot CI | rec gained/lost | rec_p |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| gctb | eur_gctb + eas_aou | 176 | 0.8934 | 0.8934 | 356/356 | 107 | 2 | 2 | 2 | 0.0015 | 0.0033 | ref | ref | ref |
| euraou | eur_aou + eas_aou | 176 | 0.8928 | 0.9004 | 353/356 | 106 | 2 | 2 | 3 | 0.0007 | 0.0033 | [-0.066, 0.057] | 4 / 5 | 1.00 |
| gctb_panukb | eur_gctb + eas_panukb | 176 | 0.9153 | 0.9153 | 356/356 | 105 | 0 | 0 | 1 | 0.0015 | 0.0015 | [-0.044, 0.086] | 3 / 5 | 0.73 |
| panukb_panukb | eur_panukb + eas_panukb | 176 | 0.9411 | 0.9411 | 356/356 | 102 | 0 | 0 | 4 | 0.0013 | 0.0015 | [-0.023, 0.122] | 4 / 9 | 0.27 |
| gctb_gnomad | eur_gctb + eas_gnomad | 176 | 0.8951 | 0.8951 | 356/356 | 106 | 2 | 2 | 2 | 0.0015 | 0.0099 | [-0.043, 0.040] | 4 / 5 | 1.00 |
| gnomad_gnomad | eur_gnomad + eas_gnomad | 176 | 0.8459 | 0.8459 | 356/356 | 103 | 7 | 7 | 5 | 0.0012 | 0.0099 | [-0.130, 0.025] | 5 / 9 | 0.42 |

## Unsupported calls (PIP > 0.5, benchmark PIP <= 0.1; `unsupported_calls.csv`)
| pair | calls | loci (EAS s at locus) |
|---|---|---|
| gctb | 2 | chr12_29898169_29948269 (TMTC1; s 0.0758), both calls at TMTC1 |
| euraou | 5 | TMTC1; chr15_82425738_83817738 (x2); chr8_38014506_38344506; chr17_43463839_44888839 |
| gctb_panukb | 0 | |
| panukb_panukb | 0 | |
| gctb_gnomad | 2 | TMTC1 (s 0.0584), both calls at TMTC1 |
| gnomad_gnomad | 8 | TMTC1; chr15_82425738_83817738 (1.39 Mb); chr2_225276907_225475607; chr5_49406710_50161710 (x2); chr7_1827867_2344867 (x2); chr8_38014506_38344506 |

**TMTC1 (chr12_29898169_29948269)** is still called with gnomAD EAS (12:29935396_C_A, PIP 1.0, benchmark PIP 1.4e-9; also rs654825 in `gctb_gnomad`) and with AoU EAS. With Pan-UKB EAS it is not called (top PIPs 0.146 for `gctb_panukb`, 0.142 for `panukb_panukb`). The reason is that variant 12:29935396_C_A is **absent from the Pan-UKB EAS panel** (eas_panukb has 180 variants at this locus, none at 12:29935396; eas_aou and eas_gnomad carry it). So Pan-UKB cannot call it; this is missing coverage, not LD resolving the signal.

## s and agreement
Median s: EAS panel Pan-UKB 0.0015 < AoU 0.0035 < gnomAD 0.0107; EUR panel AoU 0.0008 < Pan-UKB 0.0013 = gnomAD 0.0013 < GCTB 0.0016 (`summary.csv`).
- Among the three pairs that share GCTB EUR, auprc_allpos is ordered by EAS s: gctb_panukb 0.8942 (s 0.0015) > gctb 0.8723 (0.0035) > gctb_gnomad 0.8709 (0.0107). The differences are small and all CIs include 0.
- The pairs with the panel's own EUR LD do not follow EUR s: panukb_panukb 0.9190 > euraou 0.8386 > gnomad_gnomad 0.8024, while median EUR s is 0.0013, 0.0008 and 0.0013.
- Per-locus Spearman of s with the max |PIP - benchmark PIP| per locus (`s_vs_error.csv`, 12 tests, 193 loci each): |rho| <= 0.145. The only nominal p < 0.05 is `gctb` with AoU EAS s (rho -0.145, p 0.045): negative, i.e. higher s with smaller error, not the expected direction, and not significant after correcting for 12 tests.

## Interpretation
- Agreement with the benchmark is concordance, not accuracy.
- Every bootstrap CI of the AUPRC difference from GCTB + AoU includes 0 (all loci and <= 1 Mb), and every recovery test has rec_p >= 0.27 (all loci: 0.42-1.00). **No difference was detected**; this does not show the panels are equivalent. The CIs are wide (0.08-0.17 across the five pairs, all loci).
- Point estimates: both Pan-UKB EAS pairs are higher than the primary (0.894, 0.919) with 0 unsupported calls, and gnomad_gnomad is lowest (0.802) with 8. Pan-UKB has fewer variants than the others (162k vs 173k variants in the fitted sets), so fewer chances for an unsupported call.
- Six pairs sharing panels are too few to establish that s predicts performance. The panel's cohort, size, covariate adjustment and variant set all change together with s, so panel size, source and s cannot be separated.
- The EAS GWAS is small, so the EAS panel may have little influence on the joint fit. Consistent with that: swapping only the EAS panel (gctb vs gctb_gnomad) changes AUPRC from 0.8723 to 0.8709 and recovery from 112 to 111 with the same 2 unsupported calls; swapping the EUR panel as well (gnomad_gnomad) changes more (0.8024, 8 unsupported calls). This is an observation across few pairs, not a tested effect.

## Unexpected or failed
- `environment/setup_env.sh` failed at the solver: `python-lz4 does not exist (perhaps a typo or a missing channel)` in `finemap_env.yml`. I did not edit it (suggested fix: `lz4` instead, or drop it; lz4 is already installed via pip). Instead SuSiEx was built from the pinned commit 1db2f58 as in step 3 of that script, and the pipeline ran on system `python3`, not `~/envs/finemap_env`. The refit check reproduces the committed PIPs exactly, so the results are comparable.
- gnomad_gnomad has an unsupported call at chr15_82425738_83817738 (1.39 Mb), where gnomAD LD is incomplete; the <= 1 Mb table excludes it.
- No locus failed to fit. No tolerance, threshold or script was changed.
