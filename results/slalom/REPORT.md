# SLALOM check across seven LD panels (run on the All of Us Workbench, 2026-12-08)

Branch `panukb-gnomad-eas-ld`, code `analyses/slalom.py` (commit e857f54), run unchanged: lead = largest |z| per ancestry and panel; outlier = r^2 to lead > 0.6 and -log10 P > 4 (DENTIST-S); a locus with any outlier is "suspicious". No fine-mapping refitted; thresholds, lead rule and loci not changed. Summary tables only (no LD matrices, genotypes or sample IDs). `report_tables.py` recomputes every table below from `slalom_loci.csv`, `slalom_outliers.csv` and `results/susiex_panels/unsupported_calls.csv`, using `benchmark()`, `load()`, `recovered()` and `s_table()` from `score_susiex_panels.py`. "193" = the loci with a benchmark credible set. A pair counts a locus as flagged if it is flagged in either ancestry; the s flag is s > 0.01 in either ancestry's panel.

## Sanity checks (all passed)
- `slalom_loci.csv` has 1,750 rows (250 loci x 7 panels), no duplicates; no locus failed.
- TMTC1 (chr12_29898169_29948269): 12:29935396_C_A is flagged with eas_aou (-log10 P 11.8), eas_gnomad (13.1) and eur_gnomad (32.3); also with eur_aou (34.5). eur_panukb and eas_panukb flag nothing there (the variant is not in either panel).

loci with a benchmark CS: 193; confident loci: 122; rows in slalom_loci.csv: 1750

## Per panel

| panel      |   suspicious_of_250 |   suspicious_of_193 |   flagged_variants_250 |   flagged_variants_193 | lead_absz_lt4_of_250   | lead_absz_lt4_of_193   |
|:-----------|--------------------:|--------------------:|-----------------------:|-----------------------:|:-----------------------|:-----------------------|
| eur_gctb   |                  17 |                  16 |                     58 |                     57 |                        |                        |
| eur_aou    |                  11 |                  10 |                     24 |                     23 |                        |                        |
| eur_panukb |                  23 |                  19 |                    110 |                    105 |                        |                        |
| eur_gnomad |                   7 |                   6 |                      7 |                      6 |                        |                        |
| eas_aou    |                  25 |                  19 |                    120 |                     77 | 198                    | 148                    |
| eas_panukb |                  29 |                  21 |                    106 |                     72 | 199                    | 149                    |
| eas_gnomad |                  27 |                  20 |                    167 |                    138 | 198                    | 148                    | 

## Per LD pair (193 loci; flagged = in either ancestry)

| pair          |   loci_with_unsupported_call |   slalom_flagged |   slalom_flagged_with_unsupported | slalom_share_with_unsupported   |   s_gt_0p01_flagged |   s_flagged_with_unsupported | s_share_with_unsupported   |
|:--------------|-----------------------------:|-----------------:|----------------------------------:|:--------------------------------|--------------------:|-----------------------------:|:---------------------------|
| gctb          |                            1 |               33 |                                 1 | 1/33                            |                  27 |                            1 | 1/27                       |
| euraou        |                            4 |               24 |                                 3 | 3/24                            |                  28 |                            3 | 3/28                       |
| gctb_panukb   |                            0 |               36 |                                 0 | 0/36                            |                   7 |                            0 | 0/7                        |
| panukb_panukb |                            0 |               39 |                                 0 | 0/39                            |                   6 |                            0 | 0/6                        |
| gctb_gnomad   |                            1 |               31 |                                 1 | 1/31                            |                 104 |                            1 | 1/104                      |
| gnomad_gnomad |                            6 |               23 |                                 3 | 3/23                            |                 102 |                            5 | 5/102                      | 

## Unsupported calls: locus flagged, and the variant's status in each ancestry's panel

| pair          | locus                    | variant         |   pip | locus_flagged   | EUR_panel   | EUR_status                                | EAS_panel   | EAS_status                                |
|:--------------|:-------------------------|:----------------|------:|:----------------|:------------|:------------------------------------------|:------------|:------------------------------------------|
| euraou        | chr12_29898169_29948269  | 12:29935396_C_A | 1     | True            | eur_aou     | FLAGGED (r2 0.90, -log10P 34.5)           | eas_aou     | FLAGGED (r2 0.79, -log10P 11.8)           |
| euraou        | chr15_82425738_83817738  | rs71412256      | 1     | True            | eur_aou     | FLAGGED (r2 0.87, -log10P 34.6)           | eas_aou     | r2 to lead 0.04 <= 0.6                    |
| euraou        | chr8_38014506_38344506   | rs11779986      | 1     | True            | eur_aou     | FLAGGED (r2 0.81, -log10P 19.6)           | eas_aou     | FLAGGED (r2 0.70, -log10P 6.3)            |
| euraou        | chr17_43463839_44888839  | rs552965964     | 0.998 | False           | eur_aou     | r2 to lead 0.00 <= 0.6                    | eas_aou     | not in LD panel                           |
| euraou        | chr15_82425738_83817738  | rs803747        | 0.54  | True            | eur_aou     | mismatch too small (r2 0.90, -log10P 0.4) | eas_aou     | r2 to lead 0.04 <= 0.6                    |
| gctb          | chr12_29898169_29948269  | 12:29935396_C_A | 1     | True            | eur_gctb    | not in LD panel                           | eas_aou     | FLAGGED (r2 0.79, -log10P 11.8)           |
| gctb          | chr12_29898169_29948269  | rs654825        | 0.937 | True            | eur_gctb    | mismatch too small (r2 0.75, -log10P 0.1) | eas_aou     | mismatch too small (r2 0.84, -log10P 0.0) |
| gctb_gnomad   | chr12_29898169_29948269  | 12:29935396_C_A | 1     | True            | eur_gctb    | not in LD panel                           | eas_gnomad  | FLAGGED (r2 0.81, -log10P 13.1)           |
| gctb_gnomad   | chr12_29898169_29948269  | rs654825        | 1     | True            | eur_gctb    | mismatch too small (r2 0.75, -log10P 0.1) | eas_gnomad  | mismatch too small (r2 0.84, -log10P 0.0) |
| gnomad_gnomad | chr12_29898169_29948269  | 12:29935396_C_A | 1     | True            | eur_gnomad  | FLAGGED (r2 0.90, -log10P 32.3)           | eas_gnomad  | FLAGGED (r2 0.81, -log10P 13.1)           |
| gnomad_gnomad | chr15_82425738_83817738  | rs71412256      | 1     | True            | eur_gnomad  | FLAGGED (r2 0.79, -log10P 19.6)           | eas_gnomad  | r2 to lead 0.02 <= 0.6                    |
| gnomad_gnomad | chr2_225276907_225475607 | rs11898198      | 1     | False           | eur_gnomad  | r2 to lead 0.01 <= 0.6                    | eas_gnomad  | not in eas sumstats                       |
| gnomad_gnomad | chr5_49406710_50161710   | rs76071439      | 1     | False           | eur_gnomad  | r2 to lead 0.00 <= 0.6                    | eas_gnomad  | r2 to lead 0.01 <= 0.6                    |
| gnomad_gnomad | chr7_1827867_2344867     | rs4721294       | 1     | False           | eur_gnomad  | r2 to lead 0.02 <= 0.6                    | eas_gnomad  | r2 to lead 0.00 <= 0.6                    |
| gnomad_gnomad | chr8_38014506_38344506   | rs11779986      | 1     | True            | eur_gnomad  | r2 to lead 0.60 <= 0.6                    | eas_gnomad  | FLAGGED (r2 0.60, -log10P 4.2)            |
| gnomad_gnomad | chr7_1827867_2344867     | rs12540201      | 1     | False           | eur_gnomad  | r2 to lead 0.03 <= 0.6                    | eas_gnomad  | r2 to lead 0.03 <= 0.6                    |
| gnomad_gnomad | chr5_49406710_50161710   | rs188906064     | 0.94  | False           | eur_gnomad  | r2 to lead 0.02 <= 0.6                    | eas_gnomad  | not in LD panel                           | 

## Flagged loci where the benchmark has more than one credible set

| pair          |   flagged |   flagged_with_ncs_gt1 |   of_loci_with_ncs_gt1 |
|:--------------|----------:|-----------------------:|-----------------------:|
| gctb          |        33 |                      4 |                     18 |
| euraou        |        24 |                      3 |                     18 |
| gctb_panukb   |        36 |                      6 |                     18 |
| panukb_panukb |        39 |                      6 |                     18 |
| gctb_gnomad   |        31 |                      3 |                     18 |
| gnomad_gnomad |        23 |                      2 |                     18 | 

## Main pair (gctb = eur_gctb + eas_aou), top-variant recovery at the 122 confident loci

| | recovered | not recovered | recovery rate |
|---|---|---|---|
| flagged | 13 | 1 | 0.93 |
| unflagged | 99 | 9 | 0.92 |

Fisher exact p = 1 (odds ratio 1.18)

## Flagged variants with |r_to_lead| > 0.999 (428 of 592; full list: flagged_near_collinear.csv)

| panel      |   flagged_variants |   near_collinear |   infinite_nlog10p |   suspicious_loci |   loci_flagged_only_by_near_collinear |
|:-----------|-------------------:|-----------------:|-------------------:|------------------:|--------------------------------------:|
| eur_gctb   |                 58 |               37 |                  0 |                17 |                                     8 |
| eur_aou    |                 24 |                9 |                  0 |                11 |                                     1 |
| eur_panukb |                110 |               89 |                  0 |                23 |                                    15 |
| eur_gnomad |                  7 |                0 |                  0 |                 7 |                                     0 |
| eas_aou    |                120 |               64 |                 12 |                25 |                                    11 |
| eas_panukb |                106 |               92 |                  2 |                29 |                                    25 |
| eas_gnomad |                167 |              137 |                 60 |                27 |                                    10 | 

max |r_to_lead| among flagged variants: 1.000000; flagged variants with |r|>0.99: 522; with r^2 in (0.6, 0.9]: 29

Flagged near-collinear variants at unsupported-call loci (pair, locus, panel, variant, r, -log10P):
none

## Interpretation
- Agreement with the benchmark is concordance, not accuracy. There are 17 unsupported calls (12 pair-locus combinations at 7 distinct loci across the six pairs), and the same loci recur across pairs (TMTC1 in four pairs, chr15_82425738_83817738 and chr8_38014506_38344506 in two). The counts below describe what happened; they do not validate SLALOM.
- **What SLALOM caught:** the unsupported calls it flags at the variant level are at r^2 0.6-0.9 with the lead and -log10 P 4.2-34.6 (TMTC1 12:29935396_C_A, chr15 rs71412256, chr8 rs11779986), and none of them is a near-collinear variant. The main pair `gctb` has 1 unsupported-call locus (TMTC1) and SLALOM flags it (via eas_aou), as 1 of 33 flagged loci; s > 0.01 also flags it, as 1 of 27.
- **What it missed:**
  - Calls whose variant is nearly independent of the lead (r^2 <= 0.03) in every ancestry where it is present: in `gnomad_gnomad`, chr5 rs76071439, chr7 (two calls), and chr2 and chr5 rs188906064 on the side where they are present. SLALOM only tests variants in LD with the lead, so it cannot flag them. (chr15 rs71412256 is flagged through the EUR panel only; its EAS r^2 is 0.02-0.04.)
  - Variants absent from the panel or sumstats (chr17 rs552965964 not in eas_aou; chr5 rs188906064 not in eas_gnomad; chr2 rs11898198 not in the EAS sumstats). A panel that lacks a variant cannot flag it; that is not the same as clearing it.
  - Variants in LD with the lead but consistent with it (rs654825, r^2 0.75-0.84, -log10 P <= 0.1; rs803747, -log10 P 0.4): the mismatch is too small.
- **Specificity:** SLALOM flags 23-39 of 193 loci per pair. For `gctb_panukb` and `panukb_panukb` it flags 36 and 39 loci, none with an unsupported call (there are none), and s > 0.01 flags 7 and 6. For the gnomAD pairs s > 0.01 flags about 100 of 193 loci while SLALOM flags 31 and 23. The two statistics do not flag the same loci, and a flag does not say whether the LD or the GWAS statistics are wrong.
- **Near-collinear flags:** 428 of 592 flagged variants have |r to lead| > 0.999, where the statistic divides by almost zero and tiny errors in r can trigger a flag (60 eas_gnomad and 12 eas_aou variants have infinite -log10 P). In `eas_panukb`, 25 of the 29 suspicious loci are flagged only by such variants (`eur_panukb` 15 of 23, `eur_gctb` 8 of 17, `eas_gnomad` 10 of 27, `eas_aou` 11 of 25). Counts of suspicious loci per panel therefore mostly reflect near-duplicate variants rather than moderate mismatches. This is a description, not a change to the rule.
- **Power in EAS:** about 80% of loci (198-199 of 250) have an EAS lead with |z| < 4, where SLALOM has little power.
- **Second signals:** 2-6 of the 18 loci with more than one benchmark credible set are flagged, depending on the pair; SLALOM assumes one causal variant, so these may be real second signals.
- **Recovery (main pair, 122 confident loci):** top-variant recovery is 13/14 at flagged loci and 99/108 at unflagged loci (Fisher p = 1). No association between flagging and recovery was detected, from small numbers.

## Unexpected or failed
- No locus failed. No code, threshold or locus list was changed.
- `rs11898198` (gnomad_gnomad, chr2_225276907_225475607) is an unsupported call in the SuSiEx fit but is not in the EAS sumstats as read by `ld_io.load_ss`; I did not investigate how the fit included it.
- The `gnomad_gnomad` call at chr8_38014506_38344506 sits on the threshold: r^2 to the lead is 0.60 in both ancestries, flagged in EAS (-log10 P 4.2) and not in EUR (r^2 <= 0.6).
