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
