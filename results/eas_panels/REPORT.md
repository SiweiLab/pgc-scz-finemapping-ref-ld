# EAS reference-LD panels: Pan-UKB and gnomAD vs AoU (run on the All of Us Workbench, 2026-12-08)

Branch `panukb-gnomad-eas-ld`. Code unchanged except new `analyses/s_eas_panels.py`. Only summary tables and figures are here; no LD matrices, no participant-level data.

## Checks
- Step 0: both S3 URLs HTTP 200. Master table content == `inputs/master_expected_laptop.tsv.gz` (272,841 rows).
- Step 1: variant counts match the laptop run exactly (panukb 174/59/279, gnomad 129/55/255). All outputs load via `ld_io.load_ld`; diagonal exactly 1; all finite.
- Step 2 (sign check, 3 loci, |r|>0.3 in either panel): sign agreement 1.0000 for every pair. Correlation: aou-panukb 0.990, aou-gnomad 0.997, panukb-gnomad 0.987. Alt-allele coding assumption holds.
- Step 3: full builds 250/250 each, 0 FAILED, no missing/non-finite LD (logs: `build_eas_*.log`).
- Coverage of EAS-sumstat variants (`coverage_eas_panels.csv`): aou 98.0% overall (median 98.2%, min 90.2%); panukb 90.2% (91.2%, min 78.3% at chr3_107168837_107550837); gnomad 94.3% (94.5%, min 78.1% at chr15_34645987_34664593).
- Step 4: `s_eas_panels.csv` (columns locus, panel, n_variants, n_gwas, s, common_set). `s_susier_n` recipe. eas_aou rows reproduce `s_susier_per_ancestry.csv` EAS: max |diff| 1.2e-9; n_variants and n_gwas identical.

## s per panel (n = median GWAS N)
| version | panel | median | IQR | max | loci s>0.01 |
|---|---|---|---|---|---|
| own variants | eas_aou | 0.0035 | 0.0018-0.0058 | 0.0758 | 26 |
| own variants | eas_panukb | 0.0015 | 0.0009-0.0023 | 0.0126 | 5 |
| own variants | eas_gnomad | 0.0107 | 0.0064-0.0165 | 0.0947 | 136 |
| common set | eas_aou | 0.0016 | 0.0007-0.0029 | 0.0188 | 8 |
| common set | eas_panukb | 0.0014 | 0.0008-0.0021 | 0.0123 | 5 |
| common set | eas_gnomad | 0.0084 | 0.0051-0.0139 | 0.0770 | 104 |

Spearman of per-locus s (own / common): aou-panukb 0.45 / 0.58; aou-gnomad 0.57 / 0.53; panukb-gnomad 0.50 / 0.52.

Top 5 loci (own variants): aou: TMTC1 chr12_29898169_29948269, chr10_18537326_18968326, chr12_123229466_123932763, chr17_43463839_44888839, chr17_18911305_19411305. panukb: chr1_238935959_239252559, chr16_13654984_13807584, chr2_76240639_76483139, chr3_180525150_181245605, chr22_39872166_40091566. gnomad: chr1_173370303_175000303, chr17_43463839_44888839, chr5_44642500_46405282, chr15_82425738_83817738, chr3_48182866_53553354.
Top 5 (common set): aou: chr10_18537326_18968326, chr12_123229466_123932763, chr16_13654984_13807584, chr18_77547512_77580712, chr14_29309373_29596373. panukb: chr1_238935959_239252559, chr22_39872166_40091566, chr4_24242322_24280522, chr2_76240639_76483139, chr3_180525150_181245605. gnomad: chr1_173370303_175000303, chr5_44642500_46405282, chr15_82425738_83817738, chr3_48182866_53553354, chr11_46071598_48441598.

TMTC1: stays highest only for AoU on its own variants (0.0758). panukb 0.0030, gnomad 0.0584 (not gnomad's top, 0.0947). On the common set AoU TMTC1 s falls to 0.0025 (panukb 0.0027, gnomad 0.0113) and is no longer top.

## Caveats / surprises
- s does not track panel size: gnomAD (smallest, ~780) has the highest s; Pan-UKB (~2.7k) is lower than AoU (~12.4k). Panel size is confounded with panel source (cohort, genotyping/imputation, Pan-UKB covariate residualization, variant sets). Explanations in the report thread are hypotheses, not tested.
- AoU's own-set s is partly driven by AoU-only variants (median 0.0035 -> 0.0016 on the common set).
- Spearman only 0.45-0.58: locus ranking depends on the panel.
- At least one locus has s ~5.7e-11 (optimizer lower bound) in every panel; not investigated.
- `s_eas_panels.py` has no tests.
- Global gitignore `*.*` hides new files; added with `git add -f`.

Figures: `s_eas_panels_scatter_own.png`, `s_eas_panels_scatter_common.png` (log axes, clipped at 1e-6).
