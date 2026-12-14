# AoU EUR refit of the Pan-UKB platelet loci on the QC'd variant set

Refit of SuSiE for the 843 Pan-UKB platelet loci with the existing AoU EUR LD, restricted to
`qc_keep_vkeys.txt` (2,135,681 vkeys, chr:pos:A:B, GRCh37, sorted alleles; md5 of the .gz
`d5ae3698da96b4e762641119f99aca1a`): SNPs that are not A/T or C/G, are present in the UKB WGS platelet GWAS
(GCST90474501), and have allele frequency within 0.1 of Pan-UKB. No LD was rebuilt.

## Run
- Command: `AOU_STUDY=panukb BBJ_OUT=$HOME/work/panukb/fit_qc KEEP_FILE=.../qc_keep_vkeys.txt MODES=manuscript bash run_bbj_aou.sh fit`
  (plus `PYTHONNOUSERSITE=1`, see "Unexpected"). susieR 0.14.2, manuscript mode, 8 loci at a time on 32 cores.
- Commit used: pipeline code at `86bc35a` (tip of `origin/panukb-gnomad-eas-ld`). The run was made from a local merge
  commit `0eb8911` (86bc35a + one unpushed local commit that touches only `analyses/` and `results/bbj_eas_aou/`;
  `pipeline/` is identical to 86bc35a). This branch is based on 86bc35a.
- Wall time: 20:41:55 to 21:39:44 UTC on 2026-12-14, 57 min 49 s.
- Log: `KEEP_FILE keeps 2135681 rows` (every listed vkey was found in the Pan-UKB table).
- Loci: **843 fitted, 0 failed, 0 skipped**. No `.failed.txt` files, no error messages from this run.
  All 843 fits report susieR=0.14.2; no locus needed the check_prior retry.
- Export: `panukb_eur_aou_fit_qc_results.tar.gz` (47 MB) written to the workspace bucket; the export script accepted it.

## Convergence (converged=FALSE in `.fit.txt`)
| run | not converged | of |
|---|---|---|
| earlier unfiltered fit (`~/work/panukb/fit/eur_aou/manuscript`) | 164 | 843 |
| QC'd fit (this run) | 15 | 843 |

11 of the 15 loci that do not converge after QC also did not converge in the unfiltered fit; 4 are new.
Not converged after QC: chr18_20243019_21757575, chr5_122600778_122942586, chr1_77938959_78766854,
chr20_61972739_62477114, chr1_92312649_94156148, chr3_46663120_52861172, chr11_122299638_122633684,
chr11_123470_664864, chr6_134703830_136269886, chr7_124338204_124943698, chr17_33711168_34437848,
chr1_234675135_234815256, chr7_50763338_50932700, chr4_6688289_7179891, chr1_171179508_172652510 (all `_Plt`).

## s and locus size (same 843 loci, `s_eur_aou.tsv`)
| | unfiltered | after QC |
|---|---|---|
| median s | 0.0268 | 0.0128 |
| mean s | 0.0322 | 0.0146 |
| median variants per locus | 1,939 | 1,510 |

Per locus, QC keeps 78% of variants at the median (maximum 84%; smallest QC'd locus has 326 variants).
Total locus-variant rows (a variant in overlapping loci is counted once per locus): 2,588,044 unfiltered, 2,016,704 after QC.

## Unexpected
- `git pull` refused (diverged: one unpushed local commit vs three remote ones); resolved with a plain merge, nothing rewritten.
- `$WORKSPACE_BUCKET` was not set in the shell; used `gs://dataproc-staging-wb-buoyant-lentil-3458` (holds the earlier `panukb/` files and the QC list).
- First launch died at import: the env's pandas picked up a `dateutil` in `~/.local` that needs a missing `six`. Fixed for the run with `PYTHONNOUSERSITE=1`; nothing was installed. This is a latent problem for any rerun that omits it.
- The median s halves after QC (0.027 to 0.013) and non-convergence drops about 11-fold. This was not investigated further; the QC list changes both the variant set and which variants the LD matrix is subset to.

## Contents
`fit/eur_aou/manuscript/*.tsv.gz` (vkey, beta, se, z, pip, cs, cs_min_abs_corr) and `*.fit.txt` per locus;
`s_eur_aou.tsv` (locus, s, p = number of variants). No LD, genotypes or sample IDs.
