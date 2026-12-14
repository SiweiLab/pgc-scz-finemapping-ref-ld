# Workbench prompt: AoU EUR refit on the QC'd variant set (Pan-UKB platelets)

Refit SuSiE for the 843 Pan-UKB platelet loci with AoU EUR LD, restricted to the QC'd variant list, and export
the fit tables. Only summary results leave the Workbench. Never put LD, genotypes or sample IDs in git or the export.

## Background
The AoU EUR LD for these loci is already built under `~/work/panukb/ld` (from the earlier `AOU_STUDY=panukb` run),
and the inputs under `~/work/panukb/{finemap,inputs}`. Nothing needs rebuilding.

The variant list `qc_keep_vkeys.txt.gz` (2,135,681 vkeys, chr:pos:A:B on GRCh37 with sorted alleles) keeps SNPs
that are not A/T or C/G, are present in the UK Biobank WGS platelet GWAS (GCST90474501), and have an allele frequency
within 0.1 of Pan-UKB's. It is public-derived and is in the bucket at `$WORKSPACE_BUCKET/panukb/qc_keep_vkeys.txt.gz`
(md5 `d5ae3698da96b4e762641119f99aca1a`). The same refit runs on Randi for the in-sample benchmark, gnomAD and GCTB.

## Steps
1. Update the repo: `git fetch && git checkout panukb-gnomad-eas-ld && git pull`. Confirm `pipeline/bbj_fit.py`
   reads `KEEP_FILE` and `pipeline/run_bbj_aou.sh` honours `BBJ_OUT` (`grep -n KEEP_FILE pipeline/bbj_fit.py`,
   `grep -n 'BBJ_OUT=${BBJ_OUT' pipeline/run_bbj_aou.sh`).
2. Fetch and check the list:
   `gsutil cp $WORKSPACE_BUCKET/panukb/qc_keep_vkeys.txt.gz ~/work/panukb/inputs/ && md5sum ~/work/panukb/inputs/qc_keep_vkeys.txt.gz`
   then `gunzip -k` it. It must have 2,135,681 lines.
3. Check the existing LD is all there: the `check` stage, or count `~/work/panukb/ld/ld_per_anc_eur_aou/*/` against
   the 843 loci. Do not rebuild anything; stop and report if LD is missing.
4. Run the fit stage into its own tree, detached:
   ```
   cd ~/<repo>/pipeline
   AOU_STUDY=panukb BBJ_OUT=$HOME/work/panukb/fit_qc KEEP_FILE=$HOME/work/panukb/inputs/qc_keep_vkeys.txt \
     MODES=manuscript setsid nohup bash run_bbj_aou.sh fit &> ~/work/panukb_qc_fit.log &
   ```
   The first log lines should show `Plt: KEEP_FILE keeps ... rows` (about 2.1 M). The stage resumes if rerun with
   the same command. Same SuSiE settings as before (susieR 0.14.2, manuscript mode).
5. When all 843 loci have `fit_qc/eur_aou/manuscript/*.tsv.gz` (or a `.failed.txt`), export:
   `AOU_STUDY=panukb BBJ_OUT=$HOME/work/panukb/fit_qc MODES=manuscript bash run_bbj_aou.sh export`
   It writes `panukb_eur_aou_fit_qc_results.tar.gz` to the bucket and refuses a tarball holding LD or sample files.
6. Push summary results to a new branch `aou-eur-panukb-qc-results` (from `panukb-gnomad-eas-ld`):
   `results/aou_qc/fit/eur_aou/manuscript/` (the per-locus `.tsv.gz` and `.fit.txt`), the merged s table
   `results/aou_qc/s_eur_aou.tsv`, and `results/aou_qc/REPORT.md`. Do not commit anything else.

## REPORT.md should give
- Commit used; wall time; loci fitted / failed / skipped, with any error messages.
- Converged vs not converged (count `converged=FALSE` in the `.fit.txt` files), and, for the same loci, the count
  from the earlier unfiltered run (`~/work/panukb/fit/eur_aou/manuscript`).
- Median s and median number of variants per locus, before (unfiltered fit) and after QC.
- Anything unexpected.
