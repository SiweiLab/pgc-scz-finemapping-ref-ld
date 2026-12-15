# Workbench prompt: AoU EUR refit on re-clumped QC'd loci (Pan-UKB platelets, keep list v2)

Refit SuSiE with AoU EUR LD on the Pan-UKB platelet loci re-defined after variant QC, and export the fit tables.
Only summary results leave the Workbench. Never put LD, genotypes or sample IDs in git or the export.

## Background
The first QC refit (`aou-eur-panukb-qc-results`) dropped A/T and C/G SNPs, which removed the top variant in 113 loci.
Keep list v2 (`qc_keep_v2_vkeys.txt`, 2,489,665 vkeys, chr:pos:A:B on GRCh37 with sorted alleles) keeps SNPs present
in the UK Biobank WGS platelet GWAS (GCST90474501) with allele frequency within 0.1 of Pan-UKB's, now including A/T
and C/G SNPs with minor allele frequency below 0.4 (strand settled by frequency). On Randi the loci were re-clumped
with the same PGC3 rule using only these variants (`panukb_loci.py prep --keep`): 833 loci (722 with
unchanged boundaries, 2 old loci split, 16 dropped), each with all its variants inside one of the old 843.

So no LD is rebuilt: each new locus's LD is cut out of the old locus's AoU LD under `~/work/panukb/ld`
(`subset_ld_loci.py`). The new inputs are public-derived (Pan-UKB summary statistics) and are in the bucket at
`$WORKSPACE_BUCKET/panukb/panukb_qc2_inputs.tar.gz` (md5 `1a5b0f7bf6b465bb66c2c5a3ac1bcfd5`): `finemap_qc2/PANUKB.Plt.Kanai2021.SuSiE.tsv.gz`,
`inputs_qc2/master_panukb.tsv.gz`, `inputs_qc2/loci_panukb.txt`. The same refit runs on Randi for the in-sample
benchmark, gnomAD and GCTB.

## Steps
1. Update the repo: `git fetch && git checkout panukb-gnomad-eas-ld && git pull`. Confirm
   `pipeline/subset_ld_loci.py` exists and `pipeline/run_bbj_aou.sh` honours `BBJ_INPUTS` and `LOCI`
   (`grep -n 'BBJ_INPUTS=${BBJ_INPUTS' pipeline/run_bbj_aou.sh`, `grep -n 'LOCI=${LOCI' pipeline/run_bbj_aou.sh`).
   Use `PYTHONNOUSERSITE=1` for every python call below (as in the PC run).
2. Fetch and check the inputs:
   ```
   cd ~/work/panukb && gsutil cp $WORKSPACE_BUCKET/panukb/panukb_qc2_inputs.tar.gz . && md5sum panukb_qc2_inputs.tar.gz
   tar -xzf panukb_qc2_inputs.tar.gz && grep -c . inputs_qc2/loci_panukb.txt
   ```
   The md5 must match and the loci file must have 833 lines.
3. Cut the LD (the unadjusted AoU LD; do not touch the PC-adjusted tree):
   ```
   cd ~/<repo>/pipeline
   PYTHONNOUSERSITE=1 ~/envs/finemap_env/bin/python subset_ld_loci.py ~/work/panukb/ld ~/work/panukb/ld_qc2 \
     ~/work/panukb/inputs_qc2/master_panukb.tsv.gz --sources eur_aou &> ~/work/panukb_qc2_subset.log
   ```
   The log's first line must say all 833 new loci are inside one old locus, and the last
   `eur_aou: {'ok': 833}`. Stop and report otherwise. `~/work/panukb/ld_qc2/subset_eur_aou.tsv` lists
   old and new variant counts per locus.
4. Fit, detached, into its own tree:
   ```
   AOU_STUDY=panukb LD_ROOT=$HOME/work/panukb/ld_qc2 BBJ_DIR=$HOME/work/panukb/finemap_qc2 \
     BBJ_INPUTS=$HOME/work/panukb/inputs_qc2 LOCI=$HOME/work/panukb/inputs_qc2/loci_panukb.txt \
     BBJ_OUT=$HOME/work/panukb/fit_qc2 MODES=manuscript PYTHONNOUSERSITE=1 \
     setsid nohup bash run_bbj_aou.sh fit &> ~/work/panukb_qc2_fit.log &
   ```
   No `KEEP_FILE`: the new master already holds only QC'd variants. Same SuSiE settings as before (susieR 0.14.2,
   manuscript mode). The stage resumes if rerun with the same command.
5. When every locus has `fit_qc2/eur_aou/manuscript/*.tsv.gz` (or a `.failed.txt`), export with the same
   environment as step 4 and stage `export`. It writes `panukb_eur_aou_fit_qc2_results.tar.gz` to the bucket and
   refuses a tarball holding LD or sample files.
6. Push summary results to a new branch `aou-eur-panukb-qc2-results` (from `panukb-gnomad-eas-ld`):
   `results/aou_qc2/fit/eur_aou/manuscript/` (per-locus `.tsv.gz` and `.fit.txt`), the merged s table
   `results/aou_qc2/s_eur_aou.tsv` (locus, s, p; from `fit_qc2/eur_aou/s.tsv` or `s_parts`),
   `results/aou_qc2/subset_eur_aou.tsv`, and `results/aou_qc2/REPORT.md`. Do not commit anything else.

## REPORT.md should give
- Commit used; wall times (subset, fit); loci fitted / failed / skipped, with any error messages.
- Converged vs not converged (count `converged=FALSE` in the `.fit.txt` files), next to the first QC refit's 15.
- Median s and median variants per locus, next to the first QC refit (`~/work/panukb/fit_qc`).
- Anything unexpected.
