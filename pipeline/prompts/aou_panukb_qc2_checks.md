# Workbench prompt: LD-mismatch measures for the AoU qc2 refit (after `aou_panukb_qc2_refit.md`)

Run after the qc2 fit has finished (all 833 loci fitted or failed). It adds, per locus, the measures the
discordance table compares: s, kriging and SLALOM (`bbj_checks.py`), and panel coverage, GWAS-vs-panel allele
frequency differences and the smallest LD eigenvalue (`panel_locus_features.py`). Outputs are one summary row per
locus: no LD, genotypes or sample IDs leave the Workbench.

## Steps
1. `git pull` on `panukb-gnomad-eas-ld`; confirm `pipeline/panel_locus_features.py` exists. Use `PYTHONNOUSERSITE=1`
   and `WORKSPACE_BUCKET=gs://dataproc-staging-wb-buoyant-lentil-3458` if it is not set.
2. Fetch the GWAS allele frequencies (public, Pan-UKB EUR, folded):
   `gsutil cp $WORKSPACE_BUCKET/panukb/qc2_gwas_maf.tsv.gz ~/work/panukb/inputs_qc2/` ; md5 must be
   `13005f847aee9f30682ab03d61d876db`.
3. Checks, detached, with the same environment as the qc2 fit:
   ```
   cd ~/<repo>/pipeline
   AOU_STUDY=panukb LD_ROOT=$HOME/work/panukb/ld_qc2 BBJ_DIR=$HOME/work/panukb/finemap_qc2 \
     BBJ_INPUTS=$HOME/work/panukb/inputs_qc2 LOCI=$HOME/work/panukb/inputs_qc2/loci_panukb.txt \
     BBJ_OUT=$HOME/work/panukb/fit_qc2 MODES=manuscript PYTHONNOUSERSITE=1 \
     setsid nohup bash run_bbj_aou.sh checks &> ~/work/panukb_qc2_checks.log &
   ```
   Expect `checks: 833 regions` at the end (a few large loci may fail; list them).
4. Features (can run beside step 3):
   ```
   mkdir -p ~/work/panukb/features_qc2
   PYTHONNOUSERSITE=1 ~/envs/finemap_env/bin/python panel_locus_features.py --source eur_aou \
     --ld-root ~/work/panukb/ld_qc2 --master ~/work/panukb/inputs_qc2/master_panukb.tsv.gz \
     --gwas ~/work/panukb/finemap_qc2/PANUKB.Plt.Kanai2021.SuSiE.tsv.gz \
     --af ~/work/panukb/inputs_qc2/qc2_gwas_maf.tsv.gz --loci ~/work/panukb/inputs_qc2/loci_panukb.txt \
     --out ~/work/panukb/features_qc2/features_eur_aou.tsv &> ~/work/panukb_qc2_features.log
   ```
   It resumes if rerun. Expect 833 rows. Check that `dmaf_max_sig` is not all NaN (the AoU snps tables carry
   `eur_af`); if it is, report the snps.tsv.gz column names and stop.
5. Add to the branch `aou-eur-panukb-qc2-results` (create it from `panukb-gnomad-eas-ld` if the refit has not):
   `results/aou_qc2/checks/*.summary.tsv` (from `fit_qc2/eur_aou/checks/`) and
   `results/aou_qc2/features_eur_aou.tsv`. Do not commit the per-variant `checks/*.tsv.gz` or anything else.
   Append to `results/aou_qc2/REPORT.md`: wall times, rows per output, failed loci, and the median of
   `coverage`, `dmaf_max_sig` and `min_eig`.
