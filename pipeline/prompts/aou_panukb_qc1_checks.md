# Workbench prompt: LD-mismatch measures for the AoU QC refit (primary analysis), plus a non-convergence test

The primary Pan-UKB analysis is the first QC refit (A/T and C/G SNPs dropped; `qc_keep_vkeys.txt`; the original 843
loci; fits in `~/work/panukb/fit_qc/eur_aou`, already pushed in `aou-eur-panukb-qc-results`). This adds, per locus,
the measures the discordance table compares, and tests whether the 15 unconverged loci converge with more
iterations. Outputs are summary rows and PIP tables only: no LD, genotypes or sample IDs leave the Workbench.

## Steps
1. `git pull` on `panukb-gnomad-eas-ld`; confirm `pipeline/panel_locus_features.py` has `--keep` and
   `pipeline/methods/run_susie_bbj.R` reads `SUSIE_MAX_ITER` (`grep -n keep pipeline/panel_locus_features.py`,
   `grep -n SUSIE_MAX_ITER pipeline/methods/run_susie_bbj.R`). Use `PYTHONNOUSERSITE=1`,
   `PY=~/envs/finemap_env/bin/python`, and `WORKSPACE_BUCKET=gs://dataproc-staging-wb-buoyant-lentil-3458` if unset.
   If the qc2 checks job is still running, let it finish first or run these beside it only if memory allows.
2. Fetch into `~/work/panukb/inputs/` and check:
   - `qc1_gwas_maf.tsv.gz` (md5 `5eed6700d5394e1b09731a5caa7bfcb8`)
   - `aou_qc1_unconverged.txt` (15 loci; md5 `d222f2169fb6a1cdfc0f7012bb57b1b4`)
   - `qc_keep_vkeys.txt` should already be there from the QC refit (2,135,681 lines); if not, fetch
     `qc_keep_vkeys.txt.gz` (md5 `d5ae3698da96b4e762641119f99aca1a`) and `gunzip -k`.
3. Checks (s, kriging, SLALOM) on the QC fits, detached:
   ```
   cd ~/<repo>/pipeline
   AOU_STUDY=panukb BBJ_OUT=$HOME/work/panukb/fit_qc KEEP_FILE=$HOME/work/panukb/inputs/qc_keep_vkeys.txt \
     MODES=manuscript PYTHONNOUSERSITE=1 setsid nohup bash run_bbj_aou.sh checks &> ~/work/panukb_qc1_checks.log &
   ```
   (LD, inputs and loci are the defaults: `~/work/panukb/{ld,finemap,inputs}`, the original 843 loci.) Expect
   `checks: 843 regions`; list any failures.
4. Features, can run beside step 3:
   ```
   mkdir -p ~/work/panukb/features_qc1
   $PY panel_locus_features.py --source eur_aou --ld-root ~/work/panukb/ld \
     --master ~/work/panukb/inputs/master_panukb.tsv.gz --gwas ~/work/panukb/finemap/PANUKB.Plt.Kanai2021.SuSiE.tsv.gz \
     --af ~/work/panukb/inputs/qc1_gwas_maf.tsv.gz --keep ~/work/panukb/inputs/qc_keep_vkeys.txt \
     --loci ~/work/panukb/inputs/loci_panukb.txt --out ~/work/panukb/features_qc1/features_eur_aou.tsv \
     &> ~/work/panukb_qc1_features.log
   ```
   Expect 843 rows (resumes if rerun). Check `dmaf_max_sig` is not all NaN; if it is, report the snps.tsv.gz columns.
5. Non-convergence test: refit the 15 unconverged loci with a 500-iteration cap, into a separate tree (do not touch
   `fit_qc`):
   ```
   export COHORT=PANUKB LD_ROOT=$HOME/work/panukb/ld BBJ_DIR=$HOME/work/panukb/finemap BBJ_INPUTS=$HOME/work/panukb/inputs \
     KEEP_FILE=$HOME/work/panukb/inputs/qc_keep_vkeys.txt RSCRIPT=$(dirname $PY)/Rscript SUSIE_MAX_ITER=500 \
     BBJ_OUT=$HOME/work/panukb/fit_qc_iter500
   $PY bbj_fit.py --source eur_aou --modes manuscript --loci $(paste -sd, ~/work/panukb/inputs/aou_qc1_unconverged.txt) \
     --jobs 4 &> ~/work/panukb_qc1_iter500.log
   ```
   Use fewer jobs if memory is short (the largest of these loci has about 19k variants).
6. Push to a new branch `aou-eur-panukb-qc1-checks` (from `panukb-gnomad-eas-ld`):
   - `results/aou_qc1/checks/*.summary.tsv` (from `fit_qc/eur_aou/checks/`; not the per-variant `.tsv.gz`)
   - `results/aou_qc1/features_eur_aou.tsv`
   - `results/aou_qc1/iter500/eur_aou/manuscript/` (the 15 `.tsv.gz` and `.fit.txt`) and its `s.tsv`
   - `results/aou_qc1/REPORT.md`
   Commit nothing else.

## REPORT.md
Commit used; wall times per step; rows per output and failed loci; median `coverage`, `dmaf_max_sig`, `min_eig`;
for the 15 loci a table of niter and converged at 100 (from `fit_qc`) vs 500 iterations, the number of credible sets
in each, and anything unexpected.
