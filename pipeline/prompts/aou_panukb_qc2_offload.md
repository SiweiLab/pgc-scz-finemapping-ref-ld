# Workbench prompt: fit the medium and large qc2 loci for the benchmark, gnomAD and the WGS-z arm (Randi offload)

Randi is short of high-memory nodes, so these 33 loci (32 medium, 1 large; 10k-31k variants each) run here instead.
Everything in this job is public: the LD is built from the public Pan-UKB and gnomAD S3 releases, and the z from the
public Pan-UKB and UK Biobank WGS GWAS. No AoU data is used. It can run beside the AoU qc2 job if cores and memory
allow; it writes only its own trees.

## Inputs (bucket `$WORKSPACE_BUCKET/panukb/`; set `WORKSPACE_BUCKET=gs://dataproc-staging-wb-buoyant-lentil-3458` if unset)
- `qc2_loci_ml.txt` (33 loci; md5 `1abcf2511d3b488efd17e1c0ba124cf4`)
- `qc2_wgs_z.tsv.gz` (vkey, z_panukb, z_wgs; md5 `344cf3acb3ddb7b3b72cf9dbfc7a128e`)
- already here from the qc2 refit: `~/work/panukb/inputs_qc2/master_panukb.tsv.gz`, `~/work/panukb/finemap_qc2/`

## Steps
1. `git pull` on `panukb-gnomad-eas-ld`. Use `PYTHONNOUSERSITE=1` and `PY=~/envs/finemap_env/bin/python` throughout.
   Fetch the two inputs into `~/work/panukb/inputs_qc2/` and check the md5s.
2. Disk and memory: the LD for these loci is large (the largest about 31k variants: 3.8 GB float32 per matrix, about
   8 GB as float64 in SuSiE). Check `df -h ~` (want 60 GB free beyond what the AoU qc2 job needs) and `free -g`; fit
   with `--jobs` such that jobs x 30 GB fits in free memory (the large locus alone may need about 60 GB).
3. Build the LD from public S3, detached (resumable; skips loci already built):
   ```
   cd ~/<repo>/pipeline
   L=$HOME/work/panukb/inputs_qc2/qc2_loci_ml.txt; M=$HOME/work/panukb/inputs_qc2/master_panukb.tsv.gz
   O=$HOME/work/panukb/ld_qc2_public
   $PY build_ld_panukb.py $O --pop EUR --flavor panukb --source eur_panukb --loci-file $L --master $M \
     --cache $HOME/work/panukb/cache_panukb --workers 8 &> ~/work/offload_ld_panukb.log
   $PY build_ld_panukb.py $O --pop NFE --flavor gnomad --source eur_gnomad --loci-file $L --master $M \
     --cache $HOME/work/panukb/cache_gnomad --workers 8 &> ~/work/offload_ld_gnomad.log
   ```
   Expect 33 folders under each of `$O/ld_per_anc_eur_panukb` and `$O/ld_per_anc_eur_gnomad`.
4. Fit, detached (each line resumable):
   ```
   export COHORT=PANUKB LD_ROOT=$O BBJ_DIR=$HOME/work/panukb/finemap_qc2 BBJ_INPUTS=$HOME/work/panukb/inputs_qc2 \
     RSCRIPT=$(dirname $PY)/Rscript
   LOCI=$(paste -sd, $L)
   BBJ_OUT=$HOME/work/panukb/offload/fit_qc2 $PY bbj_fit.py --source eur_panukb --modes manuscript --loci $LOCI --jobs J
   BBJ_OUT=$HOME/work/panukb/offload/fit_qc2 $PY bbj_fit.py --source eur_gnomad --modes manuscript --loci $LOCI --jobs J
   BBJ_OUT=$HOME/work/panukb/offload/fit_qc2_wgsz Z_INPUT=wgs WGS_Z=$HOME/work/panukb/inputs_qc2/qc2_wgs_z.tsv.gz \
     N_GWAS=442098 $PY bbj_fit.py --source eur_panukb --modes manuscript --loci $LOCI --jobs J
   ```
   (J from step 2.) Run them one after another in one detached shell script; log to `~/work/offload_fit.log`.
5. Push to a new branch `aou-panukb-qc2-offload-results` (from `panukb-gnomad-eas-ld`):
   `results/qc2_offload/fit_qc2/{eur_panukb,eur_gnomad}/manuscript/` and
   `results/qc2_offload/fit_qc2_wgsz/eur_panukb/manuscript/` (the `.tsv.gz` and `.fit.txt` per locus), the s tables
   (`s.tsv` per source), and `results/qc2_offload/REPORT.md`. These are public-data fits; still, commit nothing else
   (no LD, no snps tables).

## REPORT.md
Commit used; wall times (LD build per source, each fit); loci fitted / failed per run with errors; converged=FALSE
counts; peak memory if seen; anything unexpected.
