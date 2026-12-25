# Workbench prompt: AoU EUR, one QC filter at a time (Pan-UKB platelets)

Refit SuSiE for the original 843 Pan-UKB platelet loci (never re-clumped) with the existing AoU EUR LD (267,101) under
21 variant-QC configurations: each filter alone, the general and UK Biobank-only sets, and each set without one filter.
Definitions: `results/panukb_plt/qc_ablation/DESIGN.md`. Randi runs the same configurations for the in-sample
benchmark, GCTB and gnomAD. Then ask whether AoU supports the imputed or the WGS frequency where UK Biobank's two disagree.

**Data rules:** LD, genotypes, sample IDs and per-variant AoU frequencies never leave the Workbench or enter git. Only
the packed fit tables (step 7) go to the bucket, and only aggregate text (step 9) goes to git, with counts of 1-19
written as "<20". Build no LD and change no existing fit: write only to the new directories named below.

## 1. Code and environment
```
cd ~/<repo> && git fetch && git checkout panukb-gnomad-eas-ld && git pull && cd pipeline
ls qc_ablation_fit.py qc_ablation_pack.py qc_ablation_repro.py af_triangulation.py
export PYTHONNOUSERSITE=1 PY=$HOME/envs/finemap_env/bin/python ROOT=$HOME/work/panukb
export WORKSPACE_BUCKET=${WORKSPACE_BUCKET:-gs://dataproc-staging-wb-buoyant-lentil-3458}
export COHORT=PANUKB LD_ROOT=$ROOT/ld BBJ_DIR=$ROOT/finemap BBJ_INPUTS=$ROOT/inputs RSCRIPT=$(dirname $PY)/Rscript
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
unset KEEP_FILE Z_INPUT SUSIE_MAX_ITER N_GWAS
```

## 2. Inputs: stop and report if any check fails
```
gsutil cp $WORKSPACE_BUCKET/panukb/qc_flags.tsv.gz $ROOT/inputs/
md5sum $ROOT/inputs/qc_flags.tsv.gz                                  # 420eb1bf89f0ae3d669d1e5481c41ba2
grep -c . $ROOT/inputs/loci_panukb.txt                               # 843
find -L $ROOT/ld/ld_per_anc_eur_aou -mindepth 2 -maxdepth 2 -name R.npz | wc -l   # 843
ls $ROOT/fit/eur_aou/manuscript/*.tsv.gz | wc -l                     # 843, before QC  (= none)
ls $ROOT/fit_qc/eur_aou/manuscript/*.tsv.gz | wc -l                  # 843, QC v1      (= all)
$RSCRIPT -e 'packageVersion("susieR")'                               # 0.14.2
nproc; free -g; df -h $ROOT
```

## 3. Reproduction check (no --seed, so both are really refitted)
```
$PY qc_ablation_fit.py --source eur_aou --flags $ROOT/inputs/qc_flags.tsv.gz --out $ROOT/fit_abl_repro --configs none,all \
  --loci chr10_101080163_101589089_Plt,chr12_22060024_22660292_Plt,chr16_1653840_2275673_Plt --jobs 3
$PY qc_ablation_repro.py $ROOT/fit_abl_repro eur_aou none=$ROOT/fit all=$ROOT/fit_qc
```
Go on only if it prints `6 of 6 reproduced`.

## 4. Order the loci by size
```
for L in $(cat $ROOT/inputs/loci_panukb.txt); do
  echo "$(zcat $ROOT/ld/ld_per_anc_eur_aou/$L/snps.tsv.gz | wc -l) $L"; done | sort -n > $ROOT/abl_sizes.txt
awk '$1<=8000{print $2}' $ROOT/abl_sizes.txt > $ROOT/abl_small.txt
awk '$1>8000{print $2}'  $ROOT/abl_sizes.txt > $ROOT/abl_large.txt
wc -l $ROOT/abl_small.txt $ROOT/abl_large.txt; tail -1 $ROOT/abl_sizes.txt
```

## 5. Fit every configuration, detached; small loci first, then large
```
cat > $ROOT/run_abl.sh <<'EOF'
F="--source eur_aou --flags $ROOT/inputs/qc_flags.tsv.gz --out $ROOT/fit_abl --seed none=$ROOT/fit --seed all=$ROOT/fit_qc"
$PY qc_ablation_fit.py $F --loci-file $ROOT/abl_small.txt --jobs $JOBS_SMALL
$PY qc_ablation_fit.py $F --loci-file $ROOT/abl_large.txt --jobs $JOBS_LARGE
echo "finished $(date)"
EOF
JOBS_SMALL=<cores/4> JOBS_LARGE=<see below> setsid nohup bash $ROOT/run_abl.sh &> $HOME/work/qc_ablation.log &
```
- Memory: SuSiE holds several p x p double matrices, so allow about 50 x p^2 bytes per large locus (p = 19,000: ~18 GB).
  Set `JOBS_LARGE` so the largest loci fit together in 70% of free memory, and `JOBS_SMALL` to at most cores / 4.
- Each log line gives a locus's time and, per configuration, `ok`, `copied` (same variants as a finished fit), or
  `FAILED`. After about 30 loci, report the projected total.
- It resumes: rerun the same command after an interruption or a failure. If a locus dies from memory, lower `JOBS_LARGE`.

## 6. Which frequency does AoU support? (can run beside step 5)
```
$PY af_triangulation.py --source eur_aou --ld-root $ROOT/ld --flags $ROOT/inputs/qc_flags.tsv.gz \
  --loci-file $ROOT/inputs/loci_panukb.txt | tee $ROOT/af_triangulation_eur_aou.tsv
```
It prints two rows, SNP and indel, already masked. If every variant has a missing panel frequency, report the
column names of one `snps.tsv.gz` instead. For comparison, gnomAD is closer to WGS at 83.6% of 2,049 SNPs and 48.7% of
6,204 indels.

## 7. Pack, check and copy to the bucket
```
$PY qc_ablation_pack.py $ROOT/fit_abl $ROOT/fit_abl_packed --sources eur_aou --loci-file $ROOT/inputs/loci_panukb.txt \
  | tee $ROOT/abl_pack.txt; echo "exit ${PIPESTATUS[0]}"                # 0 = nothing missing
find $ROOT/fit_abl_packed -type f | wc -l                               # 21, all named {config}/eur_aou.tsv.gz
for f in $ROOT/fit_abl_packed/*/eur_aou.tsv.gz; do zcat $f | head -1; done | sort -u   # locus vkey pip cs converged
gsutil -m cp -r $ROOT/fit_abl_packed $WORKSPACE_BUCKET/panukb/
```
A `failed` count is a fit SuSiE itself rejected and is allowed; list those loci. A `missing` count is not: rerun step 5.

## 8. Unconverged loci per configuration
```
for d in $ROOT/fit_abl/*/eur_aou/manuscript; do
  echo "$(basename $(dirname $(dirname $d))) $(grep -l 'converged=FALSE' $d/*.fit.txt | wc -l)"; done
```
Expect 162-164 for `none` and 15 for `all`.

## 9. Report
On a new branch `aou-eur-panukb-qc-ablation` (from `panukb-gnomad-eas-ld`), commit and push only
`results/panukb_plt/qc_ablation/aou_REPORT.md` and `results/panukb_plt/qc_ablation/af_triangulation_eur_aou.tsv`. The
report gives: commit used; machine, jobs and wall time; the reproduction output; the pack output with failed loci;
unconverged loci per configuration; the step 6 table; anything unexpected.
