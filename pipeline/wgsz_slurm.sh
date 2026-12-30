#!/usr/bin/env bash
# UKB WGS GWAS z with each LD panel, QC v1, on Randi: same z and variants as fit_qc_wgsz/eur_panukb (WGS z + Pan-UKB
# in-sample LD, the reference for these fits), so only the LD changes. Task i takes loci i, i+N, ... of LOCI.
#   SRC=eur_gctb LOCI=.../loci_s.txt sbatch --export=ALL --array=1-100 wgsz_slurm.sh
#   (medium loci: --mem=64G; large: --mem=180G --cpus-per-task=8). Resumable: resubmit the same array.
#SBATCH --job-name=wgsz
#SBATCH --partition=tier2q,tier1q
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --output=/ess/scratch/scratch1/qinhe/panukb_plt/logs/wgsz_%A_%a.out
set -euo pipefail
R=${BBJ_ROOT:-/ess/scratch/scratch1/qinhe/panukb_plt}
ENV_BIN=${ENV_BIN:-$HOME/miniconda3/envs/carma/bin}
export COHORT=PANUKB LD_ROOT=$R/ld BBJ_DIR=$R/finemap BBJ_INPUTS=$R/inputs BBJ_OUT=${OUT:-$R/fit_qc_wgsz}
export Z_INPUT=wgs WGS_Z=$R/wgs/qc_wgs_z.tsv.gz KEEP_FILE=$R/wgs/qc_keep_vkeys.txt N_GWAS=442098
export RSCRIPT=$ENV_BIN/Rscript TMPDIR=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4} OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
L=$(grep . "$LOCI" | awk -v i="$SLURM_ARRAY_TASK_ID" -v n="$SLURM_ARRAY_TASK_COUNT" 'NR % n == i % n' | paste -sd,)
[ -n "$L" ] || exit 0
"$ENV_BIN/python" bbj_fit.py --source "$SRC" --loci "$L" --jobs 1 \
  --s-file "$BBJ_OUT/$SRC/s_parts/$(basename "$LOCI" .txt)_$SLURM_ARRAY_TASK_ID.tsv"
echo "[$(date '+%F %T')] done"
