#!/usr/bin/env bash
# Panel factors (panel_factor_fit.py) on Randi. An array of N tasks shares the loci file: task i takes loci i, i+N, ...
#   LOCI=.../loci_s.txt sbatch --export=ALL --array=1-100 panel_factor_slurm.sh
#   (medium loci: --mem=64G --array=1-41; large: --mem=180G --cpus-per-task=8 --partition=tier2q --array=1-5)
# Environment: BBJ_ROOT, LOCI, OUT, FACTORS (optional subset), PANEL (then: QC gen_wgs with that panel's frequency check),
# PANEL_FIT (panel fits outside fit_qc). Resumable: resubmit the same array.
#SBATCH --job-name=pfac
#SBATCH --partition=tier2q,tier1q
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/ess/scratch/scratch1/qinhe/panukb_plt/logs/pfac_%A_%a.out
set -euo pipefail
BBJ_ROOT=${BBJ_ROOT:-/ess/scratch/scratch1/qinhe/panukb_plt}
ENV_BIN=${ENV_BIN:-$HOME/miniconda3/envs/carma/bin}
export COHORT=PANUKB LD_ROOT=$BBJ_ROOT/ld BBJ_DIR=$BBJ_ROOT/finemap BBJ_INPUTS=$BBJ_ROOT/inputs
export RSCRIPT=$ENV_BIN/Rscript TMPDIR=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4} OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
echo "[$(date '+%F %T')] task $SLURM_ARRAY_TASK_ID on $(hostname)"
"$ENV_BIN/python" panel_factor_fit.py --fit-qc "$BBJ_ROOT/fit_qc" --out "${OUT:-$BBJ_ROOT/fit_fac}" --loci-file "$LOCI" \
  --blocks "$BBJ_INPUTS/ref_b37_1588blocks.pos" --variants eur_aou="$BBJ_INPUTS/aou_qc1_variants.tsv.gz" \
  ${PANEL:+--bench "$BBJ_ROOT/fit_abl/gen_wgs@$PANEL" --panel-fit "$BBJ_ROOT/fit_abl/gen_wgs" --name "gen_wgs@$PANEL"} \
  ${PANEL_FIT:+--panel-fit "$PANEL_FIT"} ${FACTORS:+--factors "$FACTORS"} --start "$SLURM_ARRAY_TASK_ID" --step "$SLURM_ARRAY_TASK_COUNT"
echo "[$(date '+%F %T')] done"
