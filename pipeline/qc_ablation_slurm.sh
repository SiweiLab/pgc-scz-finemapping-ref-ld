#!/usr/bin/env bash
# One-filter-at-a-time QC refits (qc_ablation_fit.py) on Randi: one array task = one (locus, LD source) pair, every
# configuration. LD, GWAS table and the none/all fits must exist. Resumable: resubmit the same array after failures.
#   LOCI=.../loci_s.txt SOURCES="eur_panukb eur_gctb eur_gnomad" sbatch --export=ALL --array=1-$((797*3))%150 qc_ablation_slurm.sh
#   (medium loci: --mem=64G; large: --mem=180G --cpus-per-task=8 --partition=tier2q --time=1-00:00:00)
# Environment: BBJ_ROOT, FLAGS, OUT, CONFIGS (optional subset), PAF_DROP (optional PANEL=FILE)
#SBATCH --job-name=qcabl
#SBATCH --partition=tier2q,tier1q
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/ess/scratch/scratch1/qinhe/panukb_plt/logs/qcabl_%A_%a.out
set -euo pipefail
BBJ_ROOT=${BBJ_ROOT:-/ess/scratch/scratch1/qinhe/panukb_plt}
ENV_BIN=${ENV_BIN:-$HOME/miniconda3/envs/carma/bin}
export COHORT=PANUKB LD_ROOT=$BBJ_ROOT/ld BBJ_DIR=$BBJ_ROOT/finemap BBJ_INPUTS=$BBJ_ROOT/inputs
export RSCRIPT=$ENV_BIN/Rscript TMPDIR=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4} OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
LOCI=${LOCI:-$BBJ_INPUTS/loci_panukb.txt}
NL=$(grep -c . "$LOCI"); i=$(( SLURM_ARRAY_TASK_ID - 1 ))
read -r -a SOURCES <<< "${SOURCES:-eur_panukb eur_gctb eur_gnomad}"
src=${SOURCES[$(( i / NL ))]}
locus=$(grep . "$LOCI" | sed -n "$(( i % NL + 1 ))p")
echo "[$(date '+%F %T')] $locus $src on $(hostname)"
"$ENV_BIN/python" qc_ablation_fit.py --source "$src" --loci "$locus" --flags "${FLAGS:-$BBJ_ROOT/inputs/qc_flags.tsv.gz}" \
  --out "${OUT:-$BBJ_ROOT/fit_abl}" --seed none="$BBJ_ROOT/fit" --seed all="$BBJ_ROOT/fit_qc" \
  ${CONFIGS:+--configs "$CONFIGS"} ${PAF_DROP:+--paf-drop "$PAF_DROP"}
echo "[$(date '+%F %T')] done"
