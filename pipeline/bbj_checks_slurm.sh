#!/usr/bin/env bash
# BBJ second example: s, kriging and SLALOM per (locus, LD source) on Randi, after bbj_slurm.sh.
#   sbatch --array=1-$(( $(grep -c . $BBJ_INPUTS/loci_bbj.txt) * 2 ))%80 bbj_checks_slurm.sh
# UKBB: COHORT=UKBB BBJ_ROOT=.../ukbb SOURCES="eur_panukb eur_gnomad", as in bbj_slurm.sh
#SBATCH --job-name=bbj_checks
#SBATCH --partition=tier2q,tier1q
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=03:00:00
#SBATCH --output=/ess/scratch/scratch1/qinhe/bbj/logs/checks_%A_%a.out
set -euo pipefail
BBJ_ROOT=${BBJ_ROOT:-/ess/scratch/scratch1/qinhe/bbj}
ENV_BIN=${ENV_BIN:-$HOME/miniconda3/envs/carma/bin}
export COHORT=${COHORT:-BBJ}
export LD_ROOT=${LD_ROOT:-$BBJ_ROOT/ld} BBJ_DIR=${BBJ_DIR:-$BBJ_ROOT/finemap} BBJ_INPUTS=${BBJ_INPUTS:-$BBJ_ROOT/inputs} BBJ_OUT=${BBJ_OUT:-$BBJ_ROOT/fit}
export RSCRIPT=$ENV_BIN/Rscript TMPDIR=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4} OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"   # Slurm runs a spool copy of this script
LOCI=${LOCI:-$BBJ_INPUTS/loci_$(tr A-Z a-z <<< "$COHORT").txt}   # LOCI= to run a subset (e.g. by size)
NL=$(grep -c . "$LOCI")
i=$(( SLURM_ARRAY_TASK_ID - 1 ))
read -r -a SOURCES <<< "${SOURCES:-eas_panukb eas_gnomad}"
src=${SOURCES[$(( i / NL ))]}
locus=$(grep . "$LOCI" | sed -n "$(( i % NL + 1 ))p")
echo "[$(date '+%F %T')] $locus $src on $(hostname)"
"$ENV_BIN/python" bbj_checks.py --source "$src" --loci "$locus"
echo "[$(date '+%F %T')] done"
