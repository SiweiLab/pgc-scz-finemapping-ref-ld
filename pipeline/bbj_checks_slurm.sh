#!/usr/bin/env bash
# Pan-UKB platelet example: s, kriging and SLALOM per (locus, LD source) on Randi, after bbj_slurm.sh.
#   LOCI=... SOURCES="eur_gnomad eur_gctb" sbatch --export=ALL --array=1-$(( $(grep -c . $LOCI) * 2 ))%100 bbj_checks_slurm.sh
# Environment as bbj_slurm.sh (BBJ_ROOT, COHORT, LD_ROOT, BBJ_DIR, BBJ_INPUTS, BBJ_OUT, SOURCES, LOCI)
#SBATCH --job-name=bbj_checks
#SBATCH --partition=tier2q,tier1q
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=03:00:00
#SBATCH --output=/ess/scratch/scratch1/qinhe/panukb_plt/logs/checks_%A_%a.out
set -euo pipefail
BBJ_ROOT=${BBJ_ROOT:-/ess/scratch/scratch1/qinhe/panukb_plt}
ENV_BIN=${ENV_BIN:-$HOME/miniconda3/envs/carma/bin}
export COHORT=${COHORT:-PANUKB}
export LD_ROOT=${LD_ROOT:-$BBJ_ROOT/ld} BBJ_DIR=${BBJ_DIR:-$BBJ_ROOT/finemap} BBJ_INPUTS=${BBJ_INPUTS:-$BBJ_ROOT/inputs} BBJ_OUT=${BBJ_OUT:-$BBJ_ROOT/fit}
export RSCRIPT=$ENV_BIN/Rscript TMPDIR=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4} OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"   # Slurm runs a spool copy of this script
LOCI=${LOCI:-$BBJ_INPUTS/loci_$(tr A-Z a-z <<< "$COHORT").txt}   # LOCI= to run a subset (e.g. by size)
NL=$(grep -c . "$LOCI")
i=$(( SLURM_ARRAY_TASK_ID - 1 ))
read -r -a SOURCES <<< "${SOURCES:-eur_gnomad eur_gctb}"
src=${SOURCES[$(( i / NL ))]}
locus=$(grep . "$LOCI" | sed -n "$(( i % NL + 1 ))p")
echo "[$(date '+%F %T')] $locus $src on $(hostname)"
"$ENV_BIN/python" bbj_checks.py --source "$src" --loci "$locus"
echo "[$(date '+%F %T')] done"
