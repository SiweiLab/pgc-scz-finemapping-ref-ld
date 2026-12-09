#!/usr/bin/env bash
# BBJ second example on a Slurm cluster (Randi): one array task = one (locus, LD source) pair.
# Each task builds the EAS LD for its locus from public S3 (build_ld_panukb.py) and then fits SuSiE in both modes
# (bbj_fit.py). Both steps skip work already done, so the array can be resubmitted after failures.
#
# Submit (from the repo's pipeline/ directory):
#   N=$(( $(grep -c . $BBJ_INPUTS/loci_bbj.txt) * 2 ))
#   sbatch --array=1-$N%60 bbj_slurm.sh
# Environment (defaults, Randi): BBJ_ROOT=/ess/scratch/scratch1/qinhe/bbj  ENV_BIN=~/miniconda3/envs/carma/bin
#SBATCH --job-name=bbj_ld_fit
#SBATCH --partition=tier2q,tier1q
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=02:00:00
#SBATCH --output=/ess/scratch/scratch1/qinhe/bbj/logs/bbj_%A_%a.out
set -euo pipefail

BBJ_ROOT=${BBJ_ROOT:-/ess/scratch/scratch1/qinhe/bbj}
ENV_BIN=${ENV_BIN:-$HOME/miniconda3/envs/carma/bin}
export LD_ROOT=$BBJ_ROOT/ld BBJ_DIR=$BBJ_ROOT/finemap BBJ_INPUTS=$BBJ_ROOT/inputs BBJ_OUT=$BBJ_ROOT/fit
export RSCRIPT=$ENV_BIN/Rscript TMPDIR=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4} OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"   # Slurm runs a spool copy of this script

LOCI=$BBJ_INPUTS/loci_bbj.txt
NL=$(grep -c . "$LOCI")
i=$(( SLURM_ARRAY_TASK_ID - 1 ))
SOURCES=(eas_panukb eas_gnomad)
src=${SOURCES[$(( i / NL ))]}
locus=$(grep . "$LOCI" | sed -n "$(( i % NL + 1 ))p")
flavor=${src#eas_}

echo "[$(date '+%F %T')] $locus $src on $(hostname)"
"$ENV_BIN/python" build_ld_panukb.py "$LD_ROOT" --pop EAS --flavor "$flavor" --loci "$locus" \
  --master "$BBJ_INPUTS/master_bbj.tsv.gz" --cache "$BBJ_ROOT/cache_$flavor" --workers 4
# s.tsv is per source and shared by many tasks: each task writes its own and they are merged afterwards
"$ENV_BIN/python" bbj_fit.py --source "$src" --loci "$locus" --jobs 1 --s-file "$BBJ_OUT/$src/s_parts/$locus.tsv"
echo "[$(date '+%F %T')] done"
