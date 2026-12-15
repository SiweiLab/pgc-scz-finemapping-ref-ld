#!/usr/bin/env bash
# Pan-UKB platelet example on a Slurm cluster (Randi): one array task = one (locus, LD source) pair.
# Each task builds the locus's LD from public S3 if missing (build_ld_panukb.py: eur_panukb, eur_gnomad; eur_gctb is
# built beforehand) and then fits SuSiE (bbj_fit.py). Both steps skip work already done, so the array can be
# resubmitted after failures.
#
# Submit (from the repo's pipeline/ directory):
#   N=$(( $(grep -c . $LOCI) * <number of sources> ))
#   LOCI=... SOURCES="eur_panukb eur_gnomad eur_gctb" sbatch --export=ALL --array=1-$N%100 bbj_slurm.sh
# Environment (defaults, Randi): BBJ_ROOT=/ess/scratch/scratch1/qinhe/panukb_plt  ENV_BIN=~/miniconda3/envs/carma/bin
#   COHORT=PANUKB  SOURCES="eur_panukb eur_gnomad"  MODES=manuscript; LD_ROOT, BBJ_DIR, BBJ_INPUTS, BBJ_OUT, LOCI
#SBATCH --job-name=bbj_ld_fit
#SBATCH --partition=tier2q,tier1q
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=02:00:00
#SBATCH --output=/ess/scratch/scratch1/qinhe/panukb_plt/logs/fit_%A_%a.out
set -euo pipefail

BBJ_ROOT=${BBJ_ROOT:-/ess/scratch/scratch1/qinhe/panukb_plt}
ENV_BIN=${ENV_BIN:-$HOME/miniconda3/envs/carma/bin}
export COHORT=${COHORT:-PANUKB}
# LD_ROOT, BBJ_DIR, BBJ_INPUTS overridable for re-defined loci (e.g. ld_qc2, finemap_qc2, inputs_qc2)
export LD_ROOT=${LD_ROOT:-$BBJ_ROOT/ld} BBJ_DIR=${BBJ_DIR:-$BBJ_ROOT/finemap} BBJ_INPUTS=${BBJ_INPUTS:-$BBJ_ROOT/inputs} BBJ_OUT=${BBJ_OUT:-$BBJ_ROOT/fit}
export RSCRIPT=$ENV_BIN/Rscript TMPDIR=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4} OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"   # Slurm runs a spool copy of this script

LOCI=${LOCI:-$BBJ_INPUTS/loci_$(tr A-Z a-z <<< "$COHORT").txt}   # LOCI= to run a subset (e.g. by size)
NL=$(grep -c . "$LOCI")
i=$(( SLURM_ARRAY_TASK_ID - 1 ))
read -r -a SOURCES <<< "${SOURCES:-eur_panukb eur_gnomad}"
src=${SOURCES[$(( i / NL ))]}
locus=$(grep . "$LOCI" | sed -n "$(( i % NL + 1 ))p")
flavor=${src#*_}
case $src in eur_panukb) pop=EUR;; eur_gnomad) pop=NFE;;
  eur_gctb) pop=;;     # built beforehand for all loci (build_ld_eur_gctb.py), linked as $LD_ROOT/ld_per_anc_eur_gctb
  *) echo "no public build for $src" >&2; exit 2;; esac

echo "[$(date '+%F %T')] $locus $src on $(hostname)"
[ -z "$pop" ] || "$ENV_BIN/python" build_ld_panukb.py "$LD_ROOT" --pop "$pop" --flavor "$flavor" --source "$src" --loci "$locus" \
  --master "$BBJ_INPUTS/master_$(tr A-Z a-z <<< "$COHORT").tsv.gz" --cache "$BBJ_ROOT/cache_$flavor" --workers 4
# s.tsv is per source and shared by many tasks: each task writes its own and they are merged afterwards
"$ENV_BIN/python" bbj_fit.py --source "$src" --loci "$locus" --modes "${MODES:-manuscript}" --jobs 1 --s-file "$BBJ_OUT/$src/s_parts/$locus.tsv"
echo "[$(date '+%F %T')] done"
