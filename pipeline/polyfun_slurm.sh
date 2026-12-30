#!/usr/bin/env bash
# PolyFun UK Biobank LD for the platelet loci: download each 3 Mb window, cut its loci, delete it (build_ld_eur_polyfun.py),
# then compare each locus's LD with Pan-UKB's (ld_vs_panukb.py). Resumable: resubmit the same array.
#   sbatch --export=ALL --array=1-120%40 polyfun_slurm.sh        (ONLY=window,... for a pilot, --array=1-1)
#SBATCH --job-name=pfbuild
#SBATCH --partition=tier1q,tier2q
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=/ess/scratch/scratch1/qinhe/panukb_plt/logs/pfbuild_%A_%a.out
set -euo pipefail
BBJ_ROOT=${BBJ_ROOT:-/ess/scratch/scratch1/qinhe/panukb_plt}
PY=${ENV_BIN:-$HOME/miniconda3/envs/carma/bin}/python
export LD_ROOT=$BBJ_ROOT/ld MASTER_TABLE=$BBJ_ROOT/inputs/master_panukb.tsv.gz OMP_NUM_THREADS=2
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
W=$BBJ_ROOT/inputs/polyfun_windows_panukb.tsv
T=$(mktemp -d "${SLURM_TMPDIR:-/tmp}/pf_XXXXXX"); trap 'rm -rf "$T"' EXIT
"$PY" build_ld_eur_polyfun.py "$MASTER_TABLE" "$BBJ_ROOT/polyfun_build" "$T" --workers 1 --windows "$W" ${ONLY:+--only "$ONLY"} \
  --start "$SLURM_ARRAY_TASK_ID" --step "$SLURM_ARRAY_TASK_COUNT"
"$PY" ld_vs_panukb.py --windows "$W" ${ONLY:+--only "$ONLY"} --start "$SLURM_ARRAY_TASK_ID" --step "$SLURM_ARRAY_TASK_COUNT" \
  --out "$BBJ_ROOT/polyfun_build/ld_vs_panukb"
