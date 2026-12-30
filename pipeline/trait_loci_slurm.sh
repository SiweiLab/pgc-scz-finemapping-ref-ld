#!/usr/bin/env bash
# EUR significant loci of every usable Pan-UKB trait (trait_loci.py), streamed from public S3. %40 limits the downloads.
#   sbatch --array=1-308%40 trait_loci_slurm.sh        Resumable: resubmit the same array.
#SBATCH --job-name=trloci
#SBATCH --partition=tier1q,tier2q
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=12:00:00
#SBATCH --output=/ess/scratch/scratch1/qinhe/panukb_plt/logs/trloci_%A_%a.out
set -euo pipefail
R=${BBJ_ROOT:-/ess/scratch/scratch1/qinhe/panukb_plt}
export TMPDIR=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
"${ENV_BIN:-$HOME/miniconda3/envs/carma/bin}/python" trait_loci.py "$R/inputs/traits_eur924.tsv" "${OUT:-$R/trait_loci}" \
  --bfile-prefix "$R/ref/1000G_EUR_Phase3_plink/1000G.EUR.QC." --plink2 "$HOME/packages/plink2" ${ONLY:+--only "$ONLY"} \
  --start "$SLURM_ARRAY_TASK_ID" --step "$SLURM_ARRAY_TASK_COUNT"
