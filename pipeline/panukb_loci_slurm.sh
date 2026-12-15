#!/usr/bin/env bash
# Pan-UKB in-sample benchmark, step 1 on Randi: fetch the Pan-UKB GWAS and the 1000G EUR PLINK reference, then
# define PGC3-rule loci (panukb_loci.py prep, clump, loci) and the master table (bbj_master.py --cohort PANUKB).
#   sbatch panukb_loci_slurm.sh      (environment: ROOT, ENV_BIN, PLINK2, PHENO, N, TRAIT; TAG and KEEP for a
#   variant-QC rerun: loci$TAG, finemap$TAG, inputs$TAG, prep --keep $KEEP)
#SBATCH --job-name=pk_loci
#SBATCH --partition=tier2q,tier1q
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --output=/ess/scratch/scratch1/qinhe/panukb_plt/logs/loci_%j.out
set -euo pipefail
ROOT=${ROOT:-/ess/scratch/scratch1/qinhe/panukb_plt}
ENV_BIN=${ENV_BIN:-$HOME/miniconda3/envs/carma/bin}
PLINK2=${PLINK2:-$HOME/packages/plink2}
PHENO=${PHENO:-continuous-30080-both_sexes-irnt}
N=${N:-407992}
TRAIT=${TRAIT:-Plt}
TAG=${TAG:-}
KEEP=${KEEP:-}
LOCI=$ROOT/loci$TAG; FM=$ROOT/finemap$TAG; INP=$ROOT/inputs$TAG
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
REF=$ROOT/ref/1000G_EUR_Phase3_plink
mkdir -p "$ROOT"/{ref,sumstats} "$LOCI" "$FM" "$INP"
if [ ! -s "$REF/1000G.EUR.QC.22.bim" ]; then
  curl -sfL -o "$ROOT/ref/1000G_Phase3_plinkfiles.tgz" https://zenodo.org/records/10515792/files/1000G_Phase3_plinkfiles.tgz
  tar -xzf "$ROOT/ref/1000G_Phase3_plinkfiles.tgz" -C "$ROOT/ref"
fi
SS=$ROOT/sumstats/$PHENO.tsv.bgz
[ -s "$SS" ] || curl -sf -o "$SS" "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/$PHENO.tsv.bgz"
"$ENV_BIN/python" panukb_loci.py prep "$SS" "$LOCI" --bfile-prefix "$REF/1000G.EUR.QC." --n "$N" ${KEEP:+--keep "$KEEP"}
"$ENV_BIN/python" panukb_loci.py clump "$LOCI" --bfile-prefix "$REF/1000G.EUR.QC." --plink2 "$PLINK2" --threads 4
"$ENV_BIN/python" panukb_loci.py loci "$LOCI" --bfile-prefix "$REF/1000G.EUR.QC." --trait "$TRAIT"
cp "$LOCI/PANUKB.$TRAIT.Kanai2021.SuSiE.tsv.gz" "$FM/"
"$ENV_BIN/python" bbj_master.py "$FM" "$INP" --cohort PANUKB
echo "done: $(grep -c . "$INP/loci_panukb.txt") loci"
