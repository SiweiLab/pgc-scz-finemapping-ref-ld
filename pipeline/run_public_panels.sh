#!/usr/bin/env bash
# Public LD panels: SuSiEx (joint EUR + EAS) with four new LD pairs. Run on the AoU Workbench.
#
#   tag              EUR LD              EAS LD
#   gctb_panukb      GCTB (primary)      Pan-UKB EAS
#   panukb_panukb    Pan-UKB EUR         Pan-UKB EAS
#   gctb_gnomad      GCTB (primary)      gnomAD v2.1.1 EAS
#   gnomad_gnomad    gnomAD v2.1.1 NFE   gnomAD v2.1.1 EAS
# (GCTB + AoU and AoU + AoU are already in results/susiex_eur_panel/.)
#
# Same settings as the primary run: noambig, run_finemap.py's SuSiEx argv, run_params.py.
#
# Usage:  bash run_public_panels.sh [all | check | build | s | fit | score]
#   check  tools, inputs, disk, S3; then refit the primary pair at 3 loci and require the PIPs already in the repo
#   build  Pan-UKB EUR and gnomAD NFE LD (and the EAS ones, if not under LD_ROOT already): 3 loci, allele-sign check,
#          then all 250 and a check of every locus
#   s      s for the EUR panels (the EAS panels are done: results/eas_panels/)
#   fit    harmonise, fit and export each pair
#   score  compare every pair with the benchmark
# Every stage resumes: rerun the same command after an interruption. Detached:
#   setsid nohup bash run_public_panels.sh all &> ~/work/public_panels.log &
#
# Environment (defaults): LD_ROOT=~/work/ld_matrices  SS_ROOT=~/work/PGC_SCZ_sumstats  OUT=~/work/public_panels
#   PY=$FINEMAP_ENV/bin/python (needs numpy pandas scipy lz4)  JOBS=cores-2, at most 14
# Writes LD under LD_ROOT, scratch under OUT, summary tables under results/susiex_panels/. Nothing is uploaded or
# committed. No participant-level data is read.
set -euo pipefail

STAGE=${1:-all}
case $STAGE in all|check|build|s|fit|score) ;; *) echo "usage: $0 [all|check|build|s|fit|score]" >&2; exit 2;; esac
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/.." && pwd)
export LD_ROOT=${LD_ROOT:-$HOME/work/ld_matrices} SS_ROOT=${SS_ROOT:-$HOME/work/PGC_SCZ_sumstats}
OUT=${OUT:-$HOME/work/public_panels}
RES=${RES:-$REPO/results/susiex_panels}
ENVDIR=${FINEMAP_ENV:-$HOME/envs/finemap_env}
PY=${PY:-$([ -x "$ENVDIR/bin/python" ] && echo "$ENVDIR/bin/python" || echo python3)}
CORES=$(nproc 2>/dev/null || echo 4)
JOBS=${JOBS:-$(( CORES > 16 ? 14 : (CORES > 3 ? CORES - 2 : 1) ))}
LOCI=$REPO/inputs/loci_250.txt
N_LOCI=$(grep -c . "$LOCI")
PILOT=chr12_29898169_29948269,chr3_36834083_36998583,chr8_38014506_38344506
# tag:EUR source:EAS source
PAIRS="gctb_panukb:eur_gctb:eas_panukb panukb_panukb:eur_panukb:eas_panukb
       gctb_gnomad:eur_gctb:eas_gnomad gnomad_gnomad:eur_gnomad:eas_gnomad"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1   # parallel over loci, not inside BLAS
mkdir -p "$OUT" "$RES"

say() { echo "[$(date '+%F %T')] $*"; }
die() { say "STOP: $*" >&2; exit 1; }

# Two copies at once would race on the same files. The lock goes when this script exits.
LOCK=$OUT/.lock
mkdir "$LOCK" 2>/dev/null || die "$LOCK exists: another run is going, or one was killed (then: rmdir $LOCK)"
trap 'rmdir "$LOCK"' EXIT

# harmonise TREE EUR EAS [loci, comma-separated]: SuSiEx inputs; a locus with a log is done
harmonise() {
  local tree=$1 eur=$2 eas=$3 only=${4:-} todo
  mkdir -p "$tree/_logs" "$tree/_stdout"
  # a tree belongs to one pair: never mix two
  if [ -f "$tree/PAIR" ]; then [ "$(cat "$tree/PAIR")" = "$eur $eas" ] || die "$tree was built for $(cat "$tree/PAIR")"
  else echo "$eur $eas" > "$tree/PAIR"; fi
  todo=$( { if [ -n "$only" ]; then tr , '\n' <<< "$only"; else cat "$LOCI"; fi; } |
          while read -r l; do [ -z "$l" ] || [ -s "$tree/_logs/$l.json" ] || echo "$l"; done )
  [ -n "$todo" ] || return 0
  xargs -P $(( JOBS < 6 ? JOBS : 6 )) -I{} sh -c \
    '"$1" "$2" --loci "$6" --out "$3" --arms susiex --drop-ambiguous --eur-ld "$4" --eas-ld "$5" > "$3/_stdout/$6.out" 2>&1 \
     || { echo "FAIL harmonise $6"; tail -3 "$3/_stdout/$6.out"; exit 255; }' \
    _ "$PY" "$HERE/harmonize.py" "$tree" "$eur" "$eas" {} <<< "$todo" || die "harmonise failed in $tree"
}

# fit TREE WORK [loci]
fit() {
  HARMONIZED_INPUTS=$1 PRIMARY_WORK=$2 "$PY" "$HERE/run_finemap.py" --arms SuSiEx --no-backup --jobs "$JOBS" ${3:+--loci "$3"}
}

n_built() { find -L "$LD_ROOT/ld_per_anc_$1" -mindepth 2 -maxdepth 2 -name snps.tsv.gz 2>/dev/null | wc -l | tr -d ' '; }

stage_check() {
  say "check: $PY, $JOBS jobs, commit $(git -C "$REPO" rev-parse --short HEAD 2>/dev/null || echo unknown)"
  "$PY" -c 'import numpy, pandas, scipy' || die "$PY lacks numpy/pandas/scipy; set PY="
  "$PY" -c 'import lz4.block' || die "lz4 missing: $PY -m pip install lz4"
  local p n u free
  for p in eur_gctb eur_aou eas_aou; do
    n=$(n_built $p); [ "$n" -eq "$N_LOCI" ] || die "$LD_ROOT/ld_per_anc_$p has $n of $N_LOCI loci"
  done
  for p in eur eas; do
    n=$(find -L "$SS_ROOT/${p}_sumstats" -name '*_sumstats.tsv.gz' | wc -l)
    [ "$n" -ge "$N_LOCI" ] || die "$SS_ROOT/${p}_sumstats has $n of $N_LOCI loci"
  done
  for u in https://pan-ukb-us-east-1.s3.amazonaws.com/ld_release/UKBB.EUR.ldadj.bm/metadata.json \
           https://gnomad-public-us-east-1.s3.amazonaws.com/release/2.1.1/ld/gnomad.genomes.r2.1.1.nfe.common.adj.ld.bm/metadata.json; do
    curl -sfI --max-time 60 -o /dev/null "$u" || die "cannot reach $u"
  done
  for p in "$OUT" "$LD_ROOT"; do
    free=$(df -Pk "$p" | awk 'NR==2 {print int($4 / 1048576)}')
    [ "$free" -ge "${MIN_FREE_GB:-40}" ] || die "$free GB free at $p; want ${MIN_FREE_GB:-40} (MIN_FREE_GB= to override)"
  done
  say "check: refitting the primary pair at 3 loci"
  rm -rf "$OUT/inputs/repro" "$OUT/fits/repro"     # always a fresh fit, never a resumed one
  harmonise "$OUT/inputs/repro" eur_gctb eas_aou $PILOT
  fit "$OUT/inputs/repro" "$OUT/fits/repro" $PILOT
  "$PY" "$REPO/analyses/export_susiex_panels.py" repro "$OUT/fits/repro" "$OUT/inputs/repro" "$OUT/repro" \
    --loci $PILOT --compare "$REPO/results/susiex_eur_panel/susiex_gctb_noambig_pip.csv.gz"
}

stage_build() {
  local src pop flavor x
  for x in eur_panukb:EUR:panukb eur_gnomad:NFE:gnomad eas_panukb:EAS:panukb eas_gnomad:EAS:gnomad; do
    IFS=: read -r src pop flavor <<< "$x"
    build() { "$PY" "$HERE/build_ld_panukb.py" "$LD_ROOT" --pop "$pop" --flavor "$flavor" --source "$src" --cache "$OUT/cache" "$@"; }
    say "build: $src, pilot"
    build --loci $PILOT
    "$PY" "$HERE/check_ld_panel.py" "$src" "${src%%_*}_aou" --loci $PILOT
    say "build: $src, all loci (log: $RES/build_$src.log)"
    build >> "$RES/build_$src.log" 2>&1 || { tail -2 "$RES/build_$src.log"; die "$src: rerun to retry the failed loci"; }
    [ "$(n_built "$src")" -eq "$N_LOCI" ] || die "$src: $(n_built "$src") of $N_LOCI loci"
  done
  say "build: sign check of every public panel against AoU, all loci"
  for src in eur_panukb eur_gnomad eas_panukb eas_gnomad; do
    "$PY" "$HERE/check_ld_panel.py" "$src" "${src%%_*}_aou" --out "$RES/check_$src.csv"
  done
}

stage_s() {
  say "s: EUR panels"
  "$PY" "$REPO/analyses/s_public_panels.py" --out "$RES" --jobs $(( JOBS < 6 ? JOBS : 6 ))
}

stage_fit() {
  local x tag eur eas
  for x in $PAIRS; do
    IFS=: read -r tag eur eas <<< "$x"
    say "fit: $tag ($eur + $eas)"
    harmonise "$OUT/inputs/$tag" "$eur" "$eas"
    fit "$OUT/inputs/$tag" "$OUT/fits/$tag"
    "$PY" "$REPO/analyses/export_susiex_panels.py" "$tag" "$OUT/fits/$tag" "$OUT/inputs/$tag" "$RES"
  done
}

stage_score() {
  say "score"
  "$PY" "$REPO/analyses/score_susiex_panels.py" --require-all --out "$RES" | tee "$RES/score.txt"
}

for s in check build s fit score; do
  if [ "$STAGE" = all ] || [ "$STAGE" = "$s" ]; then "stage_$s"; fi
done
say "done: $STAGE. Results in $RES"
if [ "$STAGE" = all ] || [ "$STAGE" = score ]; then
  echo "To commit (the Workbench's global gitignore hides new files, hence -f):"
  echo "  git -C $REPO add -f results/susiex_panels && git -C $REPO commit -m 'SuSiEx with public LD panels'"
fi
