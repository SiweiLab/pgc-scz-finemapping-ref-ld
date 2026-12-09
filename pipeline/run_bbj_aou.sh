#!/usr/bin/env bash
# BBJ second example, AoU EAS LD: build the LD for the 245 autosomal BBJ regions from the AoU v9 ACAF splitMT, then fit
# SuSiE (bbj_fit.py, both modes) and run the LD checks (bbj_checks.py: s, kriging, SLALOM). Run on the AoU Workbench,
# on a Hail (Dataproc) cluster.
#
# Usage:  bash run_bbj_aou.sh [all | check | pilot | build | fit | checks | export]
#   check   tools, inputs, disk, S3, the workspace bucket
#   pilot   Stage A (one Hail pass over every target), then the LD at 3 pilot regions, accepted only if PSD and its
#           rows correlate with Pan-UKB EAS (built here from public S3) at median >= 0.8
#   build   the other regions (reuses the Stage A checkpoint), then a count of the built regions
#   fit     SuSiE in both modes for every region (resumable)
#   checks  s, kriging and SLALOM for every region (resumable)
#   export  the fit tables (PIPs, CSs) and the check summaries into one tarball in the bucket. No LD, genotypes or
#           sample IDs leave the Workbench; the PIP tables carry only BBJ's own public z and the fitted PIPs.
# Every stage resumes: rerun the same command after an interruption. Detached:
#   setsid nohup bash run_bbj_aou.sh all &> ~/work/bbj_aou.log &
#
# Inputs (one tarball, uploaded to the bucket from the laptop, all public BBJ data or derived from it):
#   $WORKSPACE_BUCKET/bbj/bbj_inputs.tar.gz  ->  finemap/BBJ.*.Kanai2021.SuSiE.tsv.gz, inputs/master_bbj.tsv.gz,
#                                                inputs/loci_bbj.txt, inputs/hg38_targets/ (with all_targets.tsv)
# Environment (defaults): BBJ_ROOT=~/work/bbj  HAIL_PY=python3 (the cluster's Hail python)
#   PY=$FINEMAP_ENV/bin/python (numpy pandas scipy lz4; Rscript with susieR 0.14.2 beside it)  JOBS=cores/4, at most 8
set -euo pipefail

STAGE=${1:-all}
case $STAGE in all|check|pilot|build|fit|checks|export) ;; *) echo "usage: $0 [all|check|pilot|build|fit|checks|export]" >&2; exit 2;; esac
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/.." && pwd)
: "${WORKSPACE_BUCKET:?WORKSPACE_BUCKET is not set (the Workbench sets it)}"
: "${GOOGLE_PROJECT:?GOOGLE_PROJECT is not set (the Workbench sets it)}"
export BBJ_ROOT=${BBJ_ROOT:-$HOME/work/bbj}
export LD_ROOT=$BBJ_ROOT/ld BBJ_DIR=$BBJ_ROOT/finemap BBJ_INPUTS=$BBJ_ROOT/inputs BBJ_OUT=$BBJ_ROOT/fit
ENVDIR=${FINEMAP_ENV:-$HOME/envs/finemap_env}
PY=${PY:-$([ -x "$ENVDIR/bin/python" ] && echo "$ENVDIR/bin/python" || echo python3)}
export RSCRIPT=${RSCRIPT:-$(dirname "$PY")/Rscript}
HAIL_PY=${HAIL_PY:-python3}
CORES=$(nproc 2>/dev/null || echo 4)
JOBS=${JOBS:-$(( CORES / 4 > 8 ? 8 : (CORES / 4 > 0 ? CORES / 4 : 1) ))}
AOU_OUT=$BBJ_ROOT/aou_build
BUCKET=$WORKSPACE_BUCKET/bbj
CKPT=$BUCKET/eas_targets.mt
TARGETS=$BBJ_INPUTS/hg38_targets
LOCI=$BBJ_INPUTS/loci_auto.txt
# three regions; the first two overlap (one shares variants with the other), so the pilot tests shared targets
PILOT=chr10_103959834_106959834_IS,chr10_104218428_107218428_Plt,chr19_39942597_42942597_COPD
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-4}
mkdir -p "$BBJ_ROOT/logs"

say() { echo "[$(date '+%F %T')] $*"; }
die() { say "STOP: $*" >&2; exit 1; }

LOCK=$BBJ_ROOT/.lock
mkdir "$LOCK" 2>/dev/null || die "$LOCK exists: another run is going, or one was killed (then: rmdir $LOCK)"
trap 'rmdir "$LOCK"' EXIT

n_built() { find -L "$LD_ROOT/ld_per_anc_eas_aou" -mindepth 2 -maxdepth 2 -name snps.tsv.gz 2>/dev/null | wc -l | tr -d ' '; }

fetch_inputs() {
  [ -s "$TARGETS/intervals.tsv" ] && [ -s "$BBJ_INPUTS/master_bbj.tsv.gz" ] && return 0
  say "inputs: $BUCKET/bbj_inputs.tar.gz"
  gsutil -q cp "$BUCKET/bbj_inputs.tar.gz" "$BBJ_ROOT/" || die "upload bbj_inputs.tar.gz to $BUCKET first"
  tar -xzf "$BBJ_ROOT/bbj_inputs.tar.gz" -C "$BBJ_ROOT"
}

stage_check() {
  say "check: $PY, $RSCRIPT, $HAIL_PY, $JOBS jobs, commit $(git -C "$REPO" rev-parse --short HEAD 2>/dev/null || echo unknown)"
  "$PY" -c 'import numpy, pandas, scipy, lz4.block' || die "$PY lacks numpy/pandas/scipy/lz4; set PY="
  "$RSCRIPT" -e 'stopifnot(packageVersion("susieR") == "0.14.2")' >/dev/null || die "$RSCRIPT lacks susieR 0.14.2"
  "$HAIL_PY" -c 'import hail' || die "$HAIL_PY has no Hail: run on the Hail cluster or set HAIL_PY="
  fetch_inputs
  local n
  n=$(ls "$TARGETS"/*_hg38_targets.tsv | wc -l); [ "$n" -eq 245 ] || die "$TARGETS has $n of 245 target files"
  [ -s "$TARGETS/all_targets.tsv" ] || die "$TARGETS/all_targets.tsv missing"
  n=$(ls "$BBJ_DIR"/BBJ.*.Kanai2021.SuSiE.tsv.gz | wc -l); [ "$n" -eq 7 ] || die "$BBJ_DIR has $n of 7 SuSiE tables"
  cut -f1 "$TARGETS/intervals.tsv" | tail -n +2 > "$LOCI"
  curl -sfI --max-time 60 -o /dev/null https://pan-ukb-us-east-1.s3.amazonaws.com/ld_release/UKBB.EAS.ldadj.bm/metadata.json \
    || die "cannot reach the Pan-UKB S3 bucket (needed for the pilot comparison)"
  gsutil -q ls "$BUCKET/" >/dev/null || die "cannot list $BUCKET"
  local free; free=$(df -Pk "$BBJ_ROOT" | awk 'NR==2 {print int($4 / 1048576)}')
  [ "$free" -ge "${MIN_FREE_GB:-150}" ] || die "$free GB free at $BBJ_ROOT; want ${MIN_FREE_GB:-150} (MIN_FREE_GB= to override)"
  gsutil -q cp "$TARGETS/all_targets.tsv" "$BUCKET/all_targets.tsv"
  say "check: ok"
}

build_aou() {
  "$HAIL_PY" "$HERE/build_ld_aou.py" --out "$AOU_OUT" --ckpt "$CKPT" --ancestry-code eas --expected-n 12374 \
    --locus-intervals --targets-dir "$TARGETS" --targets-gs "$BUCKET/all_targets.tsv" --master "$BBJ_INPUTS/master_bbj.tsv.gz" \
    --pilot "$PILOT" --pilot-check panel --gctb-dir "$LD_ROOT/ld_per_anc_eas_panukb" "$@"
  mkdir -p "$LD_ROOT"
  ln -sfn "$AOU_OUT/ld_v2/eas_aou" "$LD_ROOT/ld_per_anc_eas_aou"
}

stage_pilot() {
  say "pilot: Pan-UKB EAS LD at the pilot regions (the comparison panel)"
  "$PY" "$HERE/build_ld_panukb.py" "$LD_ROOT" --pop EAS --flavor panukb --loci "$PILOT" \
    --master "$BBJ_INPUTS/master_bbj.tsv.gz" --cache "$BBJ_ROOT/cache_panukb"
  local skip=()
  gsutil -q ls "$CKPT/_SUCCESS" >/dev/null 2>&1 && skip=(--skip-a)
  say "pilot: AoU EAS ${skip[*]:-(Stage A first: one pass over every target)}"
  build_aou --pilot-only "${skip[@]}"
  [ -s "$AOU_OUT/pilot_acceptance.csv" ] || die "no pilot_acceptance.csv"
}

stage_build() {
  gsutil -q ls "$CKPT/_SUCCESS" >/dev/null 2>&1 || die "no Stage A checkpoint: run the pilot stage first"
  say "build: AoU EAS, all regions (log: $AOU_OUT/logs/onepass.log)"
  build_aou --skip-a --resume
  local n; n=$(n_built); say "build: $n of $(grep -c . "$LOCI") regions"
  [ "$n" -eq "$(grep -c . "$LOCI")" ] || die "$n built: rerun this stage (it resumes)"
}

stage_fit() {
  say "fit: SuSiE, both modes, $JOBS regions at a time (log: $BBJ_ROOT/logs/fit_eas_aou.log)"
  "$PY" "$HERE/bbj_fit.py" --source eas_aou --jobs "$JOBS" --loci "$(paste -sd, "$LOCI")" \
    >> "$BBJ_ROOT/logs/fit_eas_aou.log" 2>&1 || true
  grep -h "NOT FITTED" "$BBJ_ROOT/logs/fit_eas_aou.log" | sort -u | tail -20 || true
  local n; n=$(ls "$BBJ_OUT/eas_aou/erv_false/"*.tsv.gz 2>/dev/null | wc -l); say "fit: $n regions fitted (erv_false)"
}

stage_checks() {
  say "checks: s, kriging, SLALOM (log: $BBJ_ROOT/logs/checks_eas_aou.log)"
  xargs -P "$JOBS" -I{} "$PY" "$HERE/bbj_checks.py" --source eas_aou --loci {} < "$LOCI" \
    >> "$BBJ_ROOT/logs/checks_eas_aou.log" 2>&1 || true
  local n; n=$(ls "$BBJ_OUT/eas_aou/checks/"*.summary.tsv 2>/dev/null | wc -l); say "checks: $n regions"
}

stage_export() {
  local t=$BBJ_ROOT/bbj_eas_aou_results.tar.gz
  say "export: fit tables and check summaries -> $BUCKET/$(basename "$t")"
  local parts=() x
  for x in eas_aou/kanai eas_aou/erv_false eas_aou/s.tsv eas_aou/s_parts; do [ -e "$BBJ_OUT/$x" ] && parts+=("$x"); done
  [ -d "$BBJ_OUT/eas_aou/kanai" ] && [ -d "$BBJ_OUT/eas_aou/erv_false" ] || die "no fits under $BBJ_OUT/eas_aou"
  ( cd "$BBJ_OUT" && tar -czf "$t" "${parts[@]}" eas_aou/checks/*.summary.tsv ) || die "tar failed"
  cp "$AOU_OUT/filter_counts_per_locus.csv" "$AOU_OUT/pilot_acceptance.csv" "$BBJ_ROOT/" 2>/dev/null || true
  tar -tzf "$t" | grep -E '/R\.npz$|snps\.tsv\.gz$|_ids|\.incl$' && die "the tarball holds LD or sample files"
  gsutil -q cp "$t" "$BBJ_ROOT/filter_counts_per_locus.csv" "$BBJ_ROOT/pilot_acceptance.csv" "$BUCKET/"
  say "export: done ($(du -h "$t" | cut -f1))"
}

for s in check pilot build fit checks export; do
  if [ "$STAGE" = all ] || [ "$STAGE" = "$s" ]; then "stage_$s"; fi
done
say "done: $STAGE"
