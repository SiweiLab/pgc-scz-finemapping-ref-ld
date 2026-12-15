#!/usr/bin/env bash
# AoU LD for the second examples: build the LD for a study's regions from the AoU v9 ACAF splitMT, then fit SuSiE
# (bbj_fit.py) and run the LD checks (bbj_checks.py: s, kriging, SLALOM). Run on the AoU Workbench, on a Hail
# (Dataproc) cluster. AOU_STUDY picks the study:
#   bbj     (default) BBJ, 245 autosomal regions, AoU EAS (12,374), SuSiE modes kanai and erv_false
#   panukb  Pan-UKB EUR platelet count, 843 PGC3-rule loci, AoU EUR (267,101, the manuscript's AoU-267k panel),
#           SuSiE with the manuscript's settings (mode manuscript)
#
# Usage:  [AOU_STUDY=panukb] bash run_bbj_aou.sh [all | check | pilot | build | fit | checks | export]
#   check   tools, inputs, disk, S3, the workspace bucket
#   pilot   Stage A (one Hail pass over every target), then the LD at 3 pilot regions, accepted only if PSD and its
#           rows correlate with the Pan-UKB panel of the same ancestry (built here from public S3) at median >= 0.8
#   build   the other regions (reuses the Stage A checkpoint), then a count of the built regions
#   bed_test  faster build path, acceptance: export one chromosome (BED_TEST_CHROM, default chr10) of the Stage A
#           checkpoint as PLINK .bed to the bucket, recompute the regions on it that build already made (corr_bed_aou.py,
#           in finemap_env) and compare: identical variant tables, R to <= 1e-6. Runs beside a running build (own lock).
#   bed     faster build path: export every chromosome as .bed (resumes), then corr_bed_aou.py for the regions not yet
#           built, into the same tree as build. Needs a passing bed_test, and the build stage stopped (shared lock).
#   fit     SuSiE in the study's modes for every region (resumable)
#   checks  s, kriging and SLALOM for every region (resumable)
#   export  the fit tables (PIPs, CSs) and the check summaries into one tarball in the bucket. No LD, genotypes or
#           sample IDs leave the Workbench; the PIP tables carry only the study's own public z and the fitted PIPs.
# Every stage resumes: rerun the same command after an interruption. Detached:
#   setsid nohup bash run_bbj_aou.sh all &> ~/work/bbj_aou.log &
#   AOU_STUDY=panukb setsid nohup bash run_bbj_aou.sh all &> ~/work/panukb_aou.log &
#
# Inputs (one tarball per study, uploaded to the bucket from the laptop, all public data or derived from it):
#   bbj:    $WORKSPACE_BUCKET/bbj/bbj_inputs.tar.gz  ->  finemap/BBJ.*.Kanai2021.SuSiE.tsv.gz, inputs/master_bbj.tsv.gz,
#                                                inputs/loci_bbj.txt, inputs/hg38_targets/ (with all_targets.tsv)
#   panukb: $WORKSPACE_BUCKET/panukb/panukb_inputs.tar.gz  ->  finemap/PANUKB.Plt.Kanai2021.SuSiE.tsv.gz (Pan-UKB EUR
#                                                GWAS on the loci), inputs/master_panukb.tsv.gz, inputs/loci_panukb.txt,
#                                                inputs/hg38_targets/ (with all_targets.tsv)
# Environment (defaults): BBJ_ROOT=~/work/$AOU_STUDY  HAIL_PY=python3 (the cluster's Hail python)
#   PY=$FINEMAP_ENV/bin/python (numpy pandas scipy lz4; Rscript with susieR 0.14.2 beside it)  JOBS=cores/4, at most 8
set -euo pipefail

STAGE=${1:-all}
case $STAGE in all|check|pilot|build|bed_test|bed|fit|checks|export) ;;
  *) echo "usage: $0 [all|check|pilot|build|bed_test|bed|fit|checks|export]" >&2; exit 2;; esac
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/.." && pwd)
: "${WORKSPACE_BUCKET:?WORKSPACE_BUCKET is not set (the Workbench sets it)}"
: "${GOOGLE_PROJECT:?GOOGLE_PROJECT is not set (the Workbench sets it)}"
AOU_STUDY=${AOU_STUDY:-bbj}
case $AOU_STUDY in
  bbj)    export COHORT=BBJ; ANC=eas; EXPECTED_N=12374; N_REGIONS=245; N_TABLES=7; MODES=${MODES:-kanai,erv_false}
          # three regions; the first two overlap (one shares variants with the other), so the pilot tests shared targets
          PILOT=chr10_103959834_106959834_IS,chr10_104218428_107218428_Plt,chr19_39942597_42942597_COPD ;;
  panukb) export COHORT=PANUKB; ANC=eur; EXPECTED_N=267101; N_REGIONS=843; N_TABLES=1; MODES=${MODES:-manuscript}
          PILOT=chr10_101080163_101589089_Plt,chr12_22060024_22660292_Plt,chr16_1653840_2275673_Plt
          MIN_FREE_GB=${MIN_FREE_GB:-250} ;;
  *) echo "AOU_STUDY must be bbj or panukb" >&2; exit 2 ;;
esac
POP=$(tr a-z A-Z <<< "$ANC")
SRC=${ANC}_aou
COH=$(tr A-Z a-z <<< "$COHORT")
export BBJ_ROOT=${BBJ_ROOT:-$HOME/work/$AOU_STUDY}
export LD_ROOT=${LD_ROOT:-$BBJ_ROOT/ld} BBJ_DIR=${BBJ_DIR:-$BBJ_ROOT/finemap} BBJ_INPUTS=${BBJ_INPUTS:-$BBJ_ROOT/inputs} BBJ_OUT=${BBJ_OUT:-$BBJ_ROOT/fit}
# BBJ_OUT and KEEP_FILE (bbj_fit.py) give a variant-QC refit its own tree, e.g. BBJ_OUT=$BBJ_ROOT/fit_qc;
# LD_ROOT points the fit at another LD tree (e.g. PC-adjusted LD from corr_bed_aou.py --pcs);
# BBJ_DIR, BBJ_INPUTS and LOCI at re-defined loci (e.g. the variant-QC re-clump: finemap_qc2, inputs_qc2, ld_qc2)
ENVDIR=${FINEMAP_ENV:-$HOME/envs/finemap_env}
PY=${PY:-$([ -x "$ENVDIR/bin/python" ] && echo "$ENVDIR/bin/python" || echo python3)}
export RSCRIPT=${RSCRIPT:-$(dirname "$PY")/Rscript}
HAIL_PY=${HAIL_PY:-python3}
CORES=$(nproc 2>/dev/null || echo 4)
JOBS=${JOBS:-$(( CORES / 4 > 8 ? 8 : (CORES / 4 > 0 ? CORES / 4 : 1) ))}
AOU_OUT=$BBJ_ROOT/aou_build
BUCKET=$WORKSPACE_BUCKET/$AOU_STUDY
CKPT=$BUCKET/${ANC}_targets.mt
TARGETS=$BBJ_INPUTS/hg38_targets
LOCI=${LOCI:-$BBJ_INPUTS/loci_auto.txt}
MASTER=$BBJ_INPUTS/master_$COH.tsv.gz
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-4}
mkdir -p "$BBJ_ROOT/logs"

say() { echo "[$(date '+%F %T')] $*"; }
die() { say "STOP: $*" >&2; exit 1; }

LOCK=$BBJ_ROOT/.lock
[ "$STAGE" = bed_test ] && LOCK=$BBJ_ROOT/.lock_bed_test     # writes only its own dirs: may run beside build
mkdir "$LOCK" 2>/dev/null || die "$LOCK exists: another run is going, or one was killed (then: rmdir $LOCK)"
trap 'rmdir "$LOCK"' EXIT

n_built() { find -L "$LD_ROOT/ld_per_anc_$SRC" -mindepth 2 -maxdepth 2 -name snps.tsv.gz 2>/dev/null | wc -l | tr -d ' '; }

fetch_inputs() {
  [ -s "$TARGETS/intervals.tsv" ] && [ -s "$MASTER" ] && return 0
  say "inputs: $BUCKET/${AOU_STUDY}_inputs.tar.gz"
  gsutil -q cp "$BUCKET/${AOU_STUDY}_inputs.tar.gz" "$BBJ_ROOT/" || die "upload ${AOU_STUDY}_inputs.tar.gz to $BUCKET first"
  tar -xzf "$BBJ_ROOT/${AOU_STUDY}_inputs.tar.gz" -C "$BBJ_ROOT"
}

stage_check() {
  say "check: $AOU_STUDY ($COHORT, AoU $POP), $PY, $RSCRIPT, $HAIL_PY, $JOBS jobs, commit $(git -C "$REPO" rev-parse --short HEAD 2>/dev/null || echo unknown)"
  "$PY" -c 'import numpy, pandas, scipy, lz4.block' || die "$PY lacks numpy/pandas/scipy/lz4; set PY="
  "$RSCRIPT" -e 'stopifnot(packageVersion("susieR") == "0.14.2")' >/dev/null || die "$RSCRIPT lacks susieR 0.14.2"
  "$HAIL_PY" -c 'import hail' || die "$HAIL_PY has no Hail: run on the Hail cluster or set HAIL_PY="
  fetch_inputs
  local n
  n=$(ls "$TARGETS"/*_hg38_targets.tsv | wc -l); [ "$n" -eq "$N_REGIONS" ] || die "$TARGETS has $n of $N_REGIONS target files"
  [ -s "$TARGETS/all_targets.tsv" ] || die "$TARGETS/all_targets.tsv missing"
  n=$(ls "$BBJ_DIR"/$COHORT.*.Kanai2021.SuSiE.tsv.gz | wc -l); [ "$n" -eq "$N_TABLES" ] || die "$BBJ_DIR has $n of $N_TABLES GWAS tables"
  cut -f1 "$TARGETS/intervals.tsv" | tail -n +2 > "$LOCI"
  curl -sfI --max-time 60 -o /dev/null https://pan-ukb-us-east-1.s3.amazonaws.com/ld_release/UKBB.$POP.ldadj.bm/metadata.json \
    || die "cannot reach the Pan-UKB S3 bucket (needed for the pilot comparison)"
  gsutil -q ls "$BUCKET/" >/dev/null || die "cannot list $BUCKET"
  local free; free=$(df -Pk "$BBJ_ROOT" | awk 'NR==2 {print int($4 / 1048576)}')
  [ "$free" -ge "${MIN_FREE_GB:-150}" ] || die "$free GB free at $BBJ_ROOT; want ${MIN_FREE_GB:-150} (MIN_FREE_GB= to override)"
  gsutil -q cp "$TARGETS/all_targets.tsv" "$BUCKET/all_targets.tsv"
  say "check: ok"
}

build_aou() {
  "$HAIL_PY" "$HERE/build_ld_aou.py" --out "$AOU_OUT" --ckpt "$CKPT" --ancestry-code "$ANC" --expected-n "$EXPECTED_N" \
    --locus-intervals --targets-dir "$TARGETS" --targets-gs "$BUCKET/all_targets.tsv" --master "$MASTER" \
    --pilot "$PILOT" --pilot-check panel --gctb-dir "$LD_ROOT/ld_per_anc_${ANC}_panukb" "$@"
  mkdir -p "$LD_ROOT"
  ln -sfn "$AOU_OUT/ld_v2/$SRC" "$LD_ROOT/ld_per_anc_$SRC"
}

stage_pilot() {
  say "pilot: Pan-UKB $POP LD at the pilot regions (the comparison panel)"
  "$PY" "$HERE/build_ld_panukb.py" "$LD_ROOT" --pop "$POP" --flavor panukb --source "${ANC}_panukb" --loci "$PILOT" \
    --master "$MASTER" --cache "$BBJ_ROOT/cache_panukb"
  local skip=()
  gsutil -q ls "$CKPT/_SUCCESS" >/dev/null 2>&1 && skip=(--skip-a)
  say "pilot: AoU $POP ${skip[*]:-(Stage A first: one pass over every target)}"
  build_aou --pilot-only "${skip[@]}"
  [ -s "$AOU_OUT/pilot_acceptance.csv" ] || die "no pilot_acceptance.csv"
}

stage_build() {
  gsutil -q ls "$CKPT/_SUCCESS" >/dev/null 2>&1 || die "no Stage A checkpoint: run the pilot stage first"
  say "build: AoU $POP, all regions (log: $AOU_OUT/logs/onepass.log)"
  build_aou --skip-a --resume
  local n; n=$(n_built); say "build: $n of $(grep -c . "$LOCI") regions"
  [ "$n" -eq "$(grep -c . "$LOCI")" ] || die "$n built: rerun this stage (it resumes)"
}

BED_DIR=$BUCKET/${ANC}_bed
WORKERS=${WORKERS:-4}; THREADS=${THREADS:-8}; MEM_GB=${MEM_GB:-70}
export_bed() {
  HAIL_TMP_DIR=/tmp/bed_hail_$ANC "$HAIL_PY" "$HERE/build_ld_aou.py" --out "$BBJ_ROOT/aou_bed_export" --ckpt "$CKPT" --skip-a --ancestry-code "$ANC" \
    --expected-n "$EXPECTED_N" --locus-intervals --targets-dir "$TARGETS" --targets-gs "$BUCKET/all_targets.tsv" \
    --master "$MASTER" --export-bed "$BED_DIR" "$@"
}

stage_bed_test() {
  gsutil -q ls "$CKPT/_SUCCESS" >/dev/null 2>&1 || die "no Stage A checkpoint: run the pilot stage first"
  local c=${BED_TEST_CHROM:-chr10} out=$BBJ_ROOT/aou_build_bedtest loci
  loci=$(ls "$AOU_OUT/extract" 2>/dev/null | grep "^${c}_" | while read -r L; do
    [ -s "$AOU_OUT/extract/$L/${L}_${ANC}_R.npz" ] && echo "$L"; done | paste -sd, -)
  [ -n "$loci" ] || die "build has made no $c region to compare against"
  say "bed_test: export $c as .bed to $BED_DIR (log: $BBJ_ROOT/aou_bed_export/logs/onepass.log)"
  export_bed --export-chroms "$c"
  say "bed_test: correlation for $(tr , '\n' <<< "$loci" | wc -l | tr -d ' ') built $c regions, compared with $AOU_OUT"
  "$PY" "$HERE/corr_bed_aou.py" --bed-dir "$BED_DIR" --out "$out" --ancestry-code "$ANC" --expected-n "$EXPECTED_N" \
    --targets-dir "$TARGETS" --loci "$loci" --workers "${WORKERS_TEST:-2}" --threads "$THREADS" --mem-gb "${MEM_GB_TEST:-25}" \
    --local-dir "$BBJ_ROOT/bed_local_test" --compare "$AOU_OUT" --no-align || die "bed_test failed: $out/bed_acceptance.csv"
  say "bed_test: PASS ($out/bed_acceptance.csv; times in $out/logs/per_locus_time_bed.csv)"
}

stage_bed() {
  grep -q PASS "$BBJ_ROOT/aou_build_bedtest/logs/corr_bed.log" 2>/dev/null || die "run bed_test first (and see it pass)"
  say "bed: export every chromosome as .bed to $BED_DIR (resumes)"
  export_bed
  say "bed: correlation for the regions not yet built, $WORKERS workers x $THREADS threads (log: $AOU_OUT/logs/corr_bed.log)"
  "$PY" "$HERE/corr_bed_aou.py" --bed-dir "$BED_DIR" --out "$AOU_OUT" --ancestry-code "$ANC" --expected-n "$EXPECTED_N" \
    --targets-dir "$TARGETS" --master "$MASTER" --workers "$WORKERS" --threads "$THREADS" --mem-gb "$MEM_GB" \
    --local-dir "$BBJ_ROOT/bed_local" --resume || say "bed: some regions failed (see the log); rerun to retry"
  mkdir -p "$LD_ROOT"
  ln -sfn "$AOU_OUT/ld_v2/$SRC" "$LD_ROOT/ld_per_anc_$SRC"
  local n; n=$(n_built); say "bed: $n of $(grep -c . "$LOCI") regions"
  [ "$n" -eq "$(grep -c . "$LOCI")" ] || die "$n built: rerun this stage (it resumes)"
}

stage_fit() {
  say "fit: SuSiE ($MODES), $JOBS regions at a time (log: $BBJ_ROOT/logs/fit_$SRC.log)"
  "$PY" "$HERE/bbj_fit.py" --source "$SRC" --modes "$MODES" --jobs "$JOBS" --loci "$(paste -sd, "$LOCI")" \
    >> "$BBJ_ROOT/logs/fit_$SRC.log" 2>&1 || true
  grep -h "NOT FITTED" "$BBJ_ROOT/logs/fit_$SRC.log" | sort -u | tail -20 || true
  local m n; for m in ${MODES//,/ }; do
    n=$(ls "$BBJ_OUT/$SRC/$m/"*.tsv.gz 2>/dev/null | wc -l); say "fit: $n regions fitted ($m)"; done
}

stage_checks() {
  say "checks: s, kriging, SLALOM (log: $BBJ_ROOT/logs/checks_$SRC.log)"
  xargs -P "$JOBS" -I{} "$PY" "$HERE/bbj_checks.py" --source "$SRC" --loci {} < "$LOCI" \
    >> "$BBJ_ROOT/logs/checks_$SRC.log" 2>&1 || true
  local n; n=$(ls "$BBJ_OUT/$SRC/checks/"*.summary.tsv 2>/dev/null | wc -l); say "checks: $n regions"
}

stage_export() {
  local tag=; [ "$(basename "$BBJ_OUT")" = fit ] || tag=_$(basename "$BBJ_OUT")
  local t=$BBJ_ROOT/${AOU_STUDY}_${SRC}${tag}_results.tar.gz
  say "export: fit tables and check summaries -> $BUCKET/$(basename "$t")"
  local parts=() x m
  for m in ${MODES//,/ }; do
    [ -d "$BBJ_OUT/$SRC/$m" ] || die "no $m fits under $BBJ_OUT/$SRC"; parts+=("$SRC/$m"); done
  for x in $SRC/s.tsv $SRC/s_parts; do [ -e "$BBJ_OUT/$x" ] && parts+=("$x"); done
  ls "$BBJ_OUT/$SRC"/checks/*.summary.tsv >/dev/null 2>&1 && parts+=($(cd "$BBJ_OUT" && ls "$SRC"/checks/*.summary.tsv))
  ( cd "$BBJ_OUT" && tar -czf "$t" "${parts[@]}" ) || die "tar failed"
  cp "$AOU_OUT/filter_counts_per_locus.csv" "$AOU_OUT/pilot_acceptance.csv" "$BBJ_ROOT/" 2>/dev/null || true
  tar -tzf "$t" | grep -E '/R\.npz$|snps\.tsv\.gz$|_ids|\.incl$' && die "the tarball holds LD or sample files"
  gsutil -q cp "$t" "$BBJ_ROOT/filter_counts_per_locus.csv" "$BBJ_ROOT/pilot_acceptance.csv" "$BUCKET/"
  say "export: done ($(du -h "$t" | cut -f1))"
}

for s in check pilot build fit checks export; do
  if [ "$STAGE" = all ] || [ "$STAGE" = "$s" ]; then "stage_$s"; fi
done
case $STAGE in bed_test|bed) "stage_$STAGE" ;; esac
say "done: $STAGE"
