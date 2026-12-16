#!/usr/bin/env bash
# Every Pan-UKB score set and discordance table in this directory .
# Inputs (not in git): ~/work/panukb_plt/{bench_*,fit*,features_qc*,qc1_lists,qc2_lists,wgs}. About 5 min on a laptop.
set -euo pipefail
cd "$(dirname "$0")/../../analyses"
W=$HOME/work/panukb_plt; R=../results/panukb_plt; L1=$W/qc1_lists; Q2=$W/qc2_lists
sc() { python3 score_bbj.py --cohort PANUKB "$@"; }
for b in bench_ms bench_ms_incs; do sc --sources eur_gnomad,eur_aou,eur_gctb --fit $W/fit --bbj $W/$b --out $R/manuscript/$b > $R/manuscript/$b.log 2>&1 & done
for b in bench_qc bench_qc_incs; do
  sc --sources eur_gnomad,eur_gctb,eur_aou --fit $W/fit_cmp_qc --bbj $W/$b --out $R/qc1/$b > $R/qc1/$b.log 2>&1 &
  sc --sources eur_gnomad,eur_gctb,eur_aou --fit $W/fit_cmp_qc --bbj $W/$b --loci-subset $L1/loci_qc1_wgs_gws.txt --out $R/qc1/${b}_624 > $R/qc1/${b}_624.log 2>&1 &
  sc --sources eur_gnomad,eur_gctb,eur_aou --fit $W/fit_cmp_qc --bbj $W/$b --loci-subset $L1/loci_qc1_gws_after_qc.txt --out $R/qc1/${b}_gws > $R/qc1/${b}_gws.log 2>&1 &
  sc --sources eur_gnomad,eur_gctb,eur_aou --fit $W/fit_cmp_qc --bbj $W/$b --loci-subset $L1/loci_qc1_allconv.txt --out $R/qc1/${b}_allconv > $R/qc1/${b}_allconv.log 2>&1 &
done; wait
for b in bench_qc2 bench_qc2_incs; do
  sc --sources eur_gnomad,eur_gctb,eur_aou,eur_wgsz --fit $W/fit_cmp_qc2 --bbj $W/$b --out $R/qc2/$b > $R/qc2/$b.log 2>&1 &
  sc --sources eur_gnomad,eur_gctb,eur_aou,eur_wgsz --fit $W/fit_cmp_qc2 --bbj $W/$b --loci-subset $W/wgs/loci_qc2_wgs_gws.txt --out $R/qc2/${b}_625 > $R/qc2/${b}_625.log 2>&1 &
done
sc --sources eur_gnomad,eur_gctb,eur_aou --fit $W/fit_cmp_qc2 --bbj $W/bench_qc2_incs --loci-subset $Q2/loci_qc2_allconv.txt --out $R/qc2/bench_qc2_incs_allconv > $R/qc2/bench_qc2_incs_allconv.log 2>&1 &
# unconverged fits make no calls (each panel's own; all loci still scored): before QC, QC v1 and QC v2
sc --sources eur_gnomad,eur_aou,eur_gctb --fit $W/fit --bbj $W/bench_ms_incs --drop-unconverged --out $R/manuscript/bench_ms_incs_dropunconv > $R/manuscript/bench_ms_incs_dropunconv.log 2>&1 &
# before QC with the UKB WGS z arm (fit_cmp_unqc: fit/ panels + fit_wgsz, all WGS-matched variants, no keep list)
sc --sources eur_gnomad,eur_gctb,eur_aou,eur_wgsz --fit $W/fit_cmp_unqc --bbj $W/bench_ms_incs --out $R/manuscript/bench_ms_incs_wgsz > $R/manuscript/bench_ms_incs_wgsz.log 2>&1 &
sc --sources eur_gnomad,eur_gctb,eur_aou,eur_wgsz --fit $W/fit_cmp_unqc --bbj $W/bench_ms_incs --drop-unconverged --out $R/manuscript/bench_ms_incs_wgsz_dropunconv > $R/manuscript/bench_ms_incs_wgsz_dropunconv.log 2>&1 &
sc --sources eur_gnomad,eur_gctb,eur_aou --fit $W/fit_cmp_qc --bbj $W/bench_qc_incs --drop-unconverged --out $R/qc1/bench_qc_incs_dropunconv > $R/qc1/bench_qc_incs_dropunconv.log 2>&1 &
sc --sources eur_gnomad,eur_gctb,eur_aou --fit $W/fit_cmp_qc2 --bbj $W/bench_qc2_incs --drop-unconverged --out $R/qc2/bench_qc2_incs_dropunconv > $R/qc2/bench_qc2_incs_dropunconv.log 2>&1 &
# the WGS-z arm (UKB WGS GWAS z + Pan-UKB LD) on QC v1, and QC v2 with unconverged fits dropped
sc --sources eur_gnomad,eur_gctb,eur_aou,eur_wgsz --fit $W/fit_cmp_qc --bbj $W/bench_qc_incs --out $R/qc1/bench_qc_incs_wgsz > $R/qc1/bench_qc_incs_wgsz.log 2>&1 &
sc --sources eur_gnomad,eur_gctb,eur_aou,eur_wgsz --fit $W/fit_cmp_qc --bbj $W/bench_qc_incs --drop-unconverged --out $R/qc1/bench_qc_incs_wgsz_dropunconv > $R/qc1/bench_qc_incs_wgsz_dropunconv.log 2>&1 &
sc --sources eur_wgsz --fit $W/fit_cmp_qc2 --bbj $W/bench_qc2_incs --drop-unconverged --out $R/qc2/bench_qc2_incs_wgsz_dropunconv > $R/qc2/bench_qc2_incs_wgsz_dropunconv.log 2>&1 &
# the 15 unconverged AoU loci refitted with 500 iterations (tree built by analyses/ingest_aou_qc1.sh)
if [ -d $W/fit_cmp_qc_iter500 ]; then
  for b in bench_qc bench_qc_incs; do sc --sources eur_gnomad,eur_gctb,eur_aou --fit $W/fit_cmp_qc_iter500 --bbj $W/$b --out $R/qc1/${b}_iter500 > $R/qc1/${b}_iter500.log 2>&1 & done
fi
wait
python3 discordance_eval.py --fit $W/fit_cmp_qc --labels $R/qc1/bench_qc_incs --features $W/features_qc1 --panels eur_gnomad,eur_gctb,eur_aou --out $R/qc1/discordance > $R/qc1/discordance.log 2>&1 &
python3 discordance_eval.py --fit $W/fit_cmp_qc2 --labels $R/qc2/bench_qc2_incs --features $W/features_qc2 --panels eur_gnomad,eur_gctb,eur_aou,eur_wgsz --out $R/qc2/discordance > $R/qc2/discordance.log 2>&1 &
wait
cd $R && python3 report_tables.py > report_tables.md
