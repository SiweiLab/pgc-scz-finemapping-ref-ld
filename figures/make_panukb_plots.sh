#!/usr/bin/env bash
# The Pan-UKB platelet figures (figures/output/panukb_*; gitignored): before variant QC and after QC (QC v1, primary).
#   panukb_{before,after}_qc_pr.png  precision-recall + exact recovery, all four arms; unconverged fits make no calls
#                                    (converged/total in the legend)
#   panukb_{before,after}_qc_s.png   s by arm and convergence, benchmark s as a reference; Mann-Whitney P per arm
# Seconds, except the s plots, which read each fit's .fit.txt from the laptop fit trees (W). Run from anywhere.
set -euo pipefail
cd "$(dirname "$0")"
R=../results/panukb_plt W=${W:-$HOME/work/panukb_plt}
# before QC: the set with the UKB WGS z arm once it is scored (run_scores.sh), else the three panels
B=$R/manuscript/bench_ms_incs_wgsz_dropunconv; [ -f $B/summary_manuscript.csv ] || B=$R/manuscript/bench_ms_incs_dropunconv
BS=$R/manuscript/bench_ms_incs_wgsz;           [ -f $BS/summary_manuscript.csv ] || BS=$R/manuscript/bench_ms_incs

python3 plot_panukb_pr_recovery.py --res $B --title "Before QC" --out output/panukb_before_qc_pr.png
python3 plot_panukb_pr_recovery.py --res $R/qc1/bench_qc_incs_wgsz_dropunconv --title "After QC" --out output/panukb_after_qc_pr.png
python3 plot_panukb_s_convergence.py $BS $W/fit_cmp_unqc output/panukb_before_qc_s.png \
  --bench-s $W/fit/eur_panukb/s_parts --title "Before QC: s by reference LD and convergence (836 loci)"
python3 plot_panukb_s_convergence.py $R/qc1/bench_qc_incs_wgsz $W/fit_cmp_qc output/panukb_after_qc_s.png \
  --bench-s $W/fit_qc/eur_panukb/s_parts --title "After QC: s by reference LD and convergence (832 loci)"
