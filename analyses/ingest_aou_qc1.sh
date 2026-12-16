#!/usr/bin/env bash
# Ingest the AoU QC1 checks branch (pipeline/prompts/aou_panukb_qc1_checks.md) and rebuild the Pan-UKB tables.
#   bash analyses/ingest_aou_qc1.sh [BRANCH]          (default origin/aou-eur-panukb-qc1-checks)
# Reads the branch without checking it out. Writes local copies under ~/work/panukb_plt (not git):
#   fit_cmp_qc/eur_aou/checks/*.summary.tsv, features_qc1/features_eur_aou.tsv,
#   fit_cmp_qc_iter500/  (fit_cmp_qc with the 15 unconverged AoU loci replaced by their 500-iteration refits)
# and in the repo: results/panukb_plt/qc1/{discordance,bench_qc_incs_iter500,bench_qc_iter500}, iter500_loci.csv,
# report_tables.md. Commit nothing; review first.
set -euo pipefail
BR=${1:-origin/aou-eur-panukb-qc1-checks}
REPO=$(cd "$(dirname "$0")/.." && pwd)
W=$HOME/work/panukb_plt
R=$REPO/results/panukb_plt
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

git -C "$REPO" fetch -q origin
git -C "$REPO" archive "$BR" results/aou_qc1 | tar -x -C "$TMP"
A=$TMP/results/aou_qc1
echo "branch $BR: $(git -C "$REPO" log -1 --format='%h %ad %s' --date=iso "$BR")"
echo "checks $(ls "$A"/checks/*.summary.tsv | wc -l) (expect 843), features rows $(($(wc -l < "$A"/features_eur_aou.tsv) - 1)) (expect 843)," \
     "iter500 fits $(ls "$A"/iter500/eur_aou/manuscript/*.tsv.gz | wc -l) (expect 15)"

# 1. checks and features
mkdir -p "$W/fit_cmp_qc/eur_aou/checks" "$W/features_qc1"
cp "$A"/checks/*.summary.tsv "$W/fit_cmp_qc/eur_aou/checks/"
cp "$A"/features_eur_aou.tsv "$W/features_qc1/features_eur_aou.tsv"

# 2. fit tree with the 500-iteration AoU refits swapped in (symlinks; the original fit_cmp_qc is untouched)
I=$W/fit_cmp_qc_iter500
rm -rf "$I"; mkdir -p "$I/eur_aou/manuscript" "$I/eur_aou/s_parts"
for p in eur_gnomad eur_gctb; do ln -s "$W/fit_cmp_qc/$p" "$I/$p"; done
for f in "$W"/fit_cmp_qc/eur_aou/manuscript/*; do ln -s "$f" "$I/eur_aou/manuscript/"; done
for f in "$A"/iter500/eur_aou/manuscript/*; do rm -f "$I/eur_aou/manuscript/$(basename "$f")"; cp "$f" "$I/eur_aou/manuscript/"; done
cp "$W/fit_cmp_qc/eur_aou/s.tsv" "$I/eur_aou/s_parts/a_iter100.tsv"
cp "$A"/iter500/eur_aou/s.tsv "$I/eur_aou/s_parts/b_iter500.tsv"     # later file wins per locus

# 3. per-locus convergence, 100 vs 500 iterations
python3 - "$W/fit_cmp_qc/eur_aou/manuscript" "$A/iter500/eur_aou/manuscript" "$R/qc1/iter500_loci.csv" <<'EOF'
import glob, os, sys, pandas as pd
def fit(d, L):
    kv = dict(x.split("=", 1) for x in open(os.path.join(d, L + ".fit.txt")).read().split())
    t = pd.read_csv(os.path.join(d, L + ".tsv.gz"), sep="\t")
    cs = t["cs"].fillna(-1)
    return kv["converged"], int(kv["niter"]), cs[cs != -1].nunique(), round(t.pip.max(), 3)
rows = []
for f in sorted(glob.glob(os.path.join(sys.argv[2], "*.fit.txt"))):
    L = os.path.basename(f)[:-8]
    a, b = fit(sys.argv[1], L), fit(sys.argv[2], L)
    rows.append(dict(locus=L, converged_100=a[0], niter_100=a[1], n_cs_100=a[2], max_pip_100=a[3],
                     converged_500=b[0], niter_500=b[1], n_cs_500=b[2], max_pip_500=b[3]))
d = pd.DataFrame(rows); d.to_csv(sys.argv[3], index=False)
print(d.to_string(index=False)); print(f"converged at 500: {(d.converged_500 == 'TRUE').sum()}/{len(d)}")
EOF

# 4. rescore and rebuild
cd "$REPO/analyses"
sc() { python3 score_bbj.py --cohort PANUKB --sources eur_gnomad,eur_gctb,eur_aou --fit "$I" "$@"; }
sc --bbj "$W/bench_qc_incs" --out "$R/qc1/bench_qc_incs_iter500" > "$R/qc1/bench_qc_incs_iter500.log" 2>&1 &
sc --bbj "$W/bench_qc" --out "$R/qc1/bench_qc_iter500" > "$R/qc1/bench_qc_iter500.log" 2>&1 &
python3 discordance_eval.py --fit "$W/fit_cmp_qc" --labels "$R/qc1/bench_qc_incs" --features "$W/features_qc1" \
  --panels eur_gnomad,eur_gctb,eur_aou --out "$R/qc1/discordance" > "$R/qc1/discordance.log" 2>&1 &
wait
cd "$R" && python3 report_tables.py > report_tables.md
cp "$A/REPORT.md" "$R/qc1/aou_qc1_REPORT.md"
echo "done: review git status, results/panukb_plt/report_tables.md and results/panukb_plt/qc1/aou_qc1_REPORT.md"
