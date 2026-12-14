# Workbench prompt: PC-adjusted AoU EUR LD and QC refit (Pan-UKB platelets)

Rebuild the AoU EUR LD for the 843 Pan-UKB platelet loci as the correlation of genotypes **after regressing out
genetic-ancestry PCs** (as Pan-UKB's own LD is covariate-adjusted), then refit SuSiE on the QC'd variant set exactly
as in the QC refit (`aou-eur-panukb-qc-results`), and push summary results. Only summary results leave the Workbench:
never put LD, genotypes, PCs, sample IDs or the PC basis in git or in the export.

## Background
- The PLINK export of the Stage A checkpoint is in `$BUCKET/panukb/eur_bed/` (one `.bed/.bim/.fam/.rows.tsv` per
  chromosome; the `.fam` holds checkpoint column indices, not IDs). The checkpoint is `$BUCKET/panukb/eur_targets.mt`.
  `$BUCKET` is `gs://dataproc-staging-wb-buoyant-lentil-3458` (`$WORKSPACE_BUCKET` was unset last time).
- The original (unadjusted) LD and its pre-alignment extract are under `~/work/panukb/aou_build/` and the
  QC list is `~/work/panukb/inputs/qc_keep_vkeys.txt` (from the QC refit). Neither is changed by this run.
- New code (branch `panukb-gnomad-eas-ld`):
  - `ld_corr.corr(G, Q=...)`: with Q an orthonormal basis of the centred PCs, returns the correlation of the
    mean-imputed, centred genotypes after OLS-regressing out the PCs (one pass; tested against a direct OLS-residual
    correlation to 2e-9). Without Q it is unchanged.
  - `pc_basis_aou.py` (Hail python): PCs from `ancestry_preds.tsv` (`pca_features`), in `.fam` order -> basis `.npy`.
  - `corr_bed_aou.py --pcs BASIS.npy`; `run_bbj_aou.sh` honours `LD_ROOT` (and `BBJ_OUT`, `KEEP_FILE` as before).
  - The `bed-memory-fix` changes (memory guard, in-place scaling) are merged in.
- Use `PYTHONNOUSERSITE=1` for every finemap_env python call (the `~/.local` dateutil/six problem from last time).

## Steps
1. `git fetch && git checkout panukb-gnomad-eas-ld && git pull` (merge, do not rewrite, if it diverged). Record the commit.
   Check: `grep -n "def pc_basis" pipeline/ld_corr.py`, `grep -n -- "--pcs" pipeline/corr_bed_aou.py`,
   `grep -n 'LD_ROOT=${LD_ROOT' pipeline/run_bbj_aou.sh`.
2. PC basis, in the Hail python (`python3` on the cluster), to **local disk**:
   ```
   python3 pipeline/pc_basis_aou.py --ckpt $BUCKET/panukb/eur_targets.mt --bed-dir $BUCKET/panukb/eur_bed \
     --expected-n 267101 --n-pcs 16 --out ~/work/panukb/pcs/eur_pc16
   ```
   It asserts every checkpoint sample has PCs and that a `.fam` lists 0..n-1. Paste `eur_pc16.summary.txt` into the
   report (it has no IDs). If the ancestry file path differs in this CDR, find the `ancestry_preds.tsv` that
   `build_ld_aou.py` used (`ANC` constant) and pass it with `--ancestry-preds`.
3. Pilot on 3 loci (no alignment), then compare with the unadjusted extract:
   ```
   PYTHONNOUSERSITE=1 $FINEMAP_ENV/bin/python pipeline/corr_bed_aou.py --bed-dir $BUCKET/panukb/eur_bed \
     --out ~/work/panukb/aou_build_pc_pilot --ancestry-code eur --expected-n 267101 \
     --targets-dir ~/work/panukb/inputs/hg38_targets --pcs ~/work/panukb/pcs/eur_pc16.npy \
     --loci chr10_101080163_101589089_Plt,chr12_22060024_22660292_Plt,chr16_1653840_2275673_Plt \
     --workers 3 --threads 8 --local-dir ~/work/panukb/bed_local_pc --no-align
   ```
   For each pilot locus load `extract/{L}/{L}_eur_R.npz` from the pilot and from `~/work/panukb/aou_build`, check the
   snps tables are identical, and report: max |ΔR|, median |ΔR| over off-diagonal pairs, the fraction of pairs with
   |ΔR| > 0.01, and min eigenvalue of the adjusted R. Expect small changes (PCs mostly remove weak long-range
   correlation). Stop and report if any |ΔR| > 0.2 or the adjusted R has a min eigenvalue below -1e-4.
4. Full build into its own tree (alignment runs at the end, as in the `bed` stage):
   ```
   PYTHONNOUSERSITE=1 setsid nohup $FINEMAP_ENV/bin/python pipeline/corr_bed_aou.py --bed-dir $BUCKET/panukb/eur_bed \
     --out ~/work/panukb/aou_build_pc --ancestry-code eur --expected-n 267101 \
     --targets-dir ~/work/panukb/inputs/hg38_targets --master ~/work/panukb/inputs/master_panukb.tsv.gz \
     --pcs ~/work/panukb/pcs/eur_pc16.npy --workers 4 --threads 8 --local-dir ~/work/panukb/bed_local_pc --resume \
     &> ~/work/panukb_pc_build.log &
   ```
   Rerun the same command to resume after an interruption. Check all 843 loci end up in
   `~/work/panukb/aou_build_pc/ld_v2/eur_aou/`. Make sure the `bed_local_pc` copies are deleted at the end.
5. Fit, QC'd variants, PC-adjusted LD:
   ```
   mkdir -p ~/work/panukb/ld_pc && ln -sfn ~/work/panukb/aou_build_pc/ld_v2/eur_aou ~/work/panukb/ld_pc/ld_per_anc_eur_aou
   PYTHONNOUSERSITE=1 AOU_STUDY=panukb LD_ROOT=$HOME/work/panukb/ld_pc BBJ_OUT=$HOME/work/panukb/fit_qc_pc \
     KEEP_FILE=$HOME/work/panukb/inputs/qc_keep_vkeys.txt MODES=manuscript \
     setsid nohup bash pipeline/run_bbj_aou.sh fit &> ~/work/panukb_qc_pc_fit.log &
   ```
   The log should show `KEEP_FILE keeps 2135681 rows`. Confirm from the log or a quick check that the fit read
   `ld_pc` (not `ld`).
6. Export: `PYTHONNOUSERSITE=1 AOU_STUDY=panukb LD_ROOT=$HOME/work/panukb/ld_pc BBJ_OUT=$HOME/work/panukb/fit_qc_pc MODES=manuscript bash pipeline/run_bbj_aou.sh export`
7. New branch `aou-eur-panukb-qc-pc-results` from `panukb-gnomad-eas-ld`, holding only:
   `results/aou_qc_pc/fit/eur_aou/manuscript/` (843 `.tsv.gz` + 843 `.fit.txt`), `results/aou_qc_pc/s_eur_aou.tsv`
   (merged, header once), `results/aou_qc_pc/ld_change_per_locus.csv` (below) and `results/aou_qc_pc/REPORT.md`.
   **Commit the fit tables, not just the report** (last time they were left out). Before committing, `git status` and
   check there is no `R.npz`, `snps.tsv.gz`, `.npy`, `*_ids*`, `.fam`. Push.

## ld_change_per_locus.csv (summary numbers only, no LD values)
Per locus, comparing `aou_build_pc/ld_v2/eur_aou/{L}/R.npz` with `aou_build/ld_v2/eur_aou/{L}/R.npz` (same snps, check):
`locus, p, max_abs_dR, median_abs_dR, frac_pairs_dR_gt_0.01, min_eig_pc` (min eigenvalue only if p <= 5000, else blank).

## REPORT.md should give
- Commit used; wall times for the basis, the build and the fit; loci built / failed; fitted / failed / skipped.
- `eur_pc16.summary.txt`; the pilot table from step 3.
- Distribution of the per-locus LD changes (median and max of `max_abs_dR` over loci, and the 5 loci that changed most).
- Converged vs not converged with PC-adjusted LD, next to the QC refit with unadjusted LD (15 of 843), and how many of
  those 15 converge now.
- Median s, after PC adjustment vs the QC refit (0.0128).
- Anything unexpected.
