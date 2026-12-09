#!/usr/bin/env Rscript
# BBJ second example: SuSiE with Kanai et al. 2021's settings (mkanai/finemapping-pipeline R/run_susieR.R),
# on reference LD. Kanai called susie_suff_stat(bhat, shat, R, n, var_y, ...) under susieR 0.9.1; in susieR
# 0.14.2 those inputs moved to susie_rss, which makes the same conversion to sufficient statistics.
#
# Usage: Rscript run_susie_bbj.R IN_DIR N MODE OUT_TSV
#   IN_DIR/ss.tsv  columns beta, se (rows in R's order)
#   IN_DIR/R.bin   float32, p x p, row-major (symmetric, so the order does not matter)
#   MODE  kanai      estimate_residual_variance = TRUE  (Kanai's setting, meant for in-sample LD)
#         erv_false  estimate_residual_variance = FALSE (the usual choice with reference LD)
# Output: one row per variant: pip, cs (index of a 95% CS with min |r| >= 0.5, else -1), cs_min_abs_corr,
# plus header comments with converged, niter and sigma2.
suppressPackageStartupMessages(library(susieR))
a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 4) stop("usage: run_susie_bbj.R IN_DIR N MODE OUT_TSV")
in_dir <- a[1]; n <- as.numeric(a[2]); mode <- a[3]; out <- a[4]
if (!mode %in% c("kanai", "erv_false")) stop("MODE must be kanai or erv_false")

ss <- read.table(file.path(in_dir, "ss.tsv"), header = TRUE, sep = "\t")
p <- nrow(ss)
con <- file(file.path(in_dir, "R.bin"), "rb")
R <- matrix(readBin(con, "numeric", n = p * p, size = 4), p, p)
close(con)
R <- (R + t(R)) / 2

f <- susie_rss(bhat = ss$beta, shat = ss$se, R = R, n = n, var_y = 1.0, L = 10,
               scaled_prior_variance = 0.1,
               estimate_residual_variance = (mode == "kanai"),
               estimate_prior_variance = TRUE, standardize = TRUE, check_input = FALSE,
               coverage = 0.95, min_abs_corr = 0.5)

cs <- rep(-1L, p); pur <- rep(NA_real_, p)
if (!is.null(f$sets$cs)) {
  for (i in seq_along(f$sets$cs)) {
    v <- f$sets$cs[[i]]
    v <- v[cs[v] == -1L]                      # a variant already in an earlier CS keeps that one
    cs[v] <- f$sets$cs_index[i]
    pur[v] <- f$sets$purity$min.abs.corr[i]
  }
}
tmp <- paste0(out, ".tmp")
con <- file(tmp, "w")
writeLines(sprintf("# converged=%s niter=%d sigma2=%.6g", f$converged, f$niter, f$sigma2), con)
close(con)
write.table(data.frame(pip = signif(f$pip, 6), cs = cs, cs_min_abs_corr = signif(pur, 4)),
            tmp, sep = "\t", quote = FALSE, row.names = FALSE, append = TRUE)
file.rename(tmp, out)
