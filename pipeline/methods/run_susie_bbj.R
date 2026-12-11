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
#         manuscript the manuscript's single-ancestry SuSiE-RSS arm (run_susie_rss.R): susie_rss(z, R, n, L = 10,
#                    coverage = 0.95, min_abs_corr = 0.1), susieR defaults otherwise, retried with check_prior = FALSE
#                    if the prior variance is "unreasonably large"
# Output: one row per variant: pip, cs (index of a 95% CS with min |r| >= 0.5, else -1), cs_min_abs_corr,
# plus header comments with converged, niter and sigma2.
# SUSIE_LIB: an R library holding another susieR (e.g. 0.9.1.0 at Kanai's pinned commit 894ba2f), put first on the path
if (nzchar(Sys.getenv("SUSIE_LIB"))) .libPaths(c(Sys.getenv("SUSIE_LIB"), .libPaths()))
suppressPackageStartupMessages(library(susieR))
a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 4) stop("usage: run_susie_bbj.R IN_DIR N MODE OUT_TSV")
in_dir <- a[1]; n <- as.numeric(a[2]); mode <- a[3]; out <- a[4]
if (!mode %in% c("kanai", "erv_false", "manuscript")) stop("MODE must be kanai, erv_false or manuscript")

ss <- read.table(file.path(in_dir, "ss.tsv"), header = TRUE, sep = "\t")
p <- nrow(ss)
con <- file(file.path(in_dir, "R.bin"), "rb")
# readBin takes at most 2^31 - 1 values per call: read the (symmetric) matrix in column blocks
R <- matrix(0, p, p)
b <- max(1, floor(2e9 / p))
for (j in seq(1, p, by = b)) {
  k <- min(b, p - j + 1)
  R[, j:(j + k - 1)] <- readBin(con, "numeric", n = p * k, size = 4)
}
close(con)
R <- (R + t(R)) / 2

# susieR < 0.9 (e.g. 0.8.1.0521, the UKBB release's version; put first on R_LIBS) has susie_bhat, which makes the
# same conversion to sufficient statistics and passes the other arguments to susie_ss
retried <- FALSE
if (mode == "manuscript") {
  z <- ss$beta / ss$se
  f <- tryCatch(susie_rss(z = z, R = R, n = n, L = 10, coverage = 0.95, min_abs_corr = 0.1),
                error = function(e) {
                  if (!grepl("prior variance is unreasonably large", conditionMessage(e))) stop(e)
                  retried <<- TRUE
                  susie_rss(z = z, R = R, n = n, L = 10, coverage = 0.95, min_abs_corr = 0.1, check_prior = FALSE)
                })
} else {
  # bhat/shat/var_y entry point by version: susie_bhat (< 0.9), susie_suff_stat (0.9.x, Kanai's pipeline), susie_rss
  v <- packageVersion("susieR")
  fit <- if (v < "0.9") susie_bhat else if (v < "0.10") susie_suff_stat else susie_rss
  f <- fit(bhat = ss$beta, shat = ss$se, R = R, n = n, var_y = 1.0, L = 10,
           scaled_prior_variance = 0.1,
           estimate_residual_variance = (mode == "kanai"),
           estimate_prior_variance = TRUE, standardize = TRUE, check_input = FALSE,
           coverage = 0.95, min_abs_corr = 0.5)
}

if (is.null(f$pip)) f$pip <- susie_get_pip(f)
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
writeLines(sprintf("# converged=%s niter=%d sigma2=%.6g check_prior_retry=%s susieR=%s", f$converged, f$niter,
                   f$sigma2, retried, as.character(packageVersion("susieR"))), con)
close(con)
write.table(data.frame(pip = signif(f$pip, 6), cs = cs, cs_min_abs_corr = signif(pur, 4)),
            tmp, sep = "\t", quote = FALSE, row.names = FALSE, append = TRUE)
file.rename(tmp, out)
