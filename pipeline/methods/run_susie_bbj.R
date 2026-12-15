#!/usr/bin/env Rscript
# Pan-UKB platelet example: SuSiE on reference LD with the manuscript's settings (bbj_fit.py).
#
# Usage: Rscript run_susie_bbj.R IN_DIR N MODE OUT_TSV
#   IN_DIR/ss.tsv  columns beta, se (rows in R's order)
#   IN_DIR/R.bin   float32, p x p, row-major (symmetric, so the order does not matter)
#   MODE  manuscript: the manuscript's single-ancestry SuSiE-RSS arm (run_susie_rss.R): susie_rss(z, R, n, L = 10,
#         coverage = 0.95, min_abs_corr = 0.1), susieR defaults otherwise, retried with check_prior = FALSE if the
#         prior variance is "unreasonably large"
# Output: one row per variant: pip, cs (index of a 95% CS, else -1), cs_min_abs_corr,
# plus a header comment with converged, niter, sigma2, check_prior_retry and the susieR version.
suppressPackageStartupMessages(library(susieR))
a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 4) stop("usage: run_susie_bbj.R IN_DIR N MODE OUT_TSV")
in_dir <- a[1]; n <- as.numeric(a[2]); mode <- a[3]; out <- a[4]
if (mode != "manuscript") stop("MODE must be manuscript")
# SUSIE_MAX_ITER: iteration cap (susieR default 100); only for the non-convergence follow-up, never the main fits
mi <- if (nzchar(Sys.getenv("SUSIE_MAX_ITER"))) as.integer(Sys.getenv("SUSIE_MAX_ITER")) else 100L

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

retried <- FALSE
z <- ss$beta / ss$se
f <- tryCatch(susie_rss(z = z, R = R, n = n, L = 10, coverage = 0.95, min_abs_corr = 0.1, max_iter = mi),
              error = function(e) {
                if (!grepl("prior variance is unreasonably large", conditionMessage(e))) stop(e)
                retried <<- TRUE
                susie_rss(z = z, R = R, n = n, L = 10, coverage = 0.95, min_abs_corr = 0.1, check_prior = FALSE,
                          max_iter = mi)
              })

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
