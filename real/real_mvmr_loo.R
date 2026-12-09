# real_mvmr_loo.R: leave-one-out and breakdown checks (Brainstem/Spinal group and hippocampus)
# Run from the repository root:  Rscript real/real_mvmr_loo.R
# Sources real/real_mvmr.R, which rewrites data/real_pp_matrix.csv and results/real_mvmr_results.csv
# Outputs: results/loo_brainstem_spinal.csv, results/loo_hippocampus.csv, results/breakdown_brainstem_spinal.csv
suppressMessages(invisible(capture.output(source("real/real_mvmr.R"))))  # rebuilds d quietly
pe   <- partition_exposures(d, "soft")
snps <- rownames(d$PP)[pe$rows]
if (is.null(snps)) snps <- as.character(seq_len(nrow(pe$X)))
Xg <- pe$X %*% G      # instruments x 5 anatomical groups
wg <- pe$W %*% G      # group weights (each row sums to 1)
cat("Instruments in soft design:", nrow(pe$X), "\n")
cat("Group weight mass:\n"); print(round(colSums(wg), 1))
cat("Instruments with >50% of their weight in each group:\n"); print(colSums(wg > 0.5))
pfun <- function(e, s) 2 * pnorm(-abs(e / s))

loo_target <- function(X, by, sey, target) {
  j <- which(colnames(X) == target)
  f0 <- ivw_mvmr(X, by, sey)
  r <- do.call(rbind, lapply(seq_len(nrow(X)), function(i) {
    f <- ivw_mvmr(X[-i, , drop = FALSE], by[-i], sey[-i])
    data.frame(snp = snps[i], weight = X[i, j], est = f$est[j], se = f$se[j])
  }))
  r$p <- pfun(r$est, r$se); r$shift <- r$est - f0$est[j]
  cat(sprintf("\n== Leave-one-out: %s ==\n", target))
  cat(sprintf("Full: est %.3f, SE %.3f, p %.4f\n", f0$est[j], f0$se[j], pfun(f0$est[j], f0$se[j])))
  cat(sprintf("LOO est range: %.3f to %.3f; fits with p < 0.05: %d of %d\n",
              min(r$est, na.rm = TRUE), max(r$est, na.rm = TRUE),
              sum(r$p < 0.05, na.rm = TRUE), sum(!is.na(r$p))))
  cat("Ten most influential instruments:\n")
  print(head(r[order(-abs(r$shift)), ], 10), row.names = FALSE, digits = 3)
  r
}

breakdown <- function(X, by, sey, target, max_steps = 40) {
  j <- which(colnames(X) == target); keep <- seq_len(nrow(X)); out <- list(); dropped <- NA
  for (step in 0:max_steps) {
    f <- ivw_mvmr(X[keep, , drop = FALSE], by[keep], sey[keep])
    out[[length(out) + 1]] <- data.frame(removed = step, n = length(keep), last_dropped = dropped,
                                         est = f$est[j], se = f$se[j], p = pfun(f$est[j], f$se[j]))
    if (is.na(f$est[j]) || pfun(f$est[j], f$se[j]) > 0.05 || length(keep) <= 30) break
    cand <- sapply(keep, function(i) {
      k2 <- setdiff(keep, i); ivw_mvmr(X[k2, , drop = FALSE], by[k2], sey[k2])$est[j] })
    if (all(is.na(cand))) break
    k <- if (f$est[j] < 0) keep[which.max(cand)] else keep[which.min(cand)]
    dropped <- snps[k]; keep <- setdiff(keep, k)
  }
  do.call(rbind, out)
}

r_g <- loo_target(Xg, pe$by, pe$sey, "Brainstem_Spinal")
cat("\n== Breakdown: remove the instrument that moves the estimate most toward zero ==\n")
b_g <- breakdown(Xg, pe$by, pe$sey, "Brainstem_Spinal"); print(b_g, row.names = FALSE, digits = 3)
r_h <- loo_target(pe$X, pe$by, pe$sey, "Hippocampus")
write.csv(r_g, "results/loo_brainstem_spinal.csv", row.names = FALSE)
write.csv(r_h, "results/loo_hippocampus.csv", row.names = FALSE)
write.csv(b_g, "results/breakdown_brainstem_spinal.csv", row.names = FALSE)
