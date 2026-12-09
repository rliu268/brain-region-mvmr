# real_phi_check.R: residual dispersion (unfloored phi) for the real-data fits
# Run from the repository root:  Rscript real/real_phi_check.R
# Sources real/real_mvmr.R, which rewrites data/real_pp_matrix.csv and results/real_mvmr_results.csv. Prints to the console.
suppressMessages(invisible(capture.output(source("real/real_mvmr.R"))))
pe <- partition_exposures(d, "soft")
keep <- colSums(pe$X != 0) >= 2
Xk <- pe$X[, keep, drop = FALSE]; w <- 1 / pe$sey^2
b <- solve(crossprod(Xk * sqrt(w)), crossprod(Xk, w * pe$by))
res <- pe$by - Xk %*% b
phi <- sum(w * res^2) / (nrow(Xk) - ncol(Xk))
cat("Residual dispersion phi (real data, soft IVW):", round(phi, 2),
    "; SE inflation sqrt(phi):", round(sqrt(max(1, phi)), 2), "\n")
