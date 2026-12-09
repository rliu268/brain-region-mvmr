# real_vs_sim_check.R: compares real-data standard errors and design with the simulation settings
# Run from the repository root:  Rscript real/real_vs_sim_check.R
# Sources real/real_mvmr.R, which rewrites data/real_pp_matrix.csv and results/real_mvmr_results.csv. Prints to the console.
suppressMessages(invisible(capture.output(source("real/real_mvmr.R"))))
pe <- partition_exposures(d, "soft")
cat("Soft-design instruments:", sum(pe$rows), "\n")
cat("Outcome SE among kept instruments: median", round(median(pe$sey), 4),
    " IQR", round(quantile(pe$sey, c(.25, .75)), 4), "\n")
gz <- abs(h$beta.exposure / h$se.exposure)
cat("Exposure |z| (harmonised): median", round(median(gz), 2), " min", round(min(gz), 2), "\n")
cat("Median |gamma_hat|:", round(median(abs(d$gamma_hat)), 4), "\n")
cat("Simulation assumed: outcome SE 0.010, exposure |z| >= 5.45, SE_gamma 0.0035\n")
cat("Regions with PP > 0.5, per soft-design instrument:\n")
print(table(rowSums(d$PP[pe$rows, ] > 0.5)))
cm <- cor(d$PP[pe$rows, ])
cat("Median pairwise PP correlation across regions:", round(median(cm[upper.tri(cm)]), 2), "\n")
