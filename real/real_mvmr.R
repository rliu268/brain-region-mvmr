# real_mvmr.R: region-level MVMR on the real data
# Run from the repository root:  Rscript real/real_mvmr.R
# Inputs:  data/IV_dataset.csv (Savage instruments from the Long group repository, MIT licence; see data/IV_dataset_LICENSE.txt),
#          lpc/out/*.pp_region.tsv (colocalization posterior probabilities),
#          IGAP outcome from OpenGWAS (needs the OPENGWAS_JWT environment variable)
# Outputs: data/real_pp_matrix.csv, results/real_mvmr_results.csv
# Note:    the desparsified LASSO rows vary slightly between runs because the glmnet CV folds are not seeded
suppressPackageStartupMessages(library(TwoSampleMR))
source("sim/sim_partitioned_mvmr.R")  # reuses regions, K, G, group_levels and the estimators

pp_dir  <- "lpc/out"
iv_file <- "data/IV_dataset.csv"
file_key <- c(Amygdala = "amygdala", ACC_BA24 = "anterior_cingulate", Caudate = "caudate",
  Cerebellar_Hemisphere = "cerebellar_hemisphere", Cerebellum = "cerebellum", Cortex = "cortex",
  Frontal_Cortex_BA9 = "frontal_cortex_BA9", Hippocampus = "hippocampus",
  Hypothalamus = "hypothalamus", Nucleus_accumbens = "nucleus_accumbens",
  Putamen = "putamen", Spinal_cord_C1 = "spinal_cord", Substantia_nigra = "substantia_nigra")
stopifnot(all(regions$name %in% names(file_key)))

iv <- read.csv(iv_file, stringsAsFactors = FALSE)
PP <- matrix(0, nrow(iv), K, dimnames = list(iv$SNP, regions$name))
for (nm in regions$name) {
  f <- file.path(pp_dir, paste0(file_key[[nm]], ".pp_region.tsv"))
  if (!file.exists(f)) stop("missing PP file: ", f)
  d0 <- read.delim(f, stringsAsFactors = FALSE)
  ok <- d0$inst %in% rownames(PP)
  PP[d0$inst[ok], nm] <- d0$PP4[ok]
}
cat("\n== Colocalization summary (", nrow(iv), "Savage instruments ) ==\n")
print(data.frame(region = regions$name, n_PP_gt_0.5 = colSums(PP > 0.5),
                 n_PP_gt_0.8 = colSums(PP > 0.8)), row.names = FALSE)
cat("Instruments with max PP > 0.5 in some region:", sum(apply(PP, 1, max) > 0.5), "\n")
cat("Instruments with max PP > 0.8 in some region:", sum(apply(PP, 1, max) > 0.8), "\n")
write.csv(cbind(SNP = rownames(PP), PP), "data/real_pp_matrix.csv", row.names = FALSE)

out <- extract_outcome_data(snps = iv$SNP, outcomes = "ebi-a-GCST002245")
h <- harmonise_data(iv, out, action = 2)
h <- h[h$mr_keep & !duplicated(h$SNP), ]
cat("Instruments after harmonisation:", nrow(h), "of", nrow(iv), "\n")
d <- list(PP = PP[h$SNP, , drop = FALSE], gamma_hat = h$beta.exposure,
          beta_y_hat = h$beta.outcome, se_y = h$se.outcome)

tidy <- function(fit, labels, method) {
  data.frame(method = method, region = labels, est = fit$est, se = fit$se,
             p = 2 * pnorm(-abs(fit$est / fit$se)),
             lo = fit$est - 1.96 * fit$se, hi = fit$est + 1.96 * fit$se,
             stringsAsFactors = FALSE)
}
res <- list()
for (rule in c("hard_raw", "hard_norm", "soft")) {
  pe <- partition_exposures(d, rule)
  dd <- design_diagnostics(pe$X, pe$sey)
  cat(sprintf("[%s] instruments: %d | mean|cor| %.2f | max VIF %.1f | median VIF %.1f\n",
              rule, sum(pe$rows), dd["mean_abs_cor"], dd["max_vif"], dd["median_vif"]))
  res[[rule]] <- tidy(ivw_mvmr(pe$X, pe$by, pe$sey), regions$name, paste0("IVW_", rule))
}
pe <- partition_exposures(d, "soft")
cat("\nSoft-weight mass per region (effective instrument count):\n")
print(round(colSums(pe$W), 2))
res$dl  <- tidy(desparsified_lasso(pe$X, pe$by, pe$sey), regions$name, "DesparsifiedLASSO_soft")
res$grp <- tidy(ivw_mvmr(pe$X %*% G, pe$by, pe$sey), group_levels, "IVW_soft_grouped")

all_res <- do.call(rbind, res)
prim <- all_res[all_res$region %in% c("Hippocampus", "Frontal_Cortex_BA9") &
                all_res$method %in% c("IVW_soft", "DesparsifiedLASSO_soft"), ]
prim$p_bonf2 <- pmin(1, 2 * prim$p)
cat("\n== Pre-specified regions (Bonferroni over 2 tests) ==\n")
print(prim[, c("method", "region", "est", "se", "p", "p_bonf2", "lo", "hi")], row.names = FALSE, digits = 3)
cat("\n== All estimates ==\n")
print(all_res, row.names = FALSE, digits = 3)
write.csv(all_res, "results/real_mvmr_results.csv", row.names = FALSE)
