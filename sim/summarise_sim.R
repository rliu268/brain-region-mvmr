# Usage:   Rscript sim/summarise_sim.R <dir with sim_region_s*.csv and sim_diag_s*.csv>   (default 'results')
# Outputs: sim_summary.csv, sim_design_diagnostics.csv and sim_summary.png, written into that same directory
# =============================================================================
# summarise_sim.R -- summary tables + figure for sim_partitioned_mvmr.R output.
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
indir <- if (length(args) >= 1) args[1] else "results"

region <- do.call(rbind, lapply(list.files(indir, "^sim_region_s[0-9]+\\.csv$", full.names = TRUE),
                                read.csv, stringsAsFactors = FALSE))
diagn  <- do.call(rbind, lapply(list.files(indir, "^sim_diag_s[0-9]+\\.csv$", full.names = TRUE),
                                read.csv, stringsAsFactors = FALSE))
scen_order <- c("Low eQTL sharing", "Moderate eQTL sharing", "High eQTL sharing")
meth_order <- c("IVW_hard_raw", "IVW_hard_norm", "IVW_soft", "DesparsifiedLASSO_soft", "IVW_soft_grouped")
region$scenario <- factor(region$scenario, scen_order)
region$method <- factor(region$method, meth_order)

causal_regions <- c("Hippocampus", "Frontal_Cortex_BA9")
causal_groups  <- c("Limbic", "Cortical")
region$is_causal <- ifelse(region$method == "IVW_soft_grouped",
                           region$region %in% causal_groups,
                           region$region %in% causal_regions)

agg <- function(d) {
  c(n_estimable = mean(!is.na(d$est)),
    mean_est_causal  = mean(d$est[d$is_causal], na.rm = TRUE),
    mean_truth_causal = mean(d$truth[d$is_causal], na.rm = TRUE),
    coverage_causal = mean(d$cover[d$is_causal], na.rm = TRUE),
    coverage_null   = mean(d$cover[!d$is_causal], na.rm = TRUE),
    power_causal    = mean(d$reject[d$is_causal], na.rm = TRUE),
    typeI_null      = mean(d$reject[!d$is_causal], na.rm = TRUE),
    power_causal_bonf = mean(d$reject_bonf[d$is_causal], na.rm = TRUE),
    typeI_null_bonf   = mean(d$reject_bonf[!d$is_causal], na.rm = TRUE),
    top_region_correct = mean(tapply(d$top_is_causal, d$rep, function(x) x[1]), na.rm = TRUE))
}
keys <- split(region, list(region$scenario, region$method), drop = TRUE)
tab <- do.call(rbind, lapply(names(keys), function(k) {
  d <- keys[[k]]
  data.frame(scenario = d$scenario[1], method = d$method[1], t(round(agg(d), 3)))
}))
tab <- tab[order(tab$scenario, tab$method), ]
write.csv(tab, file.path(indir, "sim_summary.csv"), row.names = FALSE)

num <- c("n_snps", "mean_abs_cor", "max_vif", "median_vif")
diagn[num] <- lapply(diagn[num], as.numeric)
diagn$scenario <- factor(diagn$scenario, scen_order)
dtab <- aggregate(diagn[num], by = list(scenario = diagn$scenario, rule = diagn$rule),
                  FUN = function(x) round(median(x[is.finite(x)]), 2))
dtab <- dtab[order(dtab$scenario, dtab$rule), ]
write.csv(dtab, file.path(indir, "sim_design_diagnostics.csv"), row.names = FALSE)

print(tab, row.names = FALSE)
cat("\nDesign diagnostics (medians across replicates):\n")
print(dtab, row.names = FALSE)

# ---- Figure: coverage, power vs type I error, top-region accuracy ----------
png(file.path(indir, "sim_summary.png"), width = 1500, height = 520, res = 120)
par(mfrow = c(1, 3), mar = c(7, 4.2, 3, 1))
cols <- c("#B0B0B0", "#7F7F7F", "#2C7FB8", "#41AB5D", "#D95F0E")
labs <- c("Hard PP>0.8\n(original rule)", "Hard PP>0.8\nnormalized", "Soft PP\nweights",
          "Soft + desparsified\nLASSO", "Soft, grouped\nby anatomy")
mat <- function(col) {
  m <- sapply(scen_order, function(s) sapply(meth_order, function(mm)
    tab[tab$scenario == s & tab$method == mm, col]))
  matrix(as.numeric(m), nrow = length(meth_order), dimnames = list(meth_order, scen_order))
}
barplot(mat("coverage_causal"), beside = TRUE, col = cols, ylim = c(0, 1),
        names.arg = c("Low", "Moderate", "High"), xlab = "eQTL sharing across regions",
        ylab = "95% CI coverage", main = "Coverage for causal regions/groups")
abline(h = 0.95, lty = 2)
barplot(mat("power_causal"), beside = TRUE, col = cols, ylim = c(0, 1),
        names.arg = c("Low", "Moderate", "High"), xlab = "eQTL sharing across regions",
        ylab = "Proportion p < 0.05", main = "Power (bars) vs type I error (points)")
bp <- barplot(mat("typeI_null"), beside = TRUE, plot = FALSE)
points(bp, mat("typeI_null"), pch = 4, lwd = 2)
abline(h = 0.05, lty = 2)
tr <- mat("top_region_correct")[1:4, ]
barplot(tr, beside = TRUE, col = cols[1:4], ylim = c(0, 1),
        names.arg = c("Low", "Moderate", "High"), xlab = "eQTL sharing across regions",
        ylab = "Proportion of replicates", main = "Most significant region is a causal one")
abline(h = 2 / 13, lty = 3)
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")
legend("bottom", legend = gsub("\n", " ", labs), fill = cols, horiz = TRUE, bty = "n", cex = 0.8)
dev.off()
cat("\nWrote", file.path(indir, "sim_summary.png"), "\n")
