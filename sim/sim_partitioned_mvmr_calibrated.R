# Calibrated version: data-generating defaults set to the real data
# (J = 605, prop_eqtl = 0.34, p_present = 0.4, se_g = 0.0033, se_y = 0.017, z0 = 4.42, z_exp = 0.85)
# Usage:   Rscript sim/sim_partitioned_mvmr_calibrated.R <scenario 1-3> <n_replicates> <output_dir>
#          defaults: scenario 2, 50 replicates, output_dir 'results'
#          (the paper used 1000 replicates for each of scenarios 1 to 3)
# Outputs: sim_region_s<k>.csv and sim_diag_s<k>.csv in output_dir
# Then summarise with:  Rscript sim/summarise_sim.R <output_dir>
# =============================================================================
# sim_partitioned_mvmr.R
#
# PROTOTYPE simulation study for extending tissue-partitioned MVMR from two
# tissues (brain, blood) to the 13 GTEx v8 brain regions (proposal Aims 1-2).
#
# Dependencies: base R + glmnet (both available on most clusters).
#
# Usage (one scenario per call, so it maps onto an LSF job array):
#   Rscript sim_partitioned_mvmr.R <scenario_index 1-3> <n_reps> <out_dir>
# =============================================================================

suppressPackageStartupMessages(library(glmnet))

# -----------------------------------------------------------------------------
# 1. Brain regions: GTEx v8 eQTL sample sizes and an ILLUSTRATIVE anatomical
#    grouping (used only to build the eQTL-sharing correlation and the
#    group-level estimator; replace with empirical sharing estimates later).
# -----------------------------------------------------------------------------
regions <- data.frame(
  name  = c("Amygdala", "ACC_BA24", "Caudate", "Cerebellar_Hemisphere",
            "Cerebellum", "Cortex", "Frontal_Cortex_BA9", "Hippocampus",
            "Hypothalamus", "Nucleus_accumbens", "Putamen", "Spinal_cord_C1",
            "Substantia_nigra"),
  n     = c(129, 147, 194, 175, 209, 205, 175, 165, 170, 202, 170, 126, 114),
  group = c("Limbic", "Cortical", "BasalGanglia", "Cerebellar", "Cerebellar",
            "Cortical", "Cortical", "Limbic", "Limbic", "BasalGanglia",
            "BasalGanglia", "Brainstem_Spinal", "Brainstem_Spinal"),
  stringsAsFactors = FALSE
)
K <- nrow(regions)
group_levels <- unique(regions$group)
G <- sapply(group_levels, function(g) as.numeric(regions$group == g))  # K x n_groups
rownames(G) <- regions$name

# True region-level effects (log OR of AD per SD of intelligence acting through
# that region). Hypothesis-shaped truth: hippocampus and prefrontal cortex.
theta_true <- setNames(rep(0, K), regions$name)
theta_true[c("Hippocampus", "Frontal_Cortex_BA9")] <- -0.5
theta0_true <- -0.2   # effect through pathways not captured by brain eQTLs

scenarios <- list(
  list(label = "Low eQTL sharing",      rho_within = 0.3, rho_between = 0.1),
  list(label = "Moderate eQTL sharing", rho_within = 0.6, rho_between = 0.3),
  list(label = "High eQTL sharing",     rho_within = 0.9, rho_between = 0.6)
)

make_R <- function(groups, rho_within, rho_between) {
  R <- outer(groups, groups, function(a, b) ifelse(a == b, rho_within, rho_between))
  diag(R) <- 1
  R
}

rmvn <- function(n, R) matrix(rnorm(n * ncol(R)), n) %*% chol(R)

# -----------------------------------------------------------------------------
# 2. Data-generating model
#
# For instrument j and region k, gamma_jk is the part of SNP j's intelligence
# effect that acts through expression in region k, so gamma_j = sum_k gamma_jk
# and beta_Yj = sum_k theta_k * gamma_jk. With an equal split over the regions
# where SNP j has an eQTL, gamma_jk = gamma_j * w_jk with w_jk = e_jk / sum_k e_jk.
# Colocalization does not reveal w directly: we observe a noisy PP.H4 per
# region, generated from eQTL presence, region sample size, and noise that is
# correlated across regions (GTEx regions come from the same donors).
# -----------------------------------------------------------------------------
simulate_data <- function(J = 605, prop_eqtl = 0.34, p_present = 0.4,
                          rho_within = 0.6, rho_between = 0.3,
                          noise_rho = 0.3, pp_sd = 1.5,
                          a0 = 1.0, a1 = 0.5, b0 = -4.5,
                          se_g = 0.0033, se_y = 0.017, z0 = 4.42, z_exp = 0.85) {
  R_share <- make_R(regions$group, rho_within, rho_between)
  linked  <- runif(J) < prop_eqtl

  # eQTL presence pattern (shared across correlated regions)
  Z <- rmvn(J, R_share)
  present <- (Z > qnorm(1 - p_present)) * 1
  none <- linked & rowSums(present) == 0
  present[cbind(which(none), apply(Z[none, , drop = FALSE], 1, which.max))] <- 1
  present[!linked, ] <- 0
  w_true <- present / pmax(rowSums(present), 1)

  # SNP-intelligence effects: genome-wide significant instruments
  gamma <- sample(c(-1, 1), J, TRUE) * (z0 + rexp(J, 1 / z_exp)) * se_g
  gamma_hat <- gamma + rnorm(J, 0, se_g)

  # SNP-AD effects (no horizontal pleiotropy in this prototype)
  path_effect <- ifelse(linked, as.numeric(w_true %*% theta_true), theta0_true)
  beta_y <- gamma * path_effect
  beta_y_hat <- beta_y + rnorm(J, 0, se_y)

  # Colocalization posterior probabilities (PP.H4) per SNP x region
  a_k <- a0 + a1 * (regions$n - 165) / 50          # power rises with eQTL n
  mean_logit <- sweep(present, 2, a_k, `*`) + (1 - present) * b0
  eps <- rmvn(J, make_R(rep(1, K), noise_rho, noise_rho)) * pp_sd
  PP <- plogis(mean_logit + eps)
  colnames(PP) <- colnames(w_true) <- regions$name

  list(gamma = gamma, gamma_hat = gamma_hat, se_g = rep(se_g, J),
       beta_y = beta_y, beta_y_hat = beta_y_hat, se_y = rep(se_y, J),
       PP = PP, w_true = w_true, linked = linked)
}

# -----------------------------------------------------------------------------
# 3. Estimators
# -----------------------------------------------------------------------------

# Multivariable IVW (no intercept), multiplicative random effects (phi >= 1).
# Columns with no information are dropped and returned as NA.
ivw_mvmr <- function(X, by, sey) {
  p_all <- ncol(X)
  out <- data.frame(est = rep(NA_real_, p_all), se = NA_real_)
  keep <- colSums(X != 0) >= 2
  if (sum(keep) == 0) return(out)
  Xk <- X[, keep, drop = FALSE]
  w <- 1 / sey^2
  XtWX <- crossprod(Xk * sqrt(w))
  if (rcond(XtWX) < 1e-10 || nrow(Xk) <= ncol(Xk)) return(out)
  b <- solve(XtWX, crossprod(Xk, w * by))
  res <- by - Xk %*% b
  phi <- max(1, sum(w * res^2) / (nrow(Xk) - ncol(Xk)))
  out$est[keep] <- b
  out$se[keep] <- sqrt(diag(solve(XtWX)) * phi)
  out
}

# Desparsified (debiased) LASSO in the low-dimensional-projection form of
# Zhang & Zhang (2014), closely related to van de Geer et al. (2014).
# Rows are scaled by 1/se_y so residual variance is ~1 under the model.
desparsified_lasso <- function(X, by, sey, nfolds = 5) {
  p_all <- ncol(X)
  out <- data.frame(est = rep(NA_real_, p_all), se = NA_real_, selected = NA)
  keep <- colSums(X != 0) >= 2
  Xs <- (X / sey)[, keep, drop = FALSE]
  ys <- by / sey
  n <- nrow(Xs); p <- ncol(Xs)
  if (p < 2 || n <= p + 2) return(out)
  cv <- cv.glmnet(Xs, ys, intercept = FALSE, standardize = TRUE, nfolds = nfolds)
  b_l <- as.numeric(coef(cv, s = "lambda.min"))[-1]
  resid <- ys - Xs %*% b_l
  sigma2 <- max(1, sum(resid^2) / max(n - sum(b_l != 0), 1))
  est <- se <- numeric(p)
  for (k in seq_len(p)) {
    cvk <- cv.glmnet(Xs[, -k, drop = FALSE], Xs[, k], intercept = FALSE,
                     standardize = TRUE, nfolds = nfolds)
    gk <- as.numeric(coef(cvk, s = "lambda.min"))[-1]
    zk <- Xs[, k] - Xs[, -k, drop = FALSE] %*% gk
    denom <- sum(zk * Xs[, k])
    est[k] <- b_l[k] + sum(zk * resid) / denom
    se[k] <- sqrt(sigma2) * sqrt(sum(zk^2)) / abs(denom)
  }
  out$est[keep] <- est
  out$se[keep] <- se
  out$selected[keep] <- b_l != 0
  out
}

# Build the region-partitioned exposure matrix from PP.H4.
partition_exposures <- function(d, rule = c("hard_raw", "hard_norm", "soft")) {
  rule <- match.arg(rule)
  PP <- d$PP
  if (rule %in% c("hard_raw", "hard_norm")) {
    A <- (PP > 0.8) * 1
    rows <- rowSums(A) > 0
    W <- if (rule == "hard_raw") A else A / pmax(rowSums(A), 1)
  } else {
    rows <- apply(PP, 1, max) > 0.5
    W <- PP / rowSums(PP)
  }
  list(X = d$gamma_hat[rows] * W[rows, , drop = FALSE],
       W = W[rows, , drop = FALSE],
       by = d$beta_y_hat[rows], sey = d$se_y[rows], rows = rows)
}

# Diagnostics on the partitioned design: column correlation and variance
# inflation (how much collinearity inflates each region's SE).
design_diagnostics <- function(X, sey) {
  keep <- colSums(X != 0) >= 2
  Xw <- (X / sey)[, keep, drop = FALSE]
  if (ncol(Xw) < 2) return(c(mean_abs_cor = NA, max_vif = NA, median_vif = NA))
  C <- suppressWarnings(cor(Xw))
  vif <- tryCatch(diag(solve(C)), error = function(e) rep(Inf, ncol(Xw)))
  c(mean_abs_cor = mean(abs(C[upper.tri(C)]), na.rm = TRUE),
    max_vif = max(vif), median_vif = median(vif))
}

# -----------------------------------------------------------------------------
# 4. One replicate: all estimators + metrics
# -----------------------------------------------------------------------------
summarise_region <- function(fit, method, truth = theta_true) {
  z <- fit$est / fit$se
  p <- 2 * pnorm(-abs(z))
  lo <- fit$est - 1.96 * fit$se; hi <- fit$est + 1.96 * fit$se
  top <- if (all(is.na(p))) NA else which.min(p)
  data.frame(method = method, region = names(truth), truth = truth,
             est = fit$est, se = fit$se,
             cover = (lo <= truth & truth <= hi),
             reject = p < 0.05,
             reject_bonf = p < 0.05 / length(truth),
             top_is_causal = if (is.na(top)) NA else truth[top] != 0,
             stringsAsFactors = FALSE)
}

run_replicate <- function(sc) {
  d <- simulate_data(rho_within = sc$rho_within, rho_between = sc$rho_between)
  res <- list(); diag_out <- list()
  for (rule in c("hard_raw", "hard_norm", "soft")) {
    pe <- partition_exposures(d, rule)
    res[[rule]] <- summarise_region(ivw_mvmr(pe$X, pe$by, pe$sey),
                                    paste0("IVW_", rule))
    diag_out[[rule]] <- c(rule = rule, n_snps = sum(pe$rows),
                          design_diagnostics(pe$X, pe$sey))
  }
  pe <- partition_exposures(d, "soft")
  res[["dlasso"]] <- summarise_region(desparsified_lasso(pe$X, pe$by, pe$sey),
                                      "DesparsifiedLASSO_soft")

  # Group-level working model: collapse soft weights within anatomical groups.
  Xg <- pe$X %*% G
  fit_g <- ivw_mvmr(Xg, pe$by, pe$sey)
  # Oracle group estimand: same working model on noiseless data and true weights
  Xg0 <- (d$gamma[pe$rows] * pe$W) %*% G
  truth_g <- as.numeric(solve(crossprod(Xg0 / pe$sey), crossprod(Xg0 / pe$sey, d$beta_y[pe$rows] / pe$sey)))
  names(truth_g) <- group_levels
  res[["group"]] <- summarise_region(fit_g, "IVW_soft_grouped", truth = truth_g)
  res[["group"]]$top_is_causal <- NA
  list(region = do.call(rbind, res), diag = do.call(rbind, diag_out))
}

# -----------------------------------------------------------------------------
# 5. Run a scenario
# -----------------------------------------------------------------------------
run_scenario <- function(s_idx, n_reps, seed = 20261022) {
  sc <- scenarios[[s_idx]]
  set.seed(seed + s_idx)
  reps <- lapply(seq_len(n_reps), function(r) {
    out <- run_replicate(sc)
    out$region$rep <- r; out$diag <- cbind(as.data.frame(out$diag), rep = r)
    out
  })
  region <- do.call(rbind, lapply(reps, `[[`, "region"))
  diag_df <- do.call(rbind, lapply(reps, `[[`, "diag"))
  region$scenario <- sc$label; diag_df$scenario <- sc$label
  list(region = region, diag = diag_df)
}

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  s_idx  <- if (length(args) >= 1) as.integer(args[1]) else 2L
  n_reps <- if (length(args) >= 2) as.integer(args[2]) else 50L
  outdir <- if (length(args) >= 3) args[3] else "results"
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  t0 <- Sys.time()
  out <- run_scenario(s_idx, n_reps)
  write.csv(out$region, file.path(outdir, sprintf("sim_region_s%d.csv", s_idx)), row.names = FALSE)
  write.csv(out$diag, file.path(outdir, sprintf("sim_diag_s%d.csv", s_idx)), row.names = FALSE)
  cat(sprintf("Scenario %d (%s): %d reps in %.1f min\n", s_idx,
              scenarios[[s_idx]]$label, n_reps,
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
