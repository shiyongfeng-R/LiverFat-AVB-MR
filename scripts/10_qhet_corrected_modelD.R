#!/usr/bin/env Rscript
# Script 10 (v1.0.3): corrected Q-minimisation for the core multivariable MR (Model D), three settings x two cohorts x 1,000 SNP bootstrap resamples.
# Supersedes scripts 05, 08 and 09 (results/v4/V1 and results/v5/V2-V3), which used the earlier MVMR 0.4 algorithm.
# Correction (following the MVMR 0.4.9 release notes): non-negative tau^2, heterogeneity target L-K (instead of L-2), and the IVW estimate as the start value;
# the earlier implementation passed the optimised objective VALUE (not the parameter optimum) into the weights. Implemented independently here (no package installed or upgraded).
# Inputs are the shipped harmonised public summary statistics. Single-cohort CIs: bootstrap percentile; pooled: DerSimonian-Laird Wald using the cohort bootstrap SEs.
# Run from anywhere: Rscript scripts/10_qhet_corrected_modelD.R   (about 2 min on 2 cores; writes results/v6_qhet_corrected/)
args_full <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_full, value = TRUE))))
setwd(file.path(here, ".."))
od <- "results/v6_qhet_corrected"; dir.create(od, showWarnings = FALSE, recursive = TRUE)
d <- read.csv("data/MVMR_harmonised_D_PDFF_BMI_SBP_ApoB.csv")
du <- read.csv("data/unadj_pdff/MVMR_harmonised_Dunadj_PDFFunadj_BMI_SBP_ApoB.csv")
ex <- c("PDFF", "BMI", "SBP", "ApoB")
S <- as.matrix(read.csv("results/v3/S7_assumed_sensitivity_correlation_matrix.csv", row.names = 1))[ex, ex]
outcomes <- c("FinnGenR12_I9_AVBLOCK", "MVP_AVB_GCST90475953")
qfit <- function(dat, R) {
 X <- as.matrix(dat[, paste0("b_", ex)]); s <- as.matrix(dat[, paste0("se_", ex)])
 y <- dat$by; v <- dat$sy^2
 b0 <- lm.wfit(X, y, 1/v)$coefficients
 if (anyNA(b0)) stop("rank deficient")
 target <- nrow(X) - ncol(X)
 Q <- function(b, tau) {
   H <- sweep(s, 2, b, "*")
   sum((y - drop(X %*% b))^2 / (v + tau + rowSums((H %*% R) * H)))
 }
 opt <- function(tau) optim(b0, Q, tau = tau, method = "BFGS", control = list(reltol = 1e-12))
 a <- opt(0)
 if (a$value <= target) { f <- a; tau <- 0 } else {
   hi <- median(v)
   while (opt(hi)$value > target) hi <- hi * 10
   tau <- uniroot(function(t) opt(t)$value - target, c(0, hi), tol = hi * 1e-8)$root
   f <- opt(tau)
 }
 c(setNames(f$par, ex), tau2 = tau, Q = f$value, target = target, conv = f$convergence)
}
run <- function(dataset, label, R, reps) {
 rows <- list()
 for (o in outcomes) {
  x <- subset(dataset, outcome == o)
  point <- qfit(x, R); stopifnot(point["conv"] == 0)
  set.seed(20261212)
  ids <- replicate(reps, sample.int(nrow(x), replace = TRUE), simplify = FALSE)
  draws <- do.call(rbind, parallel::mclapply(ids, function(j) tryCatch(qfit(x[j, ], R), error = function(e) rep(NA_real_, 8L)), mc.cores = 2L))
  stopifnot(sum(is.finite(draws[, 1]) & draws[, "conv"] == 0) >= .95 * reps)
  ok <- is.finite(draws[, 1]) & draws[, "conv"] == 0
  write.csv(draws, file.path(od, paste0("draws_corrected_", label, "_", o, ".csv")), row.names = FALSE)
  for (e in ex) {
   v <- draws[ok, e]; ci <- quantile(v, c(.025, .975), names = FALSE)
   rows[[length(rows) + 1]] <- data.frame(analysis = label, outcome = o, exposure = e, OR = exp(point[e]), L = exp(ci[1]), U = exp(ci[2]), b = point[e], bootSE = sd(v), tau2 = point["tau2"], Q = point["Q"], target = point["target"], n_ok = sum(ok), n_draws = reps)
  }
 }
 a <- do.call(rbind, rows)
 for (e in ex) {
  s <- subset(a, exposure == e & outcome %in% outcomes)
  m <- meta::metagen(TE = s$b, seTE = s$bootSE, method.tau = "DL")
  a <- rbind(a, data.frame(analysis = label, outcome = "META_DL_WALD", exposure = e, OR = exp(m$TE.random), L = exp(m$lower.random), U = exp(m$upper.random), b = m$TE.random, bootSE = m$seTE.random, tau2 = m$tau2, Q = m$Q, target = NA, n_ok = NA, n_draws = reps))
 }
 a
}
ans <- rbind(run(d, "PDFF_adj_zero", diag(4), 1000L), run(du, "PDFF_unadj_zero", diag(4), 1000L), run(d, "PDFF_adj_assumed_cov", S, 1000L))
write.csv(ans, file.path(od, "Qhet_corrected_results.csv"), row.names = FALSE)
print(subset(ans, exposure == "PDFF"))
