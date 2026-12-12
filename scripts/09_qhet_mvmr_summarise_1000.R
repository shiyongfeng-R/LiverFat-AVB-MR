#!/usr/bin/env Rscript
# v1.0.1: summarise the 1,000-resample qhet_mvmr bootstrap (Model D): percentile 95% CI, bootstrap SE, convergence, DL meta-analysis (OR, 95% CI, I2), comparison with the 100-resample result (results/v4/V1).
options(warn = -1)
args_full <- commandArgs(trailingOnly = FALSE); f_arg <- grep("^--file=", args_full, value = TRUE)
if (length(f_arg)) setwd(file.path(dirname(normalizePath(sub("^--file=", "", f_arg))), ".."))
OD <- "results/v5"; OUTS <- c("FinnGenR12_I9_AVBLOCK", "MVP_AVB_GCST90475953"); ex <- c("PDFF", "BMI", "SBP", "ApoB")
rows <- list()
for (o in OUTS) {
  dr <- read.csv(sprintf("%s/qhet_boot_draws_D_%s_1000.csv", OD, o)); pt <- read.csv(sprintf("%s/qhet_point_D_%s.csv", OD, o)); n_ok <- sum(dr$ok); n_all <- nrow(dr)
  for (e in ex) { x <- dr[[e]][dr$ok]; q <- quantile(x, c(0.025, 0.975)); b <- pt$b_package[pt$exposure == e]
    rows[[length(rows) + 1]] <- data.frame(model = "D_PDFF_BMI_SBP_ApoB", outcome = o, exposure = e, b = b, boot_se = sd(x), lo = q[[1]], hi = q[[2]], OR = exp(b), OR_lo = exp(q[[1]]), OR_hi = exp(q[[2]]),
      resamples = n_all, converged = n_ok, convergence_rate = n_ok / n_all, I2 = NA, Q_p = NA) } }
Q <- do.call(rbind, rows)
for (e in ex) { s <- Q[Q$exposure == e, ]; m <- meta::metagen(TE = s$b, seTE = s$boot_se, common = TRUE, random = TRUE, method.tau = "DL")
  Q <- rbind(Q, data.frame(model = "D_PDFF_BMI_SBP_ApoB", outcome = "META_AVB_DL", exposure = e, b = m$TE.random, boot_se = m$seTE.random, lo = m$lower.random, hi = m$upper.random,
    OR = exp(m$TE.random), OR_lo = exp(m$lower.random), OR_hi = exp(m$upper.random), resamples = 1000, converged = NA, convergence_rate = NA, I2 = m$I2, Q_p = m$pval.Q)) }
rownames(Q) <- NULL; write.csv(Q, file.path(OD, "V2_qhet_mvmr_modelD_bootstrap1000.csv"), row.names = FALSE)
V1 <- read.csv("results/v4/V1_qhet_mvmr_modelD_bootstrapCI.csv")
cmp <- merge(V1[, c("outcome", "exposure", "OR", "OR_lo", "OR_hi")], Q[, c("outcome", "exposure", "OR", "OR_lo", "OR_hi", "I2")], by = c("outcome", "exposure"), suffixes = c("_100", "_1000"))
write.csv(cmp, file.path(OD, "V3_qhet_100_vs_1000_comparison.csv"), row.names = FALSE)
print(cmp, digits = 3)
