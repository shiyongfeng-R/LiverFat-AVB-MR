#!/usr/bin/env Rscript
# v4: qhet_mvmr (Q-minimisation, weak-instrument robust) percentile bootstrap CI for core Model D.
# Same statistic as MVMR::qhet_mvmr(CI=FALSE); resampling done with boot::boot in parallel (multicore) to keep run time bounded.
# MVMR's own CI=TRUE uses BCa intervals, whose jackknife step needs ~n extra fits; we report percentile intervals instead.
options(warn = -1)
args_full <- commandArgs(trailingOnly = FALSE); f_arg <- grep("^--file=", args_full, value = TRUE)
if (length(f_arg)) setwd(file.path(dirname(normalizePath(sub("^--file=", "", f_arg))), ".."))
OD <- "results/v4"; dir.create(OD, showWarnings = FALSE, recursive = TRUE)
lg <- file(file.path(OD, "v4_qhet_log.txt"), open = "wt"); say <- function(...) { m <- paste0(format(Sys.time(), "%H:%M:%S"), " ", paste0(...)); cat(m, "\n"); cat(m, "\n", file = lg); flush(lg) }
nc <- max(1, parallel::detectCores() - 2); say("cores used: ", nc)
ITER <- as.integer(Sys.getenv("ITER", "100"))
d0 <- read.csv("data/MVMR_harmonised_D_PDFF_BMI_SBP_ApoB.csv")
ex <- sub("^b_", "", grep("^b_", names(d0), value = TRUE)); P0 <- diag(length(ex))
rows <- list()
for (o in c("FinnGenR12_I9_AVBLOCK", "MVP_AVB_GCST90475953")) {
  d <- d0[d0$outcome == o, ]
  fm <- MVMR::format_mvmr(BXGs = as.matrix(d[, paste0("b_", ex)]), BYG = d$by, seBXGs = as.matrix(d[, paste0("se_", ex)]), seBYG = d$sy, RSID = d$rsid)
  t0 <- Sys.time(); est <- MVMR::qhet_mvmr(fm, pcor = P0, CI = FALSE, iterations = 1)[, 1]; t1 <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  say(o, ": point estimate in ", round(t1, 1), " s; projected ", round(t1 * ITER / nc / 60, 1), " min for ", ITER, " resamples")
  stat <- function(data, idx) { x <- data[idx, ]; class(x) <- class(data); MVMR::qhet_mvmr(x, pcor = P0, CI = FALSE, iterations = 1)[, 1] }
  set.seed(20261212); t0 <- Sys.time()
  b <- boot::boot(data = fm, statistic = stat, R = ITER, parallel = "multicore", ncpus = nc)
  say(o, ": bootstrap done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
  for (i in seq_along(ex)) { q <- quantile(b$t[, i], c(0.025, 0.975), na.rm = TRUE)
    rows[[length(rows) + 1]] <- data.frame(model = "D_PDFF_BMI_SBP_ApoB", outcome = o, exposure = ex[i], b = est[i], boot_se = sd(b$t[, i], na.rm = TRUE), lo = q[1], hi = q[2], iterations = ITER, n_ok = sum(is.finite(b$t[, i]))) }
  write.csv(b$t, file.path(OD, sprintf("qhet_boot_draws_D_%s.csv", o)), row.names = FALSE)
}
Q <- do.call(rbind, rows); Q$OR <- exp(Q$b); Q$OR_lo <- exp(Q$lo); Q$OR_hi <- exp(Q$hi)
# two-cohort meta using bootstrap SE
for (e in ex) { s <- Q[Q$exposure == e, ]; m <- meta::metagen(TE = s$b, seTE = s$boot_se, common = TRUE, random = TRUE, method.tau = "DL")
  Q <- rbind(Q, data.frame(model = "D_PDFF_BMI_SBP_ApoB", outcome = "META_AVB_DL", exposure = e, b = m$TE.random, boot_se = m$seTE.random, lo = m$lower.random, hi = m$upper.random, iterations = ITER, n_ok = NA,
    OR = exp(m$TE.random), OR_lo = exp(m$lower.random), OR_hi = exp(m$upper.random))) }
rownames(Q) <- NULL; write.csv(Q, file.path(OD, "V1_qhet_mvmr_modelD_bootstrapCI.csv"), row.names = FALSE)
say("QHET DONE")
close(lg)
