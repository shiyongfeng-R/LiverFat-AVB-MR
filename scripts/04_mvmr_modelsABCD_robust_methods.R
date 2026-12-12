#!/usr/bin/env Rscript
# v3 robustness analyses . Uses only installed packages; it never installs anything.
# Run from anywhere: Rscript scripts/<this file> (paths are relative to the repository root).
options(stringsAsFactors = FALSE, warn = 1)
args_full <- commandArgs(trailingOnly = FALSE)
f_arg <- grep("^--file=", args_full, value = TRUE)
if (length(f_arg)) setwd(file.path(dirname(normalizePath(sub("^--file=", "", f_arg))), ".."))
OD <- "results/v3"; dir.create(OD, showWarnings = FALSE, recursive = TRUE)
lg <- file(file.path(OD, "v3_log_mvmr.txt"), open = "wt")
say <- function(...) { m <- paste0(format(Sys.time(), "%H:%M:%S"), " ", paste0(...)); cat(m, "\n"); cat(m, "\n", file = lg); flush(lg) }
need <- c("TwoSampleMR", "MVMR", "MRPRESSO", "MendelianRandomization", "meta", "metafor")
for (p in need) say("[pkg] ", p, ": ", if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "MISSING (not installed; related step skipped)")
nz <- function(x) if (is.null(x) || length(x) == 0) NA else x[1]
safe <- function(expr, tag) tryCatch(expr, error = function(e) { say("ERROR in ", tag, ": ", conditionMessage(e)); NULL })
z <- qnorm(0.975)
OUTS <- c("FinnGenR12_I9_AVBLOCK", "MVP_AVB_GCST90475953", "MVP_PPM_GCST90475960", "MVP_SSS_GCST90475980")
AVB <- OUTS[1:2]
N_PDFF <- 71488
ivw <- function(bx, by, sy) { r <- TwoSampleMR::mr_ivw(bx, by, rep(1, length(bx)), sy); c(b = r$b, se = r$se, p = r$pval, n = length(bx)) }
meta2 <- function(b, se) {
  m <- meta::metagen(TE = b, seTE = se, common = TRUE, random = TRUE, method.tau = "DL")
  c(fe_b = m$TE.common, fe_se = m$seTE.common, fe_p = m$pval.common, re_b = m$TE.random, re_se = m$seTE.random, re_p = m$pval.random,
    I2 = m$I2, tau2 = m$tau2, Q = m$Q, Q_p = m$pval.Q)
}
zdiff <- function(b1, s1, b2, s2) { b1 <- unname(b1); s1 <- unname(s1); b2 <- unname(b2); s2 <- unname(s2); d <- b1 - b2; s <- sqrt(s1^2 + s2^2); c(diff = d, se = s, ratio_OR = exp(d), lo = exp(d - z * s), hi = exp(d + z * s), Z = d / s, P_het = 2 * pnorm(-abs(d / s))) }

snp <- read.csv("data/python_subtype_snp_table.csv")
H <- lapply(setNames(OUTS, OUTS), function(o) read.csv(sprintf("data/harmonised/PDFF_ALL56__%s.csv", o)))

mrows <- list()
# ---------------- 5. MVMR robustness ----------------
EXPS_ALL <- c("PDFF", "BMI", "SBP", "ApoB", "TG", "T2D")
SENS <- matrix(c(1, .35, .15, .10, .30, .20,
                 .35, 1, .25, .15, .25, .30,
                 .15, .25, 1, .10, .15, .15,
                 .10, .15, .10, 1, .45, .05,
                 .30, .25, .15, .45, 1, .20,
                 .20, .30, .15, .05, .20, 1), 6, 6, dimnames = list(EXPS_ALL, EXPS_ALL))
write.csv(SENS, file.path(OD, "S7_assumed_sensitivity_correlation_matrix.csv"))
say("sensitivity correlation matrix min eigenvalue: ", round(min(eigen(SENS)$values), 3))
slotv <- function(o, s) tryCatch(as.numeric(methods::slot(o, s)), error = function(e) rep(NA_real_, length(methods::slot(o, "Exposure"))))
mv_rows <- list(); cf_rows <- list(); q_rows <- list(); qh_rows <- list()
qhet_time <- NA
for (f in list.files("data", pattern = "^MVMR_harmonised_.*\\.csv$", full.names = TRUE)) {
  mname <- sub("^MVMR_harmonised_(.*)\\.csv$", "\\1", basename(f)); d0 <- read.csv(f)
  ex <- sub("^b_", "", grep("^b_", names(d0), value = TRUE)); P0 <- diag(length(ex)); dimnames(P0) <- list(ex, ex); Ps <- SENS[ex, ex]
  for (o in OUTS) { d <- d0[d0$outcome == o, ]; if (nrow(d) < 10) next
    BX <- as.matrix(d[, paste0("b_", ex)]); SX <- as.matrix(d[, paste0("se_", ex)])
    fm <- MVMR::format_mvmr(BXGs = BX, BYG = d$by, seBXGs = SX, seBYG = d$sy, RSID = d$rsid)
    for (cn in c("zero", "sensitivity")) {
      gc <- if (cn == "zero") 0 else safe(MVMR::phenocov_mvmr(Pcov = Ps, seBXGs = SX), "phenocov")
      if (is.null(gc)) next
      sf <- safe(MVMR::strength_mvmr(r_input = fm, gencov = gc), "strength")
      if (!is.null(sf)) cf_rows[[length(cf_rows) + 1]] <- data.frame(model = mname, outcome = o, covariance = cn, exposure = ex, nsnp = nrow(d), conditional_F = as.numeric(sf[1, ]))
      pl <- safe(MVMR::pleiotropy_mvmr(r_input = fm, gencov = gc), "pleiotropy")
      if (!is.null(pl)) q_rows[[length(q_rows) + 1]] <- data.frame(model = mname, outcome = o, covariance = cn, nsnp = nrow(d), Qstat = pl$Qstat, Q_df = nrow(d) - length(ex) - 1, Qpval = pl$Qpval)
      t0 <- Sys.time()
      qh <- safe(MVMR::qhet_mvmr(r_input = fm, pcor = if (cn == "zero") P0 else Ps, CI = FALSE, iterations = 100), "qhet")
      tt <- as.numeric(difftime(Sys.time(), t0, units = "secs")); if (is.na(qhet_time)) { qhet_time <- tt; say("first qhet_mvmr (CI=FALSE) took ", round(tt, 1), " s") }
      if (!is.null(qh)) qh_rows[[length(qh_rows) + 1]] <- data.frame(model = mname, outcome = o, covariance = cn, exposure = ex, b = as.numeric(unlist(qh)[seq_along(ex)]), se = NA, lo = NA, hi = NA, seconds = tt)
      if (mname == "D_PDFF_BMI_SBP_ApoB" && !is.na(qhet_time) && qhet_time < 1.5 && o %in% AVB) {
        set.seed(20261212); t1 <- Sys.time()
        qc <- safe(MVMR::qhet_mvmr(r_input = fm, pcor = if (cn == "zero") P0 else Ps, CI = TRUE, iterations = 100), "qhet_CI")
        if (!is.null(qc)) { qm <- as.matrix(qc); say("qhet CI (Model D, ", o, ", ", cn, ") ", round(as.numeric(difftime(Sys.time(), t1, units = "secs")), 1), " s; dims ", paste(dim(qm), collapse = "x"))
          qh_rows[[length(qh_rows)]]$lo <- as.numeric(qm[, 2]); qh_rows[[length(qh_rows)]]$hi <- as.numeric(qm[, 3])
          write.csv(qm, file.path(OD, sprintf("raw_qhet_CI_%s_%s_%s.csv", mname, o, cn))) } }
    }
    ivw0 <- safe(MVMR::ivw_mvmr(r_input = fm), "ivw_mvmr")
    if (!is.null(ivw0)) mv_rows[[length(mv_rows) + 1]] <- data.frame(model = mname, outcome = o, method = "MVMR-IVW (MVMR pkg)", exposure = ex, b = ivw0[, 1], se = ivw0[, 2], p = ivw0[, 4])
    inp <- MendelianRandomization::mr_mvinput(bx = BX, bxse = SX, by = d$by, byse = d$sy, exposure = ex, snps = d$rsid)
    r1 <- safe(MendelianRandomization::mr_mvivw(inp, model = "random"), "mvivw")
    if (!is.null(r1)) mv_rows[[length(mv_rows) + 1]] <- data.frame(model = mname, outcome = o, method = "MVMR-IVW (random)", exposure = ex, b = slotv(r1, "Estimate"), se = slotv(r1, "StdError"), p = slotv(r1, "Pvalue"))
    set.seed(20261212); r2 <- safe(MendelianRandomization::mr_mvmedian(inp, iterations = 1000, seed = 20261212), "mvmedian")
    if (!is.null(r2)) mv_rows[[length(mv_rows) + 1]] <- data.frame(model = mname, outcome = o, method = "MVMR-Median", exposure = ex, b = slotv(r2, "Estimate"), se = slotv(r2, "StdError"), p = slotv(r2, "Pvalue"))
    r3 <- safe(MendelianRandomization::mr_mvlasso(inp), "mvlasso")
    if (!is.null(r3)) { mv_rows[[length(mv_rows) + 1]] <- data.frame(model = mname, outcome = o, method = "MVMR-Lasso", exposure = ex, b = slotv(r3, "Estimate"), se = slotv(r3, "StdError"), p = slotv(r3, "Pvalue"))
      vs <- tryCatch(length(methods::slot(r3, "ValidSNPs")), error = function(e) NA); say("mvlasso ", mname, " ", o, ": valid SNPs ", vs, " of ", nrow(d)) }
    r4 <- safe(MendelianRandomization::mr_mvegger(inp, orientate = 1), "mvegger")
    if (!is.null(r4)) { mv_rows[[length(mv_rows) + 1]] <- data.frame(model = mname, outcome = o, method = "MVMR-Egger", exposure = ex, b = slotv(r4, "Estimate"), se = slotv(r4, "StdError.Est"), p = slotv(r4, "Pvalue.Est"))
      q_rows[[length(q_rows) + 1]] <- data.frame(model = mname, outcome = o, covariance = "MVMR-Egger intercept", nsnp = nrow(d), Qstat = slotv(r4, "Intercept")[1], Q_df = NA, Qpval = slotv(r4, "Pvalue.Int")[1]) }
  }
  say("MVMR done: ", mname)
}
MV <- do.call(rbind, mv_rows); rownames(MV) <- NULL
MV$OR <- exp(MV$b); MV$lo <- exp(MV$b - z * MV$se); MV$hi <- exp(MV$b + z * MV$se)
for (k in unique(paste(MV$model, MV$method, MV$exposure))) { d <- MV[paste(MV$model, MV$method, MV$exposure) == k & MV$outcome %in% AVB, ]
  if (nrow(d) != 2 || any(!is.finite(d$se))) next; m <- meta2(d$b, d$se)
  mrows[[length(mrows) + 1]] <- data.frame(analysis = paste("MVMR", d$model[1], d$method[1]), exposure = d$exposure[1], set = d$model[1], FinnGen_OR = d$OR[d$outcome == AVB[1]], MVP_OR = d$OR[d$outcome == AVB[2]],
    FE_OR = exp(m["fe_b"]), FE_lo = exp(m["fe_b"] - z * m["fe_se"]), FE_hi = exp(m["fe_b"] + z * m["fe_se"]), FE_p = m["fe_p"],
    DL_OR = exp(m["re_b"]), DL_lo = exp(m["re_b"] - z * m["re_se"]), DL_hi = exp(m["re_b"] + z * m["re_se"]), DL_p = m["re_p"], I2 = m["I2"], tau2 = m["tau2"], Q_p = m["Q_p"]) }
write.csv(MV, file.path(OD, "S8_mvmr_methods.csv"), row.names = FALSE)
if (length(cf_rows)) write.csv(do.call(rbind, cf_rows), file.path(OD, "S9_conditional_F_all_exposures.csv"), row.names = FALSE)
if (length(q_rows)) write.csv(do.call(rbind, q_rows), file.path(OD, "S10_mvmr_heterogeneity_Q.csv"), row.names = FALSE)
if (length(qh_rows)) { QH <- do.call(rbind, qh_rows); QH$OR <- exp(QH$b); QH$OR_lo <- exp(QH$lo); QH$OR_hi <- exp(QH$hi); write.csv(QH, file.path(OD, "S11_qhet_mvmr.csv"), row.names = FALSE) }
MM <- do.call(rbind, mrows); rownames(MM) <- NULL; write.csv(MM, file.path(OD, "S12b_two_cohort_meta_MVMR_FE_vs_DL.csv"), row.names = FALSE)
say("MVMR PART DONE")
close(lg)
