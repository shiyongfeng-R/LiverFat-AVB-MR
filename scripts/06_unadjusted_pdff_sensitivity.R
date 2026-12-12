#!/usr/bin/env Rscript
# v4: sensitivity analysis with UNADJUSTED (no BMI) MRI liver fat GWAS (Liu Y et al. eLife 2021; GCST90016673; UKB EUR n=32,858). No package installation.
options(stringsAsFactors = FALSE, warn = 1)
args_full <- commandArgs(trailingOnly = FALSE); f_arg <- grep("^--file=", args_full, value = TRUE)
if (length(f_arg)) setwd(file.path(dirname(normalizePath(sub("^--file=", "", f_arg))), ".."))
OD <- "results/v4"; dir.create(OD, showWarnings = FALSE, recursive = TRUE)
lg <- file(file.path(OD, "v4_unadj_log.txt"), open = "wt"); say <- function(...) { m <- paste0(format(Sys.time(), "%H:%M:%S"), " ", paste0(...)); cat(m, "\n"); cat(m, "\n", file = lg); flush(lg) }
nz <- function(x) if (is.null(x) || length(x) == 0) NA else x[1]
z <- qnorm(0.975); OUTS <- c("FinnGenR12_I9_AVBLOCK", "MVP_AVB_GCST90475953", "MVP_PPM_GCST90475960", "MVP_SSS_GCST90475980"); AVB <- OUTS[1:2]
ivw <- function(bx, by, sy) { r <- TwoSampleMR::mr_ivw(bx, by, rep(1, length(bx)), sy); c(b = r$b, se = r$se, p = r$pval) }
meta2 <- function(b, se) { m <- meta::metagen(TE = b, seTE = se, common = TRUE, random = TRUE, method.tau = "DL")
  c(fe_b = m$TE.common, fe_se = m$seTE.common, fe_p = m$pval.common, re_b = m$TE.random, re_se = m$seTE.random, re_p = m$pval.random, I2 = m$I2, tau2 = m$tau2, Q_p = m$pval.Q) }
tab <- read.csv("data/unadj_pdff/unadj_snp_lipid_table.csv")
uni <- list(); est <- list()
for (o in OUTS) { h <- read.csv(sprintf("data/unadj_pdff/harmonised/PDFFunadj_UNADJ__%s.csv", o)); h <- merge(h, tab[, c("rsid", "subtype")], by = "rsid")
  e <- ivw(h$bx, h$by, h$sy); fe <- TwoSampleMR::mr_ivw_fe(h$bx, h$by, rep(1, nrow(h)), h$sy)
  set.seed(20261212); wm <- TwoSampleMR::mr_weighted_median(h$bx, h$by, h$sx, h$sy, parameters = list(nboot = 1000))
  eg <- TwoSampleMR::mr_egger_regression(h$bx, h$by, h$sx, h$sy)
  q <- sum((h$by - e["b"] * h$bx)^2 / h$sy^2)
  set.seed(20261212)
  pr <- tryCatch(MRPRESSO::mr_presso(BetaOutcome = "by", BetaExposure = "bx", SdOutcome = "sy", SdExposure = "sx", OUTLIERtest = TRUE, DISTORTIONtest = TRUE, data = h, NbDistribution = 3000, SignifThreshold = 0.05), error = function(e) NULL)
  gp <- NA; nout <- NA; corrOR <- NA
  if (!is.null(pr)) { gp <- nz(pr[["MR-PRESSO results"]][["Global Test"]][["Pvalue"]]); ix <- tryCatch(pr[["MR-PRESSO results"]][["Distortion Test"]][["Outliers Indices"]], error = function(e) NULL)
    nout <- if (is.numeric(ix)) length(ix) else 0; corrOR <- nz(exp(pr[["Main MR results"]][["Causal Estimate"]][2])) }
  uni[[o]] <- data.frame(outcome = o, nsnp = nrow(h), b = e["b"], se = e["se"], OR = exp(e["b"]), lo = exp(e["b"] - z * e["se"]), hi = exp(e["b"] + z * e["se"]), p = e["p"],
    fe_OR = exp(fe$b), fe_p = fe$pval, wm_OR = exp(wm$b), wm_lo = exp(wm$b - z * wm$se), wm_hi = exp(wm$b + z * wm$se), wm_p = wm$pval,
    egger_OR = exp(eg$b), egger_p = eg$pval, egger_int = eg$b_i, egger_int_p = eg$pval_i, Q = q, Q_p = pchisq(q, nrow(h) - 1, lower.tail = FALSE),
    presso_global_p = gp, presso_n_outliers = nout, presso_corrected_OR = corrOR)
  for (lv in unique(h$subtype)) { d <- h[h$subtype == lv, ]; if (nrow(d) < 2) next; x <- ivw(d$bx, d$by, d$sy)
    est[[paste(o, lv)]] <- data.frame(outcome = o, group = lv, nsnp = nrow(d), b = x["b"], se = x["se"], p = x["p"], OR = exp(x["b"]), lo = exp(x["b"] - z * x["se"]), hi = exp(x["b"] + z * x["se"])) }
  say(o, " done") }
U <- do.call(rbind, uni); rownames(U) <- NULL
m <- meta2(U$b[U$outcome %in% AVB], U$se[U$outcome %in% AVB])
U <- rbind(U[, c("outcome", "nsnp", "b", "se", "OR", "lo", "hi", "p")], data.frame(outcome = c("META_AVB_FE", "META_AVB_DL"), nsnp = NA, b = c(m["fe_b"], m["re_b"]), se = c(m["fe_se"], m["re_se"]),
  OR = exp(c(m["fe_b"], m["re_b"])), lo = exp(c(m["fe_b"] - z * m["fe_se"], m["re_b"] - z * m["re_se"])), hi = exp(c(m["fe_b"] + z * m["fe_se"], m["re_b"] + z * m["re_se"])), p = c(m["fe_p"], m["re_p"])))
write.csv(do.call(rbind, uni), file.path(OD, "U1_unadj_univariable_full.csv"), row.names = FALSE)
write.csv(U, file.path(OD, "U2_unadj_univariable_with_meta.csv"), row.names = FALSE); say("meta I2=", round(m["I2"], 3), " Q_p=", round(m["Q_p"], 3))
G <- do.call(rbind, est); rownames(G) <- NULL; write.csv(G, file.path(OD, "U3_unadj_lipid_groups.csv"), row.names = FALSE)
# Model D with unadjusted PDFF
d0 <- read.csv("data/unadj_pdff/MVMR_harmonised_Dunadj_PDFFunadj_BMI_SBP_ApoB.csv"); ex <- c("PDFF", "BMI", "SBP", "ApoB"); mv <- list(); cf <- list()
for (o in OUTS) { d <- d0[d0$outcome == o, ]
  BX <- as.matrix(d[, paste0("b_", ex)]); SX <- as.matrix(d[, paste0("se_", ex)])
  fm <- MVMR::format_mvmr(BXGs = BX, BYG = d$by, seBXGs = SX, seBYG = d$sy, RSID = d$rsid)
  sf <- MVMR::strength_mvmr(fm, gencov = 0); cf[[o]] <- data.frame(outcome = o, exposure = ex, conditional_F = as.numeric(sf[1, ]), nsnp = nrow(d))
  pl <- MVMR::pleiotropy_mvmr(fm, gencov = 0)
  iv0 <- MVMR::ivw_mvmr(fm); mv[[paste(o, "ivw")]] <- data.frame(outcome = o, method = "MVMR-IVW", exposure = ex, b = iv0[, 1], se = iv0[, 2], p = iv0[, 4], Q = pl$Qstat, Q_p = pl$Qpval)
  inp <- MendelianRandomization::mr_mvinput(bx = BX, bxse = SX, by = d$by, byse = d$sy, exposure = ex, snps = d$rsid)
  r2 <- MendelianRandomization::mr_mvmedian(inp, iterations = 1000, seed = 20261212); mv[[paste(o, "med")]] <- data.frame(outcome = o, method = "MVMR-Median", exposure = ex, b = r2@Estimate, se = r2@StdError, p = r2@Pvalue, Q = NA, Q_p = NA)
  r3 <- MendelianRandomization::mr_mvlasso(inp); mv[[paste(o, "las")]] <- data.frame(outcome = o, method = "MVMR-Lasso", exposure = ex, b = r3@Estimate, se = r3@StdError, p = r3@Pvalue, Q = NA, Q_p = NA)
  r4 <- MendelianRandomization::mr_mvegger(inp, orientate = 1); mv[[paste(o, "egg")]] <- data.frame(outcome = o, method = "MVMR-Egger", exposure = ex, b = r4@Estimate, se = r4@StdError.Est, p = r4@Pvalue.Est, Q = r4@Intercept, Q_p = r4@Pvalue.Int)
  say("MVMR unadj ", o, " done") }
MV <- do.call(rbind, mv); rownames(MV) <- NULL
for (k in unique(paste(MV$method, MV$exposure))) { s <- MV[paste(MV$method, MV$exposure) == k & MV$outcome %in% AVB, ]; mm <- meta2(s$b, s$se)
  MV <- rbind(MV, data.frame(outcome = "META_AVB_DL", method = s$method[1], exposure = s$exposure[1], b = mm["re_b"], se = mm["re_se"], p = mm["re_p"], Q = mm["I2"], Q_p = mm["Q_p"])) }
MV$OR <- exp(MV$b); MV$lo <- exp(MV$b - z * MV$se); MV$hi <- exp(MV$b + z * MV$se)
write.csv(MV, file.path(OD, "U4_unadj_modelD_mvmr.csv"), row.names = FALSE); write.csv(do.call(rbind, cf), file.path(OD, "U5_unadj_modelD_conditionalF.csv"), row.names = FALSE)
say("UNADJ DONE"); close(lg)
