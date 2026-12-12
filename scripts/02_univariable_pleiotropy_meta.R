#!/usr/bin/env Rscript
# v3 robustness analyses . Uses only installed packages; it never installs anything.
# Run from anywhere: Rscript scripts/<this file> (paths are relative to the repository root).
options(stringsAsFactors = FALSE, warn = 1)
args_full <- commandArgs(trailingOnly = FALSE)
f_arg <- grep("^--file=", args_full, value = TRUE)
if (length(f_arg)) setwd(file.path(dirname(normalizePath(sub("^--file=", "", f_arg))), ".."))
OD <- "results/v3"; dir.create(OD, showWarnings = FALSE, recursive = TRUE)
lg <- file(file.path(OD, "v3_log_uni.txt"), open = "wt")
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

# ---------------- 1. SNP-level lipid directions and classification audit ----------------
snp$TG_dir <- ifelse(snp$TG_beta > 0, "+", "-"); snp$ApoB_dir <- ifelse(snp$ApoB_beta > 0, "+", "-")
snp$TG_sig <- snp$TG_p < 0.05; snp$ApoB_sig <- snp$ApoB_p < 0.05
snp$sign_conflict_TG_ApoB <- sign(snp$TG_beta) != sign(snp$ApoB_beta)
snp$sig_conflict_TG_ApoB <- snp$sign_conflict_TG_ApoB & snp$TG_sig & snp$ApoB_sig
snp$rule_recheck <- ifelse((snp$TG_sig & snp$TG_beta < 0) | (snp$ApoB_sig & snp$ApoB_beta < 0), "Discordant_retention", "Concordant_metabolic")
snp$rule_matches <- snp$rule_recheck == snp$subtype
snp$grp_ApoB <- ifelse(snp$ApoB_sig & snp$ApoB_beta < 0, "ApoB_lowering", "ApoB_not_lowering")
snp$grp_TG <- ifelse(snp$TG_sig & snp$TG_beta < 0, "TG_lowering", "TG_not_lowering")
snp$grp_ApoB_sign <- ifelse(snp$ApoB_beta < 0, "ApoB_neg", "ApoB_pos")
snp$grp_TG_sign <- ifelse(snp$TG_beta < 0, "TG_neg", "TG_pos")
snp$r2 <- snp$F / (snp$F + N_PDFF - 2)
win <- function(c, s, e) snp$chr == c & snp$pos >= s & snp$pos <= e
snp$in_APOE <- win(19, 44.9e6, 45.9e6); snp$in_TM6SF2 <- win(19, 18.88e6, 19.88e6)
snp$in_PNPLA3 <- win(22, 43.82e6, 44.82e6); snp$in_GCKR <- win(2, 27.23e6, 28.23e6)
write.csv(snp, file.path(OD, "S1_snp_lipid_direction_table.csv"), row.names = FALSE)
say("rule re-check matches: ", sum(snp$rule_matches), "/", nrow(snp), "; sign conflicts TG vs ApoB: ", sum(snp$sign_conflict_TG_ApoB), "; significant conflicts: ", sum(snp$sig_conflict_TG_ApoB))
strength <- do.call(rbind, lapply(split(snp, snp$subtype), function(d) data.frame(group = d$subtype[1], n = nrow(d), F_mean = mean(d$F), F_median = median(d$F), F_min = min(d$F), F_max = max(d$F), R2_total = sum(d$r2))))
strength <- rbind(strength, data.frame(group = "ALL56", n = nrow(snp), F_mean = mean(snp$F), F_median = median(snp$F), F_min = min(snp$F), F_max = max(snp$F), R2_total = sum(snp$r2)))
write.csv(strength, file.path(OD, "S2_instrument_strength_by_group.csv"), row.names = FALSE)
say("locus SNPs: APOE=", paste(snp$rsid[snp$in_APOE], collapse = ";"), " TM6SF2=", paste(snp$rsid[snp$in_TM6SF2], collapse = ";"),
    " PNPLA3=", paste(snp$rsid[snp$in_PNPLA3], collapse = ";"), " GCKR=", paste(snp$rsid[snp$in_GCKR], collapse = ";"))

# ---------------- 4. univariable pleiotropy table + MR-PRESSO details (PDFF only) ----------------
uni <- list()
for (f in list.files("data/harmonised", full.names = TRUE)) { h <- read.csv(f); if (nrow(h) < 3) next
  ex <- h$exposure[1]; o <- h$outcome[1]; st <- h$iv_set[1]
  sets <- if (ex == "PDFF" && st == "ALL56") list(ALL56 = h) else if (ex == "PDFF") NULL else setNames(list(h), st)
  if (ex == "PDFF" && st == "ALL56") { hh <- merge(h, snp[, c("rsid", "subtype")], by = "rsid"); sets$Concordant_metabolic <- hh[hh$subtype == "Concordant_metabolic", ]; sets$Discordant_retention <- hh[hh$subtype == "Discordant_retention", ] }
  for (sn in names(sets)) { d <- sets[[sn]]
    e <- ivw(d$bx, d$by, d$sy)
    fe <- TwoSampleMR::mr_ivw_fe(d$bx, d$by, rep(1, nrow(d)), d$sy)
    set.seed(20261212); wm <- TwoSampleMR::mr_weighted_median(d$bx, d$by, d$sx, d$sy, parameters = list(nboot = 1000))
    eg <- TwoSampleMR::mr_egger_regression(d$bx, d$by, d$sx, d$sy)
    q <- sum((d$by - e["b"] * d$bx)^2 / d$sy^2); qdf <- nrow(d) - 1
    row <- data.frame(exposure = ex, set = sn, outcome = o, nsnp = nrow(d), ivw_mre_OR = exp(e["b"]), ivw_mre_lo = exp(e["b"] - z * e["se"]), ivw_mre_hi = exp(e["b"] + z * e["se"]), ivw_mre_p = e["p"],
      ivw_fe_OR = exp(fe$b), ivw_fe_p = fe$pval, wm_OR = exp(wm$b), wm_lo = exp(wm$b - z * wm$se), wm_hi = exp(wm$b + z * wm$se), wm_p = wm$pval,
      egger_OR = exp(eg$b), egger_lo = exp(eg$b - z * eg$se), egger_hi = exp(eg$b + z * eg$se), egger_p = eg$pval, egger_intercept = eg$b_i, egger_int_se = eg$se_i, egger_int_p = eg$pval_i,
      Q = q, Q_df = qdf, Q_p = pchisq(q, qdf, lower.tail = FALSE), I2 = max(0, (q - qdf) / q),
      presso_global_p = NA, presso_n_outliers = NA, presso_outliers = NA, presso_corrected_OR = NA, presso_corrected_p = NA, presso_distortion_p = NA)
    if (ex == "PDFF" && nrow(d) >= 4) {
      set.seed(20261212)
      pr <- safe(MRPRESSO::mr_presso(BetaOutcome = "by", BetaExposure = "bx", SdOutcome = "sy", SdExposure = "sx", OUTLIERtest = TRUE, DISTORTIONtest = TRUE,
                                     data = d, NbDistribution = 3000, SignifThreshold = 0.05), "presso")
      if (!is.null(pr)) { res <- pr[["MR-PRESSO results"]]; mm <- pr[["Main MR results"]]
        row$presso_global_p <- nz(res[["Global Test"]][["Pvalue"]])
        ix <- tryCatch(res[["Distortion Test"]][["Outliers Indices"]], error = function(e) NULL)
        if (is.null(ix) || !is.numeric(ix)) { ot <- tryCatch(res[["Outlier Test"]], error = function(e) NULL); ix <- if (!is.null(ot)) which(suppressWarnings(as.numeric(gsub("<", "", ot$Pvalue))) < 0.05) else integer(0) }
        row$presso_n_outliers <- length(ix); row$presso_outliers <- if (length(ix)) paste(d$rsid[ix], collapse = ";") else ""
        row$presso_corrected_OR <- nz(exp(mm[["Causal Estimate"]][2])); row$presso_corrected_p <- nz(mm[["P-value"]][2])
        row$presso_distortion_p <- nz(tryCatch(res[["Distortion Test"]][["Pvalue"]], error = function(e) NA)) } }
    uni[[length(uni) + 1]] <- row } }
UNI <- do.call(rbind, uni); rownames(UNI) <- NULL; write.csv(UNI, file.path(OD, "S6_univariable_pleiotropy_table.csv"), row.names = FALSE); say("univariable table done: ", nrow(UNI))

# ---------------- 4b. two-cohort AVB meta: FE vs DL ----------------
mrows <- list()
for (k in unique(paste(UNI$exposure, UNI$set))) { d <- UNI[paste(UNI$exposure, UNI$set) == k & UNI$outcome %in% AVB, ]; if (nrow(d) != 2) next
  b <- log(d$ivw_mre_OR); se <- (log(d$ivw_mre_hi) - log(d$ivw_mre_lo)) / (2 * z); m <- meta2(b, se)
  mrows[[length(mrows) + 1]] <- data.frame(analysis = "univariable", exposure = d$exposure[1], set = d$set[1], FinnGen_OR = d$ivw_mre_OR[d$outcome == AVB[1]], MVP_OR = d$ivw_mre_OR[d$outcome == AVB[2]],
    FE_OR = exp(m["fe_b"]), FE_lo = exp(m["fe_b"] - z * m["fe_se"]), FE_hi = exp(m["fe_b"] + z * m["fe_se"]), FE_p = m["fe_p"],
    DL_OR = exp(m["re_b"]), DL_lo = exp(m["re_b"] - z * m["re_se"]), DL_hi = exp(m["re_b"] + z * m["re_se"]), DL_p = m["re_p"], I2 = m["I2"], tau2 = m["tau2"], Q_p = m["Q_p"]) }

MM <- do.call(rbind, mrows); write.csv(MM, file.path(OD, "S12a_two_cohort_meta_univariable_FE_vs_DL.csv"), row.names = FALSE)
say("UNI PART DONE")
close(lg)
