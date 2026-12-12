#!/usr/bin/env Rscript
# v3 robustness analyses: lipid-direction grouping, locus exclusions, alternative groupings, leave-one-out (S1-S5b).
# (Truncated copy of the full v3 script: its univariable and MVMR blocks are run by scripts 02 and 04.) Uses only installed packages; it never installs anything.
# Run from anywhere: Rscript scripts/<this file> (paths are relative to the repository root).
options(stringsAsFactors = FALSE, warn = 1)
args_full <- commandArgs(trailingOnly = FALSE)
f_arg <- grep("^--file=", args_full, value = TRUE)
if (length(f_arg)) setwd(file.path(dirname(normalizePath(sub("^--file=", "", f_arg))), ".."))
OD <- "results/v3"; dir.create(OD, showWarnings = FALSE, recursive = TRUE)
lg <- file(file.path(OD, "v3_log.txt"), open = "wt")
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

# ---------------- 2+3. group heterogeneity under groupings and locus exclusions ----------------
GROUPINGS <- list(main_subtype = "subtype", ApoB_only = "grp_ApoB", TG_only = "grp_TG", ApoB_sign_only = "grp_ApoB_sign", TG_sign_only = "grp_TG_sign")
EXCL <- list(none = character(0), minus_APOE = "in_APOE", minus_TM6SF2 = "in_TM6SF2", minus_APOE_TM6SF2 = c("in_APOE", "in_TM6SF2"),
             minus_PNPLA3 = "in_PNPLA3", minus_GCKR = "in_GCKR", minus_all4 = c("in_APOE", "in_TM6SF2", "in_PNPLA3", "in_GCKR"))
grp_rows <- list(); est_rows <- list()
for (gn in names(GROUPINGS)) for (en in names(EXCL)) {
  g <- GROUPINGS[[gn]]; drop <- if (length(EXCL[[en]])) Reduce("|", lapply(EXCL[[en]], function(k) snp[[k]])) else rep(FALSE, nrow(snp))
  keep <- snp[!drop, c("rsid", g)]; names(keep)[2] <- "grp"
  levs <- sort(unique(keep$grp)); if (length(levs) != 2) next
  per <- list()
  for (o in OUTS) {
    h <- merge(H[[o]], keep, by = "rsid")
    for (lv in c(levs, "ALL")) {
      d <- if (lv == "ALL") h else h[h$grp == lv, ]
      if (nrow(d) < 3) next
      e <- ivw(d$bx, d$by, d$sy)
      est_rows[[length(est_rows) + 1]] <- data.frame(grouping = gn, exclusion = en, outcome = o, group = lv, nsnp = e["n"], b = e["b"], se = e["se"], p = e["p"], OR = exp(e["b"]), lo = exp(e["b"] - z * e["se"]), hi = exp(e["b"] + z * e["se"]))
      per[[paste(o, lv)]] <- e
    }
    # metafor meta-regression on SNP ratio estimates (fixed-effect + multiplicative check)
    mr <- safe(metafor::rma(yi = h$by / h$bx, sei = h$sy / abs(h$bx), mods = ~ factor(grp), method = "FE", data = h), "rma")
    a <- per[[paste(o, levs[1])]]; b <- per[[paste(o, levs[2])]]
    if (!is.null(a) && !is.null(b)) { zz <- zdiff(a["b"], a["se"], b["b"], b["se"])
      grp_rows[[length(grp_rows) + 1]] <- data.frame(grouping = gn, exclusion = en, outcome = o, group1 = levs[1], n1 = a["n"], group2 = levs[2], n2 = b["n"],
        OR1 = exp(a["b"]), OR2 = exp(b["b"]), ratio_OR = zz["ratio_OR"], ratio_lo = zz["lo"], ratio_hi = zz["hi"], Z = zz["Z"], P_het = zz["P_het"],
        P_metareg_FE = if (is.null(mr)) NA else mr$QMp) }
  }
  # meta-analysed AVB per group then difference
  ga <- list()
  for (lv in levs) { a <- per[[paste(AVB[1], lv)]]; b <- per[[paste(AVB[2], lv)]]; if (is.null(a) || is.null(b)) next
    m <- meta2(c(a["b"], b["b"]), c(a["se"], b["se"])); ga[[lv]] <- m
    est_rows[[length(est_rows) + 1]] <- data.frame(grouping = gn, exclusion = en, outcome = "META_AVB_DL", group = lv, nsnp = NA, b = m["re_b"], se = m["re_se"], p = m["re_p"], OR = exp(m["re_b"]), lo = exp(m["re_b"] - z * m["re_se"]), hi = exp(m["re_b"] + z * m["re_se"])) }
  for (ty in c("fe", "re")) if (length(ga) == 2) {
    a <- ga[[levs[1]]]; b <- ga[[levs[2]]]; zz <- zdiff(a[paste0(ty, "_b")], a[paste0(ty, "_se")], b[paste0(ty, "_b")], b[paste0(ty, "_se")])
    grp_rows[[length(grp_rows) + 1]] <- data.frame(grouping = gn, exclusion = en, outcome = paste0("META_AVB_", toupper(ty)), group1 = levs[1], n1 = NA, group2 = levs[2], n2 = NA,
      OR1 = exp(a[paste0(ty, "_b")]), OR2 = exp(b[paste0(ty, "_b")]), ratio_OR = zz["ratio_OR"], ratio_lo = zz["lo"], ratio_hi = zz["hi"], Z = zz["Z"], P_het = zz["P_het"], P_metareg_FE = NA) }
}
GH <- do.call(rbind, grp_rows); rownames(GH) <- NULL; write.csv(GH, file.path(OD, "S3_group_heterogeneity_tests.csv"), row.names = FALSE)
GE <- do.call(rbind, est_rows); rownames(GE) <- NULL; write.csv(GE, file.path(OD, "S4_group_estimates_by_grouping_exclusion.csv"), row.names = FALSE)
say("group heterogeneity done: ", nrow(GH), " tests")

# ---------------- 3b. leave-one-out ----------------
loo_rows <- list()
for (o in OUTS) { h <- merge(H[[o]], snp[, c("rsid", "subtype")], by = "rsid")
  for (lv in c("ALL56", "Concordant_metabolic", "Discordant_retention")) { d <- if (lv == "ALL56") h else h[h$subtype == lv, ]
    full <- ivw(d$bx, d$by, d$sy)
    for (i in seq_len(nrow(d))) { e <- ivw(d$bx[-i], d$by[-i], d$sy[-i])
      loo_rows[[length(loo_rows) + 1]] <- data.frame(outcome = o, set = lv, dropped = d$rsid[i], b = e["b"], se = e["se"], p = e["p"], OR = exp(e["b"]), full_OR = exp(full["b"]), full_p = full["p"]) } } }
LOO <- do.call(rbind, loo_rows); rownames(LOO) <- NULL; write.csv(LOO, file.path(OD, "S5_leave_one_out.csv"), row.names = FALSE)
LOOs <- do.call(rbind, lapply(split(LOO, paste(LOO$outcome, LOO$set)), function(d) data.frame(outcome = d$outcome[1], set = d$set[1], full_OR = d$full_OR[1], full_p = d$full_p[1],
  min_OR = min(d$OR), max_OR = max(d$OR), max_p = max(d$p), min_p = min(d$p), most_influential = d$dropped[which.max(abs(log(d$OR) - log(d$full_OR[1])))])))
write.csv(LOOs, file.path(OD, "S5b_leave_one_out_summary.csv"), row.names = FALSE); say("LOO done")

say("GROUPS PART DONE"); close(lg)
