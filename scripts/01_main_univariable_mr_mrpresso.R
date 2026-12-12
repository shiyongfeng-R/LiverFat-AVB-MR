#!/usr/bin/env Rscript
# =====================================================================
# Liver fat (MRI-PDFF) -> bradyarrhythmia MR: R verification of the Python final analysis
# Run: Rscript scripts/01_main_univariable_mr_mrpresso.R   (paths are relative to the repository root)
# Inputs: data/ (summary-level, derived from public GWAS; no individual data)
# Outputs: ./results/main/
# This script NEVER installs packages: missing packages are reported and the related step is skipped.
# =====================================================================
options(stringsAsFactors = FALSE, warn = 1)
args_full <- commandArgs(trailingOnly = FALSE)
f_arg <- grep("^--file=", args_full, value = TRUE)
here <- if (length(f_arg)) dirname(normalizePath(sub("^--file=", "", f_arg))) else getwd()
setwd(file.path(here, ".."))
dir.create("results/main", showWarnings = FALSE, recursive = TRUE)
log_file <- file("results/main/run_log.txt", open = "wt")
say <- function(...) { msg <- paste0(...); cat(msg, "\n"); cat(msg, "\n", file = log_file) }

pkgs <- c("TwoSampleMR", "MVMR", "MRPRESSO", "ggplot2", "dplyr", "meta")
have <- vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)
for (p in pkgs) say(sprintf("[package check] %-12s : %s", p,
  if (have[p]) "installed" else "NOT INSTALLED -> related step skipped (please ask before installing)"))
suppressPackageStartupMessages({ if (have["ggplot2"]) library(ggplot2) })

ns <- read.csv("data/sample_sizes.csv")
N_EXP <- setNames(ns$N[ns$role == "exposure"], ns$name[ns$role == "exposure"])
N_OUT <- setNames(ns$N[ns$role == "outcome"], ns$name[ns$role == "outcome"])

uni_files <- list.files("data/harmonised", pattern = "\\.csv$", full.names = TRUE)
say("Univariable harmonised files: ", length(uni_files))

# ---------------- 1. TwoSampleMR: IVW / WM / Egger / heterogeneity / pleiotropy / Steiger ----------------
if (have["TwoSampleMR"]) {
  uni_res <- list()
  for (f in uni_files) {
    h <- read.csv(f)
    if (nrow(h) < 3) next
    ex <- h$exposure[1]; oc <- h$outcome[1]; lab <- h$iv_set[1]
    dat <- data.frame(SNP = h$rsid, beta.exposure = h$bx, se.exposure = h$sx, beta.outcome = h$by, se.outcome = h$sy,
                      pval.exposure = h$px, pval.outcome = h$py, mr_keep = TRUE, id.exposure = ex, id.outcome = oc,
                      exposure = ex, outcome = oc)
    r <- TwoSampleMR::mr(dat, method_list = c("mr_ivw_mre", "mr_ivw_fe", "mr_weighted_median", "mr_egger_regression"))
    het <- TwoSampleMR::mr_heterogeneity(dat, method_list = "mr_ivw")
    plt <- TwoSampleMR::mr_pleiotropy_test(dat)
    nE <- N_EXP[[ex]]; nO <- N_OUT[[oc]]
    rx <- sqrt(h$bx^2 / (h$bx^2 + nE * h$sx^2)); ry <- sqrt(h$by^2 / (h$by^2 + nO * h$sy^2))
    st <- TwoSampleMR::mr_steiger(p_exp = pmax(h$px, 1e-300), p_out = pmax(h$py, 1e-300), n_exp = rep(nE, nrow(h)),
                                  n_out = rep(nO, nrow(h)), r_exp = rx, r_out = ry)
    uni_res[[length(uni_res) + 1]] <- data.frame(exposure = ex, iv_set = lab, outcome = oc, method = r$method, nsnp = r$nsnp,
      b = r$b, se = r$se, pval = r$pval, OR = exp(r$b), lo = exp(r$b - 1.959964 * r$se), hi = exp(r$b + 1.959964 * r$se),
      Q = het$Q[1], Q_pval = het$Q_pval[1], egger_intercept = plt$egger_intercept[1], egger_int_p = plt$pval[1],
      steiger_correct = st$correct_causal_direction, steiger_p = st$steiger_test)
  }
  uni_res <- do.call(rbind, uni_res)
  write.csv(uni_res, "results/main/R_univariable_TwoSampleMR.csv", row.names = FALSE)
  say("TwoSampleMR rows: ", nrow(uni_res))
  if (have["meta"]) {   # FinnGen R12 + MVP AVB fixed-effect meta of IVW-MRE, cross-check of Python meta
    iv <- uni_res[uni_res$method == "Inverse variance weighted (multiplicative random effects)" &
                  uni_res$outcome %in% c("FinnGenR12_I9_AVBLOCK", "MVP_AVB_GCST90475953"), ]
    mm <- list()
    for (k in unique(paste(iv$exposure, iv$iv_set))) {
      s <- iv[paste(iv$exposure, iv$iv_set) == k, ]
      if (nrow(s) != 2) next
      m <- meta::metagen(TE = s$b, seTE = s$se, common = TRUE, random = FALSE)
      mm[[length(mm) + 1]] <- data.frame(exposure = s$exposure[1], iv_set = s$iv_set[1], b = m$TE.common, se = m$seTE.common,
        p = m$pval.common, OR = exp(m$TE.common), lo = exp(m$lower.common), hi = exp(m$upper.common), I2 = m$I2)
    }
    if (length(mm)) write.csv(do.call(rbind, mm), "results/main/R_meta_AVB_R12_MVP.csv", row.names = FALSE)
  }
} else say("TwoSampleMR missing: univariable re-check skipped")

# ---------------- 2. MR-PRESSO (main IV sets only) ----------------
if (have["MRPRESSO"]) {
  pres <- list()
  for (f in uni_files) {
    h <- read.csv(f)
    if (nrow(h) < 4 || !(h$iv_set[1] %in% c("ALL56", "P5e-8"))) next
    set.seed(20261212)
    pr <- tryCatch(MRPRESSO::mr_presso(BetaOutcome = "by", BetaExposure = "bx", SdOutcome = "sy", SdExposure = "sx",
                     OUTLIERtest = TRUE, DISTORTIONtest = TRUE, data = h, NbDistribution = max(3000, 20 * nrow(h)),
                     SignifThreshold = 0.05), error = function(e) NULL)
    if (is.null(pr)) next

    mr <- pr[["Main MR results"]]
    nout <- tryCatch(length(pr[["MR-PRESSO results"]][["Distortion Test"]][["Outliers Indices"]]), error = function(e) NA)
    pres[[length(pres) + 1]] <- data.frame(exposure = h$exposure[1], outcome = h$outcome[1],
      raw_b = mr[["Causal Estimate"]][1], raw_p = mr[["P-value"]][1], corr_b = mr[["Causal Estimate"]][2], corr_p = mr[["P-value"]][2],
      global_test_p = pr[["MR-PRESSO results"]][["Global Test"]][["Pvalue"]], n_outliers = nout)
  }
  if (length(pres)) write.csv(do.call(rbind, pres), "results/main/R_MRPRESSO.csv", row.names = FALSE)
  say("MR-PRESSO done: ", length(pres), " exposure-outcome pairs")
} else say("MRPRESSO missing: skipped")

# ---------------- 3. MVMR: conditional F (gencov = 0, as in Python) + IVW ----------------
if (have["MVMR"]) {
  mv_res <- list(); cf_res <- list()
  for (f in list.files("data", pattern = "^MVMR_harmonised_.*\\.csv$", full.names = TRUE)) {
    mname <- sub("^MVMR_harmonised_(.*)\\.csv$", "\\1", basename(f)); d <- read.csv(f)
    exps <- sub("^b_", "", grep("^b_", names(d), value = TRUE))
    for (oc in unique(d$outcome)) {
      x <- d[d$outcome == oc, ]
      fm <- MVMR::format_mvmr(BXGs = as.matrix(x[, paste0("b_", exps)]), BYG = x$by,
                              seBXGs = as.matrix(x[, paste0("se_", exps)]), seBYG = x$sy, RSID = x$rsid)
      sf <- MVMR::strength_mvmr(r_input = fm, gencov = 0)
      cf_res[[length(cf_res) + 1]] <- data.frame(model = mname, outcome = oc, exposure = exps, conditional_F = as.numeric(sf[1, ]))
      iv <- MVMR::ivw_mvmr(r_input = fm)
      mv_res[[length(mv_res) + 1]] <- data.frame(model = mname, outcome = oc, exposure = exps, nsnp = nrow(x),
        b = iv[, 1], se = iv[, 2], p = iv[, 4], OR = exp(iv[, 1]),
        lo = exp(iv[, 1] - 1.959964 * iv[, 2]), hi = exp(iv[, 1] + 1.959964 * iv[, 2]))
    }
  }
  write.csv(do.call(rbind, mv_res), "results/main/R_MVMR_IVW.csv", row.names = FALSE)
  write.csv(do.call(rbind, cf_res), "results/main/R_MVMR_conditional_F.csv", row.names = FALSE)
  say("MVMR done")
} else say("MVMR missing: skipped")

# ---------------- 4. Figure 1 (forest) + Table 1, built from the Python final estimates ----------------
py <- read.csv("data/python_figure1_input.csv")
write.csv(py, "results/main/Table1_core_results.csv", row.names = FALSE)
if (have["ggplot2"]) {
  py$label <- factor(py$label, levels = rev(unique(py$label)))
  py$panel <- factor(py$panel, levels = unique(py$panel))
  g <- ggplot(py, aes(x = OR, y = label)) +
    geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.25) + geom_point(size = 1.8) +
    facet_grid(panel ~ outcome, scales = "free_y", space = "free_y") + scale_x_log10() +
    labs(x = "Odds ratio (95% CI), log scale", y = NULL) + theme_bw(base_size = 8) +
    theme(strip.text.y = element_text(angle = 0), panel.grid.minor = element_blank())
  ggsave("results/main/Figure1_forest.pdf", g, width = 10, height = 6.5)
  ggsave("results/main/Figure1_forest.png", g, width = 10, height = 6.5, dpi = 600)
  say("Figure 1 saved to results/main/")
} else say("ggplot2 missing: Figure 1 skipped")
say("ALL DONE. Compare results/main/*.csv against data/python_*.csv before locking numbers.")
close(log_file)
