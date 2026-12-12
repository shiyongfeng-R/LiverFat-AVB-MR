#!/usr/bin/env Rscript
# Figure 1 (v1.0.3): (A) univariable MR of liver fat (PDFF) with two instrument sets; (B) core multivariable MR (Model D) showing MVMR-IVW next to
# corrected Q-minimisation (script 10; MVMR 0.4.9 algorithm, 1,000 SNP bootstrap resamples). Primary outcomes only: AVB in FinnGen R12, MVP and their random-effects (DerSimonian-Laird) meta-analysis.
# Inputs are the shipped result tables; run from anywhere (paths are relative to the repository root). No package installation.
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(meta)})
args_full <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_full, value = TRUE))))
setwd(file.path(here, ".."))
z <- qnorm(0.975)
OUTS <- c("FinnGenR12_I9_AVBLOCK", "MVP_AVB_GCST90475953", "META_AVB")
OLAB <- c("FinnGen R12 AVB", "MVP AVB", "Pooled AVB (meta-analysis)")
mre <- "Inverse variance weighted (multiplicative random effects)"
dl_meta <- function(d) { m <- metagen(TE = d$b, seTE = d$se, common = FALSE, random = TRUE, method.tau = "DL"); c(b = m$TE.random, se = m$seTE.random) }
mkrow <- function(panel, label, method, outcome, b, se) data.frame(panel = panel, label = label, method = method, outcome = outcome, OR = exp(b), lo = exp(b - z * se), hi = exp(b + z * se))
rows <- list()
# ---- Panel A: univariable IVW (multiplicative random effects)
u <- read.csv("results/main/R_univariable_TwoSampleMR.csv")
ua <- u[u$exposure == "PDFF" & u$iv_set == "ALL56" & u$method == mre & u$outcome %in% OUTS[1:2], ]
LA1 <- "PDFF, BMI-adjusted IVs (51 / 53 SNPs)"; LA2 <- "PDFF, unadjusted IVs (10 SNPs)"
for (i in seq_len(nrow(ua))) rows[[length(rows) + 1]] <- mkrow("A", LA1, "IVW", ua$outcome[i], ua$b[i], ua$se[i])
mm <- dl_meta(ua[, c("b", "se")]); rows[[length(rows) + 1]] <- mkrow("A", LA1, "IVW", "META_AVB", mm["b"], mm["se"])
un <- read.csv("results/v4/U2_unadj_univariable_with_meta.csv"); un <- un[un$outcome %in% OUTS[1:2], ]
for (i in seq_len(nrow(un))) rows[[length(rows) + 1]] <- mkrow("A", LA2, "IVW", un$outcome[i], un$b[i], un$se[i])
mm <- dl_meta(un[, c("b", "se")]); rows[[length(rows) + 1]] <- mkrow("A", LA2, "IVW", "META_AVB", mm["b"], mm["se"])
# ---- Panel B: Model D MVMR-IVW and Q-minimisation (1,000 resamples)
cf <- read.csv("results/v3/S9_conditional_F_all_exposures.csv")
cf1 <- cf[cf$model == "D_PDFF_BMI_SBP_ApoB" & cf$outcome == "FinnGenR12_I9_AVBLOCK" & cf$exposure == "PDFF" & cf$covariance == "zero", "conditional_F"]
cu <- read.csv("results/v4/U5_unadj_modelD_conditionalF.csv"); cu1 <- cu[cu$outcome == "FinnGenR12_I9_AVBLOCK" & cu$exposure == "PDFF", "conditional_F"]
LB <- c(PDFF = sprintf("PDFF, BMI-adjusted IVs (cF ~%.0f)", cf1), PDFFu = sprintf("PDFF, unadjusted IVs (cF ~%.0f)", cu1), BMI = "BMI", SBP = "Systolic BP", ApoB = "ApoB")
s8 <- read.csv("results/v3/S8_mvmr_methods.csv"); s8 <- s8[s8$model == "D_PDFF_BMI_SBP_ApoB" & s8$method == "MVMR-IVW (MVMR pkg)" & s8$outcome %in% OUTS[1:2], ]
for (e in c("PDFF", "BMI", "SBP", "ApoB")) { s <- s8[s8$exposure == e, ]
  for (i in seq_len(nrow(s))) rows[[length(rows) + 1]] <- mkrow("B", LB[[e]], "MVMR-IVW", s$outcome[i], s$b[i], s$se[i])
  mm <- dl_meta(s[, c("b", "se")]); rows[[length(rows) + 1]] <- mkrow("B", LB[[e]], "MVMR-IVW", "META_AVB", mm["b"], mm["se"]) }
u4 <- read.csv("results/v4/U4_unadj_modelD_mvmr.csv"); u4 <- u4[u4$method == "MVMR-IVW" & u4$exposure == "PDFF" & u4$outcome %in% OUTS[1:2], ]
for (i in seq_len(nrow(u4))) rows[[length(rows) + 1]] <- mkrow("B", LB[["PDFFu"]], "MVMR-IVW", u4$outcome[i], u4$b[i], u4$se[i])
mm <- dl_meta(u4[, c("b", "se")]); rows[[length(rows) + 1]] <- mkrow("B", LB[["PDFFu"]], "MVMR-IVW", "META_AVB", mm["b"], mm["se"])
qc <- read.csv("results/v6_qhet_corrected/Qhet_corrected_results.csv")
QL <- "Q-minimization (corrected, 1,000 resamples)"
qmap <- list(PDFF_adj_zero = c(PDFF = "PDFF", BMI = "BMI", SBP = "SBP", ApoB = "ApoB"), PDFF_unadj_zero = c(PDFF = "PDFFu"))
for (an in names(qmap)) for (e in names(qmap[[an]])) for (o in c(OUTS[1:2], "META_DL_WALD")) {
  r <- qc[qc$analysis == an & qc$exposure == e & qc$outcome == o, ]; stopifnot(nrow(r) == 1)
  rows[[length(rows) + 1]] <- data.frame(panel = "B", label = LB[[qmap[[an]][[e]]]], method = QL, outcome = if (o == "META_DL_WALD") "META_AVB" else o, OR = r$OR, lo = r$L, hi = r$U) }
all <- do.call(rbind, rows); all$outcome <- factor(OLAB[match(all$outcome, OUTS)], levels = OLAB)
all$method <- factor(all$method, levels = c("IVW", "MVMR-IVW", "Q-minimization (corrected, 1,000 resamples)"))
write.csv(all, "results/v6_qhet_corrected/Figure1_v103_plot_data.csv", row.names = FALSE)
cols <- c("IVW" = "grey20", "MVMR-IVW" = "grey20", "Q-minimization (corrected, 1,000 resamples)" = "#D95F02")
shp <- c("IVW" = 16, "MVMR-IVW" = 16, "Q-minimization (corrected, 1,000 resamples)" = 17)
mk <- function(p, ord, title, strip, showx) {
  d <- all[all$panel == p, ]; d$label <- factor(d$label, levels = rev(ord))
  g <- ggplot(d, aes(OR, label, colour = method, shape = method)) + geom_vline(xintercept = 1, linetype = "dashed", colour = "grey45", linewidth = 0.3) +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.55, orientation = "y", position = position_dodge(width = 0.6)) +
    geom_point(size = 2, position = position_dodge(width = 0.6)) +
    scale_colour_manual(values = cols, breaks = names(cols)[2:3], labels = c("MVMR-IVW", "Q-minimization (corrected)")) +
    scale_shape_manual(values = shp, breaks = names(cols)[2:3], labels = c("MVMR-IVW", "Q-minimization (corrected)")) +
    scale_x_log10(breaks = c(0.5, 1, 2), labels = c("0.5", "1.0", "2.0")) + coord_cartesian(xlim = c(0.4, 2.1)) +
    facet_grid(. ~ outcome) + labs(x = if (showx) "Odds ratio (95% CI), log scale" else NULL, y = NULL, subtitle = title) +
    theme_bw(base_size = 8, base_family = "Helvetica") +
    theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), plot.subtitle = element_text(face = "bold", size = 8.5),
          strip.text = element_text(size = 7.5, face = "bold"), strip.background = element_rect(fill = "grey93", colour = NA),
          axis.text.y = element_text(size = 7.5), axis.text.x = element_text(size = 7), panel.spacing.x = unit(0.5, "lines"), plot.margin = margin(2, 6, 2, 2),
          legend.position = if (showx) "bottom" else "none", legend.title = element_blank(), legend.text = element_text(size = 7.5), legend.key.height = unit(0.8, "lines"))
  if (!strip) g <- g + theme(strip.text = element_blank(), strip.background = element_blank())
  g
}
pa <- mk("A", c(LA1, LA2), "A  Univariable MR of liver fat (PDFF) with two instrument sets", TRUE, FALSE) + guides(colour = "none", shape = "none")
pb <- mk("B", unname(LB[c("PDFF", "PDFFu", "BMI", "SBP", "ApoB")]), "B  Core multivariable MR (Model D: PDFF + BMI + SBP + ApoB), direct effects", FALSE, TRUE)
fig <- (pa / pb) + plot_layout(heights = c(1, 2.9)) +
  plot_annotation(caption = "A: IVW with multiplicative random effects. B: MVMR-IVW and Q-minimization (corrected algorithm; 1,000 SNP bootstrap resamples per cohort). cF: conditional F-statistic for PDFF (FinnGen R12).\nPooled: DerSimonian-Laird random-effects meta-analysis. Q-minimization CIs: bootstrap percentile CIs (single cohorts); DerSimonian-Laird Wald CIs using cohort bootstrap SEs (pooled).",
                  theme = theme(plot.caption = element_text(size = 7, hjust = 0, lineheight = 1.1), plot.margin = margin(5, 12, 5, 5)))
dir.create("figure", showWarnings = FALSE)
ggsave("figure/Figure1.png", fig, width = 10, height = 6.4, dpi = 600, bg = "white")
ggsave("figure/Figure1.pdf", fig, width = 10, height = 6.4, device = "pdf")
cat("Figure 1 written\n")
