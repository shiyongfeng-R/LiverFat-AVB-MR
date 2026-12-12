#!/usr/bin/env Rscript
# Figure 1 (four panels) built from the R verification outputs. No package installation.
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(dplyr); library(meta)})
args_full <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_full, value = TRUE))))
setwd(file.path(here, ".."))
u <- read.csv("results/main/R_univariable_TwoSampleMR.csv")
mv <- read.csv("results/main/R_MVMR_IVW.csv")
cf <- read.csv("results/main/R_MVMR_conditional_F.csv")
mre <- "Inverse variance weighted (multiplicative random effects)"
OUTS <- c("FinnGenR12_I9_AVBLOCK", "MVP_AVB_GCST90475953", "META_AVB", "MVP_PPM_GCST90475960", "MVP_SSS_GCST90475980")
OLAB <- c("Primary: FinnGen R12 AVB", "Primary: MVP AVB", "Primary: meta-analysed AVB", "Secondary: MVP pacemaker in situ", "Secondary: MVP SSS")
z <- 1.959964
add_meta <- function(d, keys) {
  kk <- apply(d[, keys, drop = FALSE], 1, paste, collapse = "|")
  out <- list()
  for (k in unique(kk)) {
    s <- d[kk == k & d$outcome %in% OUTS[c(1, 2)], ]
    if (nrow(s) != 2) next
    m <- metagen(TE = s$b, seTE = s$se, common = FALSE, random = TRUE, method.tau = "DL")
    r <- s[1, ]; r$outcome <- "META_AVB"; r$b <- m$TE.random; r$se <- m$seTE.random; out[[length(out) + 1]] <- r
  }
  rbind(d, do.call(rbind, out))
}
ub <- u[u$method == mre, c("exposure", "iv_set", "outcome", "b", "se")]
ub <- add_meta(ub, c("exposure", "iv_set"))
A <- ub[ub$exposure == "PDFF" & ub$iv_set == "ALL56", ]; A$panel <- "A  Univariable MR estimates for liver fat (PDFF)"; A$label <- "PDFF, all 56 IVs"
B <- ub[ub$exposure == "PDFF" & ub$iv_set %in% c("Concordant_metabolic", "Discordant_retention"), ]; B$panel <- "B  PDFF instruments by lipid direction"
B$label <- ifelse(B$iv_set == "Concordant_metabolic", "Metabolic-concordant IVs (n=35)", "Lipid-retention IVs (n=21)")
C <- ub[ub$exposure != "PDFF", ]; C$panel <- "C  Cardiometabolic traits (univariable)"
C$label <- c(BMI = "BMI", SBP = "Systolic BP", ApoB = "ApoB", TG = "Triglycerides", T2D = "Type 2 diabetes (log-odds)")[C$exposure]
mvb <- mv[mv$exposure == "PDFF", c("model", "outcome", "b", "se")]; mvb <- add_meta(mvb, "model")
D <- mvb; D$exposure <- "PDFF"; D$panel <- "D  Direct effect of PDFF (multivariable MR)"
D$label <- c(A_lipid = "A: + ApoB, TG", B_cardiometabolic = "B: + BMI, T2D, SBP", C_logOR_full = "C: + BMI, SBP, ApoB, TG, T2D", D_PDFF_BMI_SBP_ApoB = "D (core): + BMI, SBP, ApoB")[D$model]
cfp <- cf[cf$exposure == "PDFF" & cf$outcome == "FinnGenR12_I9_AVBLOCK", ]
cfl <- setNames(round(cfp$conditional_F, 1), cfp$model)
D$label <- paste0(D$label, "  [cF ", cfl[D$model], "]")
cols <- c("exposure", "outcome", "b", "se", "panel", "label")
all <- rbind(A[, cols], B[, cols], C[, cols], D[, cols])
ordD <- unique(D$label[order(match(D$model, c("A_lipid", "B_cardiometabolic", "C_logOR_full", "D_PDFF_BMI_SBP_ApoB")))])
all <- all[all$outcome %in% OUTS, ]
all$OR <- exp(all$b); all$lo <- exp(all$b - z * all$se); all$hi <- exp(all$b + z * all$se)
all$outcome <- factor(OLAB[match(all$outcome, OUTS)], levels = OLAB)
all$sig <- (all$lo > 1) | (all$hi < 1)
write.csv(all, "results/v4/Figure1_v4_plot_data.csv", row.names = FALSE)
mkpanel <- function(p, ord, showx = FALSE, strip = TRUE) {
  d <- all[all$panel == p, ]; d$label <- factor(d$label, levels = rev(ord))
  g <- ggplot(d, aes(OR, label)) + geom_vline(xintercept = 1, linetype = "dashed", colour = "grey45", linewidth = 0.3) +
    geom_errorbar(aes(xmin = lo, xmax = hi, colour = sig), width = 0, linewidth = 0.5, orientation = "y") +
    geom_point(aes(colour = sig, shape = outcome == "Primary: meta-analysed AVB"), size = 1.9) +
    scale_colour_manual(values = c("FALSE" = "grey25", "TRUE" = "#B2182B"), guide = "none") +
    scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 18), guide = "none") +
    scale_x_log10(breaks = c(0.5, 1, 2), limits = c(0.5, 2.3)) +
    facet_grid(. ~ outcome) + labs(x = if (showx) "Odds ratio (95% CI), log scale" else NULL, y = NULL, subtitle = p) +
    theme_bw(base_size = 8, base_family = "Helvetica") +
    theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), plot.subtitle = element_text(face = "bold", size = 8.5),
          strip.text = element_text(size = 7, face = "bold"), strip.background = element_rect(fill = "grey93", colour = NA),
          axis.text.y = element_text(size = 7.2), axis.text.x = element_text(size = 6.5), panel.spacing.x = unit(0.5, "lines"),
          plot.margin = margin(2, 4, 2, 2))
  if (!strip) g <- g + theme(strip.text = element_blank(), strip.background = element_blank())
  g
}
pa <- mkpanel(unique(A$panel), "PDFF, all 56 IVs")
gh <- read.csv("results/v3/S3_group_heterogeneity_tests.csv")
gh <- gh[gh$grouping == "main_subtype" & gh$exclusion == "none", ]
map <- c(FinnGenR12_I9_AVBLOCK = OLAB[1], MVP_AVB_GCST90475953 = OLAB[2], META_AVB_RE = OLAB[3], MVP_PPM_GCST90475960 = OLAB[4], MVP_SSS_GCST90475980 = OLAB[5])
gh <- gh[gh$outcome %in% names(map), ]
lab <- data.frame(outcome = factor(map[gh$outcome], levels = OLAB), txt = sprintf("P[het]==%s", ifelse(gh$P_het < 0.001, formatC(gh$P_het, format = "e", digits = 1), sprintf("%.3f", gh$P_het))))
pb <- mkpanel(unique(B$panel), c("Metabolic-concordant IVs (n=35)", "Lipid-retention IVs (n=21)"), strip = FALSE) +
  geom_text(data = lab, aes(x = 2.25, y = 1.5, label = txt), parse = TRUE, inherit.aes = FALSE, size = 2.3, hjust = 1, colour = "grey20")
pc <- mkpanel(unique(C$panel), c("BMI", "Systolic BP", "ApoB", "Triglycerides", "Type 2 diabetes (log-odds)"), strip = FALSE)
pd <- mkpanel(unique(D$panel), ordD, showx = TRUE, strip = FALSE)
fig <- pa / pb / pc / pd + plot_layout(heights = c(1.3, 2, 5, 4)) +
  plot_annotation(caption = "Red: 95% CI excludes 1. Diamonds: random-effects (DerSimonian-Laird) meta-analysis of FinnGen R12 and MVP AVB.\nP_het: Wald test of the difference between the two PDFF variant groups (exploratory lipid-direction stratification).\ncF: Sanderson-Windmeijer conditional F-statistic for PDFF (FinnGen R12 models).",
  theme = theme(plot.caption = element_text(size = 7, hjust = 0, lineheight = 1.1), plot.margin = margin(5, 12, 5, 5)))
ggsave("results/v4/Figure1_v4.png", fig, width = 11, height = 7.2, dpi = 600, bg = "white")
ggsave("results/v4/Figure1_v4.pdf", fig, width = 11, height = 7.2, device = "pdf")
cat("Figure 1 written\n")
