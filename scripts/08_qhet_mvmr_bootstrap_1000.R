#!/usr/bin/env Rscript
# v1.0.1: qhet_mvmr (Q-minimisation) percentile bootstrap with 1,000 SNP resamples for core Model D.
# qhet_fast() is a vectorised re-implementation of the algorithm inside MVMR::qhet_mvmr(CI = FALSE) (MVMR 0.4): same two-step optimisation
# (optimize() over tau with an inner Nelder-Mead fit; then a final Nelder-Mead fit with that tau), same starting values and weights; only the
# per-SNP R loops are replaced by matrix operations (about 100x faster). Agreement with the package is checked below before the bootstrap starts.
# Usage: Rscript scripts/08_qhet_mvmr_bootstrap_1000.R <outcome> [cores]   (FinnGenR12_I9_AVBLOCK or MVP_AVB_GCST90475953)
options(warn = -1)
args_full <- commandArgs(trailingOnly = FALSE); f_arg <- grep("^--file=", args_full, value = TRUE)
if (length(f_arg)) setwd(file.path(dirname(normalizePath(sub("^--file=", "", f_arg))), ".."))
a <- commandArgs(trailingOnly = TRUE); o <- a[1]; nc <- if (length(a) > 1) as.integer(a[2]) else 5L
ITER <- as.integer(Sys.getenv("ITER", "1000")); NCHECK <- as.integer(Sys.getenv("NCHECK", "3"))
OD <- "results/v5"; dir.create(OD, showWarnings = FALSE, recursive = TRUE)
lgf <- file(file.path(OD, sprintf("qhet1000_log_%s.txt", o)), open = "wt"); say <- function(...) { m <- paste0(format(Sys.time(), "%H:%M:%S"), " ", paste0(...)); cat(m, "\n"); cat(m, "\n", file = lgf); flush(lgf) }
d0 <- read.csv("data/MVMR_harmonised_D_PDFF_BMI_SBP_ApoB.csv")
ex <- sub("^b_", "", grep("^b_", names(d0), value = TRUE)); K <- length(ex); P0 <- diag(K)
d <- d0[d0$outcome == o, ]
fm <- MVMR::format_mvmr(BXGs = as.matrix(d[, paste0("b_", ex)]), BYG = d$by, seBXGs = as.matrix(d[, paste0("se_", ex)]), seBYG = d$sy, RSID = d$rsid)
qhet_fast <- function(x, pcor = P0) {
  pihat <- as.matrix(x[, 4:(3 + K)]); se <- as.matrix(x[, (K + 4):ncol(x)]); g <- x$betaYG; sg <- x$sebetaYG; n <- nrow(x)
  W <- function(b, tau) sg^2 + rowSums((se %*% (pcor * (b %o% b))) * se) + tau
  Q2 <- function(b, tau) sum((1 / W(b, tau)) * (g - pihat %*% b)^2)
  PL <- function(tau) { bc <- stats::optim(rep(0, K), function(b) Q2(b, tau))$par; (Q2(bc, tau) - (n - 2))^2 }
  tau_i <- stats::optimize(PL, interval = c(-10, 10))$objective
  fit <- stats::optim(rep(0, K), function(b) Q2(b, tau_i))
  c(fit$par, conv = fit$convergence)
}
# check against the package on the full sample and on the first NCHECK bootstrap resamples
set.seed(20261212); allidx <- lapply(seq_len(ITER), function(i) sample.int(nrow(fm), replace = TRUE))
pkg <- function(x) MVMR::qhet_mvmr(x, pcor = P0, CI = FALSE, iterations = 1)[, 1]
sub_fm <- function(idx) { x <- fm[idx, ]; class(x) <- class(fm); x }
t0 <- Sys.time(); est_pkg <- pkg(fm); t_pkg <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
t0 <- Sys.time(); est_fast <- qhet_fast(fm); t_fast <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
chk <- parallel::mclapply(seq_len(NCHECK), function(i) { x <- sub_fm(allidx[[i]]); list(p = pkg(x), f = qhet_fast(x)) }, mc.cores = min(nc, NCHECK))
maxdiff <- max(abs(est_pkg - est_fast[1:K]), sapply(chk, function(z) max(abs(z$p - z$f[1:K]))))
say(o, ": package point fit ", round(t_pkg, 1), " s; fast fit ", round(t_fast, 2), " s; max |difference| across full sample and ", NCHECK, " resamples = ", signif(maxdiff, 3))
write.csv(data.frame(outcome = o, exposure = ex, b_package = est_pkg, b_fast = est_fast[1:K]), file.path(OD, sprintf("qhet_point_D_%s.csv", o)), row.names = FALSE)
if (maxdiff > 1e-3) stop("fast implementation does not match the package; aborting")
t0 <- Sys.time()
set.seed(1); res <- parallel::mclapply(allidx, function(idx) tryCatch(qhet_fast(sub_fm(idx)), error = function(e) rep(NA_real_, K + 1)), mc.cores = nc, mc.preschedule = TRUE)
m <- do.call(rbind, res); colnames(m) <- c(ex, "optim_conv"); m <- as.data.frame(m)
m$ok <- complete.cases(m[, ex]) & m$optim_conv == 0
write.csv(m, file.path(OD, sprintf("qhet_boot_draws_D_%s_1000.csv", o)), row.names = FALSE)
say(o, ": ", ITER, " resamples in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min; finite ", sum(complete.cases(m[, ex])), "; optim converged (code 0) ", sum(m$ok))
say(o, ": QHET1000 DONE")
