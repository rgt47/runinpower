# Feasible-estimator simulation for Paper 4 (04-gls-vs-ttest).
#
# Variance components are estimated, not known. Five analyses per
# simulated trial: REML GLS with the true covariance form (nlme::lme),
# MMRM with unstructured covariance and Kenward-Roger df (mmrm),
# feasible ANCOVA on the run-in mean, the averaged change-score
# t-test, and the slope-change t-test.
#
# Run from the inner repo root after `R CMD INSTALL .`:
#   Rscript analysis/scripts/sim-feasible-gls.R [nsim]
# Output: analysis/data/derived_data/sim_feasible_gls.rds

library(runinpower)
library(nlme)
library(mmrm)
library(parallel)

args <- commandArgs(trailingOnly = TRUE)
nsim <- if (length(args)) as.integer(args[1]) else 1000L
gamma_true <- 0.5
sigma2 <- 1
t_int <- 1
base_seed <- 20261118L

cells <- expand.grid(design = c('(0,2,0)', '(2,2,0)', '(2,2,2)'),
                     ratio = c(1, 5), m = c(20, 50),
                     stringsAsFactors = FALSE)
design_counts <- list('(0,2,0)' = c(0, 2, 0), '(2,2,0)' = c(2, 2, 0),
                      '(2,2,2)' = c(2, 2, 2))

one_trial <- function(m, r, k, f, sigma_b2, des, L, sw_avg, sw_slp) {
  p <- des$p
  nc <- des$ncol_X
  beta0 <- c(rep(1, nc - 1), gamma_true)
  draw <- function(X) {
    t(replicate(m, as.numeric(X %*% beta0 + t(L) %*% rnorm(p))))
  }
  Y <- rbind(draw(des$X_trt), draw(des$X_plc))
  g <- rep(1:0, each = m)
  n <- 2 * m
  X_long <- do.call(rbind, lapply(g, function(gg) {
    if (gg == 1) des$X_trt else des$X_plc
  }))
  colnames(X_long) <- paste0('x', seq_len(nc))
  dat <- data.frame(id = factor(rep(seq_len(n), each = p)),
                    visit = factor(rep(seq_len(p), n)),
                    time = rep(as.numeric(des$Z), n),
                    y = as.numeric(t(Y)), X_long)
  fml <- as.formula(paste('y ~ 0 +', paste(colnames(X_long),
                                            collapse = ' + ')))
  gname <- paste0('x', nc)
  out <- matrix(NA_real_, 5, 3,
                dimnames = list(c('gls_reml', 'mmrm_us', 'ancova',
                                  'avg', 'slope'),
                                c('est', 'se', 'df')))
  fit <- tryCatch(
    lme(fml, random = ~ 0 + time | id,
        correlation = corCompSymm(0.5, form = ~ 1 | id, fixed = TRUE),
        data = dat, method = 'REML'),
    error = function(e) NULL)
  if (!is.null(fit)) {
    tt <- summary(fit)$tTable
    out['gls_reml', ] <- tt[gname, c('Value', 'Std.Error', 'DF')]
  }
  fm <- tryCatch(
    mmrm(update(fml, . ~ . + us(visit | id)), data = dat,
         method = 'Kenward-Roger'),
    error = function(e) NULL)
  if (!is.null(fm)) {
    cf <- summary(fm)$coefficients
    out['mmrm_us', ] <- cf[gname, c('Estimate', 'Std. Error', 'df')]
  }
  two_sample <- function(s, cc) {
    est <- (mean(s[g == 1]) - mean(s[g == 0])) / cc
    sp2 <- ((m - 1) * var(s[g == 1]) + (m - 1) * var(s[g == 0])) /
      (n - 2)
    c(est, sqrt(sp2 * 2 / m) / cc, n - 2)
  }
  out['avg', ] <- two_sample(as.numeric(Y %*% sw_avg$w), sw_avg$c)
  out['slope', ] <- two_sample(as.numeric(Y %*% sw_slp$w), sw_slp$c)
  post_mean <- rowMeans(Y[, (r + 1):p, drop = FALSE])
  if (r > 0) {
    pre_mean <- rowMeans(Y[, seq_len(r), drop = FALSE])
    lf <- summary(lm(post_mean ~ g + pre_mean))$coefficients
    out['ancova', ] <- c(lf['g', 1:2] / sw_avg$c, n - 3)
  } else {
    out['ancova', ] <- out['avg', ]
  }
  out
}

run_cell <- function(i) {
  set.seed(base_seed + i)
  cnt <- design_counts[[cells$design[i]]]
  r <- cnt[1]; k <- cnt[2]; f <- cnt[3]
  m <- cells$m[i]
  sigma_b2 <- cells$ratio[i]^2 * sigma2
  des <- build_design(r, k, f, t_int)
  S <- sigma_change_scores(r, k, f, sigma2, sigma_b2, t_int)
  L <- chol(S)
  sw_avg <- summary_weights(r, k, f, t_int, 'avg')
  sw_slp <- summary_weights(r, k, f, t_int, 'slope')
  reps <- lapply(seq_len(nsim), function(s) {
    one_trial(m, r, k, f, sigma_b2, des, L, sw_avg, sw_slp)
  })
  est <- sapply(reps, function(o) o[, 'est'])
  se <- sapply(reps, function(o) o[, 'se'])
  df <- sapply(reps, function(o) o[, 'df'])
  crit <- qt(0.975, df)
  ok <- !is.na(est)
  data.frame(
    design = cells$design[i], ratio = cells$ratio[i], m = m,
    estimator = rownames(est),
    n_ok = rowSums(ok),
    bias = rowMeans(est - gamma_true, na.rm = TRUE),
    emp_se = apply(est, 1, sd, na.rm = TRUE),
    se_ratio = sqrt(rowMeans(se^2, na.rm = TRUE)) /
      apply(est, 1, sd, na.rm = TRUE),
    coverage = rowMeans(abs(est - gamma_true) / se < crit,
                        na.rm = TRUE),
    power = rowMeans(abs(est) / se > crit, na.rm = TRUE),
    analytic_gls_se = sqrt(var_gamma_matrix(r, k, f, sigma2,
                                            sigma_b2, t_int) / m),
    row.names = NULL)
}

RNGkind('L\'Ecuyer-CMRG')
t0 <- Sys.time()
res <- mclapply(seq_len(nrow(cells)), run_cell,
                mc.cores = min(8L, detectCores()))
bad <- vapply(res, inherits, logical(1), 'try-error')
if (any(bad)) stop('cells failed: ', paste(which(bad), collapse = ', '))
sim <- do.call(rbind, res)
attr(sim, 'nsim') <- nsim
attr(sim, 'gamma') <- gamma_true
attr(sim, 'seed') <- base_seed
attr(sim, 'elapsed') <- format(Sys.time() - t0)
attr(sim, 'session') <- c(R = R.version.string,
                          nlme = as.character(packageVersion('nlme')),
                          mmrm = as.character(packageVersion('mmrm')))
out_dir <- file.path('analysis', 'data', 'derived_data')
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
saveRDS(sim, file.path(out_dir, 'sim_feasible_gls.rds'))
print(attr(sim, 'elapsed'))
