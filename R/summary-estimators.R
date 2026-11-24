#' Contrast weights of a subject-level summary estimator
#'
#' Returns the weights that turn a participant's change
#' scores into a subject-level summary, and the design
#' constant `c` that makes the between-arm difference of
#' that summary unbiased for gamma under the linear model
#' of [build_design()].
#'
#' Two summaries are supported. `'avg'` is the
#' post-randomization mean minus the run-in mean (the
#' post mean alone when r = 0). `'slope'` is the OLS
#' slope of the raw outcome on time over the
#' randomization visit and the post-randomization
#' visits, minus the OLS slope over the run-in visits and
#' the randomization visit. Because the outcome is change
#' from baseline, the randomization visit enters each
#' slope as the point (0, 0). Each slope has an
#' intercept, so a participant's random slope b_i cancels
#' from the difference whenever r >= 1. With r = 0 the
#' slope summary is the post-randomization slope alone.
#'
#' @inheritParams var_gamma_matrix
#' @param estimator Character, `'avg'` or `'slope'`.
#' @return A list with components `w` (numeric vector of
#'   length r + k + f) and `c` (numeric scalar).
#' @export
summary_weights <- function(r, k, f, t_interval,
                            estimator = c('avg', 'slope')) {
  estimator <- match.arg(estimator)
  des <- build_design(r, k, f, t_interval)
  p <- des$p
  tm <- as.numeric(des$Z)
  post <- seq_len(k + f) + r
  pre <- seq_len(r)
  w <- numeric(p)
  if (estimator == 'avg') {
    w[post] <- 1 / (k + f)
    if (r > 0) w[pre] <- -1 / r
  } else {
    ols_w <- function(x) (x - mean(x)) / sum((x - mean(x))^2)
    w[post] <- ols_w(c(0, tm[post]))[-1]
    if (r > 0) w[pre] <- -ols_w(c(tm[pre], 0))[seq_len(r)]
  }
  gcol <- des$X_trt[, des$ncol_X]
  list(w = w, c = sum(w * gcol))
}


#' Marginal covariance of the change scores
#'
#' Sigma = R + Z G Z' for the random-slope model, with R
#' either the compound-symmetric change-score residual
#' sigma2 * (I + J) of [build_R_matrix()] or, when `rho`
#' is supplied, the change-score transform of AR(1) raw
#' errors from [build_R_matrix_ar1()].
#'
#' @inheritParams var_gamma_matrix
#' @param rho Numeric or NULL. AR(1) parameter of the raw
#'   errors. NULL gives independent raw errors.
#' @return A (r + k + f) square matrix.
#' @export
sigma_change_scores <- function(r, k, f, sigma2, sigma_b2,
                                t_interval, rho = NULL) {
  des <- build_design(r, k, f, t_interval)
  d_all <- as.numeric(des$Z) / t_interval
  R <- if (is.null(rho)) {
    build_R_matrix(des$p, sigma2)
  } else {
    build_R_matrix_ar1(des$p, sigma2, rho, d_all)
  }
  R + sigma_b2 * des$Z %*% t(des$Z)
}


#' Gamma-scale variance of a summary estimator under a
#' given marginal covariance
#'
#' Per-pair variance of the between-arm difference of a
#' subject-level summary, divided by c^2 so that it is
#' the variance of an unbiased estimator of gamma.
#' `'ancova'` uses the population regression coefficient
#' of the post mean on the run-in mean (estimation of the
#' coefficient is ignored); with r = 0 it equals `'avg'`.
#'
#' @inheritParams var_gamma_matrix
#' @param Sigma Marginal covariance of the change scores,
#'   for example from [sigma_change_scores()].
#' @param estimator Character, `'avg'`, `'ancova'` or
#'   `'slope'`.
#' @return Numeric scalar: per-pair gamma-scale variance.
#' @export
var_gamma_summary <- function(r, k, f, Sigma, t_interval,
                              estimator = c('avg', 'ancova',
                                            'slope')) {
  estimator <- match.arg(estimator)
  if (estimator == 'ancova') {
    sw <- summary_weights(r, k, f, t_interval, 'avg')
    if (r == 0) {
      return(2 * as.numeric(t(sw$w) %*% Sigma %*% sw$w) / sw$c^2)
    }
    p <- r + k + f
    w_pre <- c(rep(1 / r, r), rep(0, k + f))
    w_post <- c(rep(0, r), rep(1 / (k + f), k + f))
    v_pre <- as.numeric(t(w_pre) %*% Sigma %*% w_pre)
    v_post <- as.numeric(t(w_post) %*% Sigma %*% w_post)
    cv <- as.numeric(t(w_pre) %*% Sigma %*% w_post)
    return(2 * (v_post - cv^2 / v_pre) / sw$c^2)
  }
  sw <- summary_weights(r, k, f, t_interval, estimator)
  2 * as.numeric(t(sw$w) %*% Sigma %*% sw$w) / sw$c^2
}


#' Variance of the slope-change summary estimator
#'
#' Gamma-scale per-pair variance of the two-sample
#' comparison of subject-level slope changes (see
#' [summary_weights()]) under the random-slope model with
#' compound-symmetric change-score residuals. For r >= 1
#' the result does not depend on `sigma_b2`.
#'
#' @inheritParams var_gamma_matrix
#' @return Numeric scalar: per-pair gamma-scale variance.
#' @export
var_gamma_slope_change <- function(r, k, f, sigma2, sigma_b2,
                                   t_interval) {
  Sigma <- sigma_change_scores(r, k, f, sigma2, sigma_b2,
                               t_interval)
  var_gamma_summary(r, k, f, Sigma, t_interval, 'slope')
}


#' Expected value of each estimator under an arbitrary
#' treatment-effect profile
#'
#' Every estimator compared in Paper 4 is linear in the
#' arm means. Under a treatment-minus-placebo mean
#' difference `effect` at the post-randomization visits
#' (zero during run-in), this returns the expectation of
#' the GLS estimator (with the model of [build_design()]
#' and the stated covariance) and of the rescaled
#' averaged, ANCOVA and slope-change estimators. When
#' `effect` equals gamma times the gamma column of the
#' design, every component equals gamma.
#'
#' @inheritParams var_gamma_matrix
#' @param effect Numeric vector of length k + f: the true
#'   between-arm mean difference at each
#'   post-randomization visit.
#' @return Named numeric vector (`gls`, `avg`, `ancova`,
#'   `slope`).
#' @export
expected_gamma <- function(r, k, f, sigma2, sigma_b2,
                           t_interval, effect) {
  stopifnot(length(effect) == k + f)
  des <- build_design(r, k, f, t_interval)
  dmu <- c(rep(0, r), effect)
  Sigma <- sigma_change_scores(r, k, f, sigma2, sigma_b2,
                               t_interval)
  Si <- solve(Sigma)
  info <- t(des$X_trt) %*% Si %*% des$X_trt +
    t(des$X_plc) %*% Si %*% des$X_plc
  a_gls <- Si %*% des$X_trt %*% solve(info)[, des$ncol_X]
  sw_avg <- summary_weights(r, k, f, t_interval, 'avg')
  sw_slp <- summary_weights(r, k, f, t_interval, 'slope')
  # population ANCOVA: the run-in mean has no treatment
  # effect, so its expectation matches the averaged contrast
  e_avg <- sum(sw_avg$w * dmu) / sw_avg$c
  c(gls = sum(a_gls * dmu), avg = e_avg, ancova = e_avg,
    slope = sum(sw_slp$w * dmu) / sw_slp$c)
}
