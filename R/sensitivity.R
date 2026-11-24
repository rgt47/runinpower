#' GLS variance of a fixed-effect element by direct inversion
#'
#' Internal helper. Assembles the per-pair information
#' matrix X_trt' Sigma^{-1} X_trt + X_plc' Sigma^{-1} X_plc
#' and returns the requested diagonal element of its inverse.
#'
#' @param X_trt,X_plc Fixed-effects design matrices.
#' @param Sigma Marginal covariance matrix.
#' @param idx Integer. Index of the target fixed effect.
#' @return Numeric scalar.
#' @noRd
.gls_var_direct <- function(X_trt, X_plc, Sigma, idx) {
  Si <- solve(Sigma)
  info <- t(X_trt) %*% Si %*% X_trt + t(X_plc) %*% Si %*% X_plc
  solve(info)[idx, idx]
}


#' Variance of the treatment effect with period-specific
#' random slopes
#'
#' Relaxes the single shared random slope of
#' [var_gamma_matrix()]. Each participant has three
#' random slopes: b0 (run-in), b1 (on-treatment), and b2
#' (common close), each with variance `sigma_b2`. The
#' change score at a common close visit accumulates the
#' on-treatment slope over the k treatment intervals and
#' the close slope thereafter. The correlations are
#' corr(b0, b1) = `rho_runin`, corr(b1, b2) = `rho_close`,
#' and corr(b0, b2) = `rho_runin * rho_close`, which keeps
#' the slope covariance positive semidefinite. The working
#' analysis is the change-score GLS analysis with the true
#' marginal covariance. With both correlations equal to 1
#' the result equals [var_gamma_matrix()].
#'
#' @inheritParams var_gamma_matrix
#' @param rho_runin Numeric in \[-1, 1\]. Correlation of
#'   the run-in and on-treatment slopes.
#' @param rho_close Numeric in \[-1, 1\]. Correlation of
#'   the on-treatment and common close slopes.
#' @return Numeric scalar: per-pair Var(gamma_hat).
#' @export
var_gamma_period_slopes <- function(r, k, f, sigma2, sigma_b2,
                                    t_interval, rho_runin = 1,
                                    rho_close = 1) {
  stopifnot(abs(rho_runin) <= 1, abs(rho_close) <= 1)
  des <- build_design(r, k, f, t_interval)
  p <- des$p
  z0 <- c(t_interval * seq_len(r) - t_interval * (r + 1),
          rep(0, k + f))
  z1 <- c(rep(0, r), t_interval * seq_len(k),
          rep(t_interval * k, f))
  z2 <- c(rep(0, r + k), t_interval * seq_len(f))
  Zm <- cbind(z0, z1, z2)
  rr <- rho_runin
  rc <- rho_close
  G <- sigma_b2 * matrix(c(1, rr, rr * rc,
                           rr, 1, rc,
                           rr * rc, rc, 1), 3, 3)
  Sigma <- build_R_matrix(p, sigma2) + Zm %*% G %*% t(Zm)
  .gls_var_direct(des$X_trt, des$X_plc, Sigma, des$ncol_X)
}


#' Variance of the treatment effect under the full-data
#' constrained analysis
#'
#' GLS variance of gamma_hat when the raw outcome vector,
#' including the randomization visit, is analyzed with a
#' common intercept across arms (the constrained
#' longitudinal data analysis, cLDA). The model has an
#' independent random intercept (variance `sigma_a2`) and
#' random slope (variance `sigma_b2`) and independent
#' within-visit residuals (variance `sigma2`). As
#' `sigma_a2` grows the result approaches the change-score
#' variance of [var_gamma_matrix()].
#'
#' @inheritParams var_gamma_matrix
#' @param sigma_a2 Numeric. Random intercept variance.
#' @return Numeric scalar: per-pair Var(gamma_hat).
#' @export
var_gamma_clda <- function(r, k, f, sigma2, sigma_a2, sigma_b2,
                           t_interval) {
  des <- build_design(r, k, f, t_interval)
  p <- des$p
  post <- seq_len(k + f) + r
  times <- c(as.numeric(des$Z)[seq_len(r)], 0,
             as.numeric(des$Z)[post])
  add_baseline <- function(X) {
    rbind(X[seq_len(r), , drop = FALSE], 0,
          X[post, , drop = FALSE])
  }
  Xt <- cbind(alpha = 1, add_baseline(des$X_trt))
  Xp <- cbind(alpha = 1, add_baseline(des$X_plc))
  Sigma <- sigma2 * diag(p + 1) + sigma_a2 +
    sigma_b2 * outer(times, times)
  .gls_var_direct(Xt, Xp, Sigma, ncol(Xt))
}


#' Relative bias of gamma_hat under a decaying
#' post-treatment offset
#'
#' The design of [build_design()] assumes that the
#' between-arm offset gamma * k * t is frozen through the
#' common close. Suppose instead that at close visit s the
#' true offset is gamma * k * t * exp(-lambda * s * t).
#' The change-score GLS estimator is then biased. This
#' function returns (E(gamma_hat) - gamma) / gamma, which
#' does not depend on gamma or on the sample size.
#'
#' @inheritParams var_gamma_matrix
#' @param lambda Numeric, nonnegative. Decay rate of the
#'   offset per unit time. Zero gives the frozen offset.
#' @return Numeric scalar: relative bias of gamma_hat.
#' @export
bias_gamma_decay <- function(r, k, f, sigma2, sigma_b2,
                             t_interval, lambda) {
  stopifnot(lambda >= 0)
  des <- build_design(r, k, f, t_interval)
  if (f == 0) {
    return(0)
  }
  p <- des$p
  Sigma <- build_R_matrix(p, sigma2) +
    sigma_b2 * des$Z %*% t(des$Z)
  Si <- solve(Sigma)
  info <- t(des$X_trt) %*% Si %*% des$X_trt +
    t(des$X_plc) %*% Si %*% des$X_plc
  s <- seq_len(f)
  dev <- c(rep(0, r + k),
           t_interval * k * (exp(-lambda * s * t_interval) - 1))
  shift <- solve(info, t(des$X_trt) %*% Si %*% dev)
  shift[des$ncol_X]
}
