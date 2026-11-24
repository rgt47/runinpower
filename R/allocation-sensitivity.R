#' Variance of the treatment effect with a common
#' pre- and post-randomization slope
#'
#' Variant of [var_gamma_matrix()] in which the run-in
#' slope delta is constrained to equal the placebo slope
#' beta. The run-in rows then load on beta, and the model
#' has two fixed effects (beta, gamma) for every design.
#' With r = 0 the result equals [var_gamma_matrix()].
#'
#' @inheritParams var_gamma_matrix
#' @return Numeric scalar: per-pair Var(gamma_hat).
#' @export
var_gamma_shared_slope <- function(r, k, f, sigma2, sigma_b2,
                                   t_interval) {
  des <- build_design(r, k, f, t_interval)
  merge_slope <- function(X) {
    if (r == 0) {
      return(X)
    }
    cbind(beta = X[, 'delta'] + X[, 'beta'],
          gamma = X[, 'gamma'])
  }
  Sigma <- build_R_matrix(des$p, sigma2) +
    sigma_b2 * des$Z %*% t(des$Z)
  .gls_var_direct(merge_slope(des$X_trt),
                  merge_slope(des$X_plc), Sigma, 2)
}


#' Variance of the treatment effect with a decaying
#' post-treatment effect
#'
#' Variant of [var_gamma_matrix()] in which the
#' between-arm offset at common close visit s is
#' gamma * k * t * exp(-lambda * s * t) rather than the
#' frozen gamma * k * t. The decay rate is treated as
#' known, so the analysis model is correctly specified.
#' lambda = 0 gives [var_gamma_matrix()]; lambda = Inf
#' gives complete washout at the first close visit. For
#' the bias when the decay is ignored, see
#' [bias_gamma_decay()].
#'
#' @inheritParams var_gamma_matrix
#' @param lambda Numeric, nonnegative. Decay rate of the
#'   offset per unit time.
#' @return Numeric scalar: per-pair Var(gamma_hat).
#' @export
var_gamma_close_decay <- function(r, k, f, sigma2, sigma_b2,
                                  t_interval, lambda) {
  stopifnot(lambda >= 0)
  des <- build_design(r, k, f, t_interval)
  Xt <- des$X_trt
  if (f > 0) {
    s <- seq_len(f)
    Xt[r + k + s, 'gamma'] <- t_interval * k *
      exp(-lambda * s * t_interval)
  }
  Sigma <- build_R_matrix(des$p, sigma2) +
    sigma_b2 * des$Z %*% t(des$Z)
  .gls_var_direct(Xt, des$X_plc, Sigma, des$ncol_X)
}
