#' Variance with replicated endpoint observations
#'
#' Computes Var(gamma_hat) when the final treatment
#' visit is replaced by n_rep closely-spaced
#' replicate measurements. The replicates are assumed
#' to be at essentially the same time point (separated
#' by days, not months), so each replicate has the same
#' random slope contribution but independent
#' measurement error. The effective residual variance
#' for the averaged endpoint is sigma2 / n_rep.
#'
#' Similarly, n_rep_pre replicates can be taken at
#' the baseline visit, reducing the baseline
#' measurement error contribution.
#'
#' Only part of the residual variance may be
#' replicable. Replicates taken days apart average
#' the measurement error (variance `sigma2_rep`) but
#' share the visit-level deviation (variance
#' `sigma2 - sigma2_rep`). The default
#' `sigma2_rep = sigma2` treats the whole residual as
#' replicable and so gives the largest possible gain.
#'
#' @param r Integer. Number of run-in observations
#'   (each at distinct time points, not replicates).
#' @param k Integer. Number of post-randomization
#'   observations.
#' @param f Integer. Number of common close
#'   observations.
#' @param sigma2 Numeric. Residual variance per
#'   single observation.
#' @param sigma_b2 Numeric. Random slope variance.
#' @param t_interval Numeric. Observation spacing.
#' @param n_rep_post Integer. Number of closely-spaced
#'   replicates at the final treatment visit
#'   (default 1, no replication).
#' @param n_rep_pre Integer. Number of closely-spaced
#'   replicates at the baseline visit
#'   (default 1, no replication).
#' @param sigma2_rep Numeric in \[0, sigma2\]. The part
#'   of `sigma2` that replication averages (default
#'   `sigma2`).
#' @return Numeric scalar: per-pair Var(gamma_hat).
#' @export
var_gamma_replicated <- function(r, k, f, sigma2,
                                  sigma_b2, t_interval,
                                  n_rep_post = 1,
                                  n_rep_pre = 1,
                                  sigma2_rep = sigma2) {
  stopifnot(sigma2_rep >= 0, sigma2_rep <= sigma2)
  p <- r + k + f
  des <- build_design(r, k, f, t_interval)
  Z <- des$Z
  G <- matrix(sigma_b2, 1, 1)

  sigma2_fixed <- sigma2 - sigma2_rep
  sigma2_vec <- rep(sigma2, p)
  sigma2_vec[p] <- sigma2_fixed + sigma2_rep / n_rep_post
  var_e0 <- sigma2_fixed + sigma2_rep / n_rep_pre

  # Change scores share the baseline error e_0, so every
  # element carries var_e0; the diagonal adds var(e_j).
  R_correct <- diag(sigma2_vec, p) + var_e0

  Ri <- solve(R_correct)

  H <- solve(solve(G) + t(Z) %*% Ri %*% Z)

  Xt <- des$X_trt
  Xp <- des$X_plc
  XRX <- t(Xt) %*% Ri %*% Xt + t(Xp) %*% Ri %*% Xp

  XtRZ <- t(Xt) %*% Ri %*% Z
  XpRZ <- t(Xp) %*% Ri %*% Z
  W <- XtRZ %*% H %*% t(XtRZ) + XpRZ %*% H %*% t(XpRZ)

  XSiX <- XRX - W
  V <- solve(XSiX)
  nc <- des$ncol_X
  V[nc, nc]
}
