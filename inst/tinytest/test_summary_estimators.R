cfac <- function(r, k, f, t = 1) t * (k * (k + 1) / 2 + k * f) / (k + f)
grid <- list(c(0, 2, 0), c(1, 1, 0), c(2, 2, 0), c(2, 2, 2),
             c(4, 3, 1), c(1, 3, 0))

for (d in grid) {
  r <- d[1]; k <- d[2]; f <- d[3]
  S <- sigma_change_scores(r, k, f, 1.3, 0.7, 0.5)
  expect_equal(
    var_gamma_summary(r, k, f, S, 0.5, 'avg'),
    var_gamma_avg(r, k, f, 1.3, 0.7, 0.5) / cfac(r, k, f, 0.5)^2,
    info = paste('avg summary matches var_gamma_avg / c^2 at',
                 paste(d, collapse = ',')))
  expect_equal(
    var_gamma_summary(r, k, f, S, 0.5, 'ancova'),
    var_gamma_ancova(r, k, f, 1.3, 0.7, 0.5) / cfac(r, k, f, 0.5)^2,
    info = paste('ancova summary matches var_gamma_ancova / c^2 at',
                 paste(d, collapse = ',')))
  v_gls <- var_gamma_matrix(r, k, f, 1.3, 0.7, 0.5)
  expect_true(
    v_gls <= var_gamma_slope_change(r, k, f, 1.3, 0.7, 0.5) * (1 + 1e-10),
    info = 'GLS is no worse than the slope-change estimator (Gauss-Markov)')
  lin <- 0.8 * 0.5 * c(seq_len(k), rep(k, f))
  expect_equal(
    unname(expected_gamma(r, k, f, 1.3, 0.7, 0.5, lin)),
    rep(0.8, 4),
    info = 'all four estimators are unbiased under the linear effect')
}

expect_equal(summary_weights(2, 2, 0, 1, 'slope')$c, 1,
             info = 'slope-change constant is 1 without a close phase')
expect_equal(summary_weights(2, 2, 2, 1, 'slope')$c, 0.5,
             info = 'close plateau halves the slope-change constant')
expect_equal(var_gamma_slope_change(2, 2, 0, 1, 1, 1), 3,
             info = 'slope-change variance at (2,2,0), unit parameters')
expect_equal(var_gamma_slope_change(2, 2, 0, 1, 1, 1),
             var_gamma_slope_change(2, 2, 0, 1, 400, 1),
             info = 'random slope cancels from the slope change (r >= 1)')
expect_equal(var_gamma_slope_change(0, 2, 0, 1, 1, 1),
             var_gamma_matrix(0, 2, 0, 1, 1, 1),
             info = 'with J0 = 0, J1 = 2 the post slope is the GLS estimator')

sb <- 1.7
S_ar <- sigma_change_scores(2, 2, 0, 1, sb, 1, rho = 0.6)
v_gls_ar <- var_gamma_ar1(2, 2, 0, 1, sb, 1, 0.6)
expect_true(v_gls_ar <= var_gamma_summary(2, 2, 0, S_ar, 1, 'ancova'),
            info = 'GLS under the true AR(1) is no worse than ANCOVA')
expect_equal(sigma_change_scores(2, 2, 1, 1, sb, 1, rho = 0),
             sigma_change_scores(2, 2, 1, 1, sb, 1),
             info = 'AR(1) with rho = 0 equals independent raw errors')

step <- c(2, 2)
eg <- expected_gamma(2, 2, 0, 1, 1, 1, step)
expect_equal(unname(eg['avg']), 2 / 1.5,
             info = 'step effect: averaged contrast over c')
expect_equal(unname(eg['slope']), 1,
             info = 'step effect: slope through baseline and two visits')

# Monte Carlo check of the slope-change variance
set.seed(11)
S <- sigma_change_scores(2, 3, 0, 1, 2, 1)
sw <- summary_weights(2, 3, 0, 1, 'slope')
L <- chol(S)
z <- matrix(rnorm(4e4 * 5), ncol = 5) %*% L
emp <- 2 * var(as.numeric(z %*% sw$w)) / sw$c^2
expect_equal(emp, var_gamma_slope_change(2, 3, 0, 1, 2, 1),
             tolerance = 0.03,
             info = 'simulated slope-change variance matches formula')
