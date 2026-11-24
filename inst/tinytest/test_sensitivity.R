library(tinytest)

s2 <- 0.3338 + 0.0025
sb2 <- 0.9745
zz <- (qnorm(0.975) + qnorm(0.9))^2

# period-specific slopes collapse to the shared-slope model
for (cfg in list(c(2, 2, 0), c(2, 2, 2), c(0, 2, 2), c(3, 1, 4))) {
  expect_equal(
    var_gamma_period_slopes(cfg[1], cfg[2], cfg[3], s2, sb2, 1,
                            1, 1),
    var_gamma_matrix(cfg[1], cfg[2], cfg[3], s2, sb2, 1),
    tolerance = 1e-10,
    info = paste('rho = 1 reduces to var_gamma_matrix at',
                 paste(cfg, collapse = ','))
  )
}

# external oracle: referee report 2026-11-18, M3 table,
# (2, 2, 0), MIRIAD parameters, Delta = 0.25
n_rho <- sapply(c(0.95, 0.9, 0.8, 0.5), function(rho) {
  ceiling(zz * var_gamma_period_slopes(2, 2, 0, s2, sb2, 1,
                                       rho, 1) / 0.25^2)
})
expect_equal(n_rho, c(170, 194, 237, 332),
             info = 'rho sensitivity matches independent check')

# variance increases as the run-in correlation weakens
v_seq <- sapply(c(1, 0.9, 0.5, 0), function(rho)
  var_gamma_period_slopes(2, 2, 0, s2, sb2, 1, rho, 1))
expect_true(all(diff(v_seq) > 0),
            info = 'Var(gamma_hat) increases as rho_runin falls')

# variance increases as the close correlation weakens
v_close <- sapply(c(1, 0.9, 0.5), function(rho)
  var_gamma_period_slopes(2, 2, 2, s2, sb2, 1, 1, rho))
expect_true(all(diff(v_close) > 0),
            info = 'Var(gamma_hat) increases as rho_close falls')

# external oracle: referee report 2026-11-18, M2 table,
# sigma2 = sigma_b2 = t = 1
clda_tab <- rbind(
  c(0, 2, 0, 2.407, 2.727, 2.995),
  c(2, 1, 0, 2.378, 4.133, 5.313),
  c(2, 2, 2, 0.556, 0.973, 1.132)
)
for (i in seq_len(nrow(clda_tab))) {
  cfg <- clda_tab[i, 1:3]
  got <- sapply(c(0.01, 1, 100), function(sa)
    var_gamma_clda(cfg[1], cfg[2], cfg[3], 1, sa, 1, 1))
  expect_equal(round(got, 3), clda_tab[i, 4:6],
               info = paste('cLDA oracle at',
                            paste(cfg, collapse = ',')))
}

# cLDA is never less efficient and converges to change score
for (cfg in list(c(0, 2, 0), c(2, 2, 0), c(2, 2, 2))) {
  v_cs <- var_gamma_matrix(cfg[1], cfg[2], cfg[3], 1, 1, 1)
  v_lo <- var_gamma_clda(cfg[1], cfg[2], cfg[3], 1, 0.5, 1, 1)
  v_hi <- var_gamma_clda(cfg[1], cfg[2], cfg[3], 1, 1e8, 1, 1)
  expect_true(v_lo <= v_cs,
              info = 'cLDA variance at most the change-score one')
  expect_equal(v_hi, v_cs, tolerance = 1e-6,
               info = 'cLDA -> change score as sigma_a2 grows')
}

# bias is zero for a frozen offset and without a close
expect_equal(bias_gamma_decay(2, 2, 2, s2, sb2, 1, 0), 0,
             tolerance = 1e-12, info = 'no bias at lambda = 0')
expect_equal(bias_gamma_decay(2, 2, 0, s2, sb2, 1, 1), 0,
             info = 'no bias when f = 0')
expect_true(bias_gamma_decay(2, 2, 2, s2, sb2, 1, 0.5) > 0,
            info = 'a decaying offset inflates gamma_hat')

# Monte Carlo spot check of the bias formula
set.seed(20261118)
r <- 2; k <- 2; f <- 2; lam <- 0.5; gam <- 1
des <- build_design(r, k, f, 1)
p <- des$p
Sigma <- build_R_matrix(p, 1) + 1 * des$Z %*% t(des$Z)
Si <- solve(Sigma)
info <- t(des$X_trt) %*% Si %*% des$X_trt +
  t(des$X_plc) %*% Si %*% des$X_plc
cR <- chol(Sigma)
mu_trt <- as.numeric(des$X_trt %*% c(0, 0, gam))
mu_trt[(r + k + 1):p] <- gam * k * exp(-lam * seq_len(f))
n_rep <- 20000
eps_t <- matrix(rnorm(n_rep * p), n_rep, p) %*% cR
eps_p <- matrix(rnorm(n_rep * p), n_rep, p) %*% cR
y_t <- sweep(eps_t, 2, mu_trt, '+')
score <- t(des$X_trt) %*% Si %*% t(y_t) +
  t(des$X_plc) %*% Si %*% t(eps_p)
g_hat <- solve(info, score)[3, ]
mc_bias <- mean(g_hat) - gam
mc_se <- sd(g_hat) / sqrt(n_rep)
expect_true(
  abs(mc_bias - bias_gamma_decay(r, k, f, 1, 1, 1, lam) * gam) <
    4 * mc_se,
  info = 'analytic bias within 4 MC SE of simulated bias'
)
