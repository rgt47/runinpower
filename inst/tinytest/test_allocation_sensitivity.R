library(tinytest)

# Shared slope equals the free-slope model without run-in
expect_equal(var_gamma_shared_slope(0, 3, 1, 1, 1, 1),
             var_gamma_matrix(0, 3, 1, 1, 1, 1),
             tolerance = 1e-12,
             info = 'delta = beta is moot when r = 0')

# Shared slope: run-in and close visits are mirror images
for (cfg in list(c(2, 2, 0), c(3, 3, 0), c(1, 4, 2))) {
  expect_equal(
    var_gamma_shared_slope(cfg[1], cfg[2], cfg[3], 1, 1, 1),
    var_gamma_shared_slope(cfg[3], cfg[2], cfg[1], 1, 1, 1),
    tolerance = 1e-10,
    info = paste('mirror tie for', paste(cfg, collapse = ',')))
}
expect_equal(var_gamma_shared_slope(2, 2, 0, 1, 1, 1), 1.22905,
             tolerance = 1e-5,
             info = 'referee value for (2,2,0) under delta = beta')

# Free delta: zero run-in is optimal on the paper's grid
for (sb2 in c(0.1, 1, 5)) {
  for (J in 3:8) {
    expect_equal(optimal_allocation(J, 1, sb2, 1)$r, 0,
                 info = sprintf('J0* = 0, J = %d, sb2 = %g',
                                J, sb2))
  }
}

# Shared slope: the optimum is a tied mirror pair
opt <- optimal_allocation(6, 1, 1, 1,
                          var_fun = var_gamma_shared_slope)
expect_equal(nrow(opt$ties), 2,
             info = 'two tied optima at J = 6 under delta = beta')
expect_true(all(sort(opt$ties$r) == c(0, 3)),
            info = '(0,3,3) and (3,3,0) tie')

# Default optimal_allocation keeps the old components
opt <- optimal_allocation(5, 1, 1, 1)
expect_equal(c(opt$r, opt$k, opt$f), c(0, 3, 2),
             info = 'J = 5 optimum unchanged')
expect_equal(nrow(opt$ties), 1, info = 'unique optimum')

# J = 7 counterexample: the close phase enters below the
# single-swap crossover
v070 <- var_gamma_matrix(0, 7, 0, 1, 0.1, 1)
v061 <- var_gamma_matrix(0, 6, 1, 1, 0.1, 1)
v052 <- var_gamma_matrix(0, 5, 2, 1, 0.1, 1)
expect_true(v061 > v070 && v052 < v070,
            info = 'objective not convex along the close direction')

# Decay: lambda = 0 reproduces the frozen offset
expect_equal(var_gamma_close_decay(1, 3, 2, 1, 1, 1, 0),
             var_gamma_matrix(1, 3, 2, 1, 1, 1),
             tolerance = 1e-12, info = 'lambda = 0')
expect_equal(var_gamma_close_decay(0, 3, 0, 1, 1, 1, 0.5),
             var_gamma_matrix(0, 3, 0, 1, 1, 1),
             tolerance = 1e-12, info = 'no close visits')

# Scaling: V = (sigma2 / t^2) g(sigma_b2 t^2 / sigma2)
expect_equal(var_gamma_matrix(1, 3, 2, 3, 2, 2),
             3 / 4 * var_gamma_matrix(1, 3, 2, 1, 8 / 3, 1),
             tolerance = 1e-10, info = 'scale invariance')

# Replication with a partly replicable residual
expect_equal(
  var_gamma_replicated(0, 2, 0, 1, 0.25, 1, n_rep_post = 5),
  1.038462, tolerance = 1e-6,
  info = 'default reproduces the all-replicable value')
expect_equal(
  var_gamma_replicated(1, 2, 1, 1, 1, 1, n_rep_post = 3,
                       n_rep_pre = 2, sigma2_rep = 0),
  var_gamma_matrix(1, 2, 1, 1, 1, 1), tolerance = 1e-12,
  info = 'nothing replicable gives no gain')
red_full <- 1 - var_gamma_replicated(0, 2, 0, 1, 0.25, 1, 5) /
  var_gamma_matrix(0, 2, 0, 1, 0.25, 1)
red_half <- 1 - var_gamma_replicated(0, 2, 0, 1, 0.25, 1, 5,
                                     sigma2_rep = 0.5) /
  var_gamma_matrix(0, 2, 0, 1, 0.25, 1)
expect_true(red_half < red_full,
            info = 'gain shrinks with the replicable share')
expect_error(var_gamma_replicated(0, 2, 0, 1, 1, 1,
                                  sigma2_rep = 2),
             info = 'sigma2_rep cannot exceed sigma2')
