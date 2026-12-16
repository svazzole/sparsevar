# A4b: exports that no test touched, chosen by what the paper depends on:
# forecasts, information criteria, the scoring helpers behind the headline
# TPR/TNR/Frobenius numbers, and the plots every example draws.

# A VAR(p) forecast written out by hand, on the fit's own scale
reference_forecast <- function(f, h) {
  y <- f$series
  a <- f$A
  p <- length(a)
  state <- t(y[(nrow(y) - p + 1):nrow(y), , drop = FALSE])
  out <- matrix(0, ncol(y), h)
  for (s in seq_len(h)) {
    x <- 0
    for (k in seq_len(p)) x <- x + a[[k]] %*% state[, ncol(state) - k + 1]
    out[, s] <- x
    state <- cbind(state, x)
  }
  out * f$sd + as.vector(f$mu)
}

test_that("compute_forecasts() matches the VAR recursion for p = 1, 2, 3", {
  # for p > 1 the lags were matched to the wrong observations and a one-step
  # forecast failed outright
  set.seed(1)
  d <- simulate_var(n = 4, p = 2, nobs = 150, density = 0.3)$series
  for (p in 1:3) {
    f <- fit_var(d, p = p)
    for (h in c(1, 2, 5)) {
      expect_equal(compute_forecasts(f, h), reference_forecast(f, h),
                   info = paste("p =", p, "h =", h))
    }
  }
})

test_that("compute_forecasts() undoes scaling and starts from the end", {
  set.seed(2)
  d <- simulate_var(n = 3, p = 2, nobs = 120, density = 0.4)$series
  d <- sweep(d, 2, c(1, 10, 100), "*") + 5
  f <- fit_var(d, p = 2, scale = TRUE)
  expect_equal(compute_forecasts(f, 3), reference_forecast(f, 3))
  expect_error(compute_forecasts(f, 0))
})

test_that("inform_crit() returns AIC, BIC and HQ from the fit", {
  set.seed(3)
  d <- simulate_var(n = 4, p = 2, nobs = 150, density = 0.3)$series
  fits <- lapply(1:3, function(p) fit_var(d, p = p))
  ic <- inform_crit(fits)
  expect_s3_class(ic, "data.frame")
  expect_identical(names(ic), c("AIC", "BIC", "HannanQuinn"))
  expect_identical(nrow(ic), 3L)
  # the parameter count is the number of non-zero coefficients
  f <- fits[[2]]
  k <- sum(vapply(f$A, function(a) sum(a != 0), numeric(1)))
  t_obs <- nrow(f$residuals)
  ld <- log(det(f$sigma))
  expect_equal(ic$AIC[2], ld + 2 * k / t_obs)
  expect_equal(ic$BIC[2], ld + log(t_obs) * k / t_obs)
  expect_equal(ic$HannanQuinn[2], ld + 2 * k / t_obs * log(log(t_obs)))
  expect_error(inform_crit(list(1)), "var or vecm")
})

test_that("the scoring helpers give hand-computed values", {
  truth <- matrix(c(0.5, 0, 0, 0.3), 2)
  est <- matrix(c(0.4, 0.1, 0, 0), 2)
  expect_equal(true_positive_rate(truth, est), 1 / 2)
  expect_equal(true_negative_rate(truth, est), 1 / 2)
  expect_equal(accuracy(truth, est), 1 - 2 / 4)
  expect_equal(frob_norm(truth - est), sqrt(0.1^2 + 0.1^2 + 0.3^2))
  # no positives (or negatives) to recover: undefined, not 0 or 1
  expect_identical(true_positive_rate(matrix(0, 2, 2), est), NA_real_)
  expect_identical(true_negative_rate(matrix(1, 2, 2), est), NA_real_)
})

test_that("the plot functions draw without error", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  set.seed(4)
  sim <- simulate_var(n = 3, p = 1, nobs = 120, density = 0.4)
  f <- fit_var(sim$series, p = 1)
  irf <- impulse_response(f, len = 5)
  eb <- error_bands_irf(f, irf, m = 10, verbose = FALSE)
  expect_s3_class(plot_matrix(f$A[[1]]), "ggplot")
  expect_s3_class(plot_irf(irf, eb, 1, 2), "ggplot")
  expect_no_error(plot_var(sim, f))
  expect_no_error(plot_irf_grid(irf, eb, 1:2))
  expect_no_error(plot_vecm(fit_vecm(apply(sim$series, 2, cumsum) + 50,
                                     p = 1)))
  expect_error(plot_var(), "at least one var object")
})
