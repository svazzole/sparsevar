# C2d: the simulators, create_sparse_matrix() and decompose_pi() silently
# discarded anything in `...` they did not read -- including misspelled
# *arguments*, which land in `...` too. simulate_var(N = 4) returned a
# 100-series system with no error.

test_that("C2d: simulate_var() rejects a misspelled argument", {
  expect_error(sparsevar::simulate_var(N = 4),
               "unknown option \"N\" - did you mean \"n\"\\?")
  expect_error(sparsevar::simulate_var(n = 5, nobs = 100, sparsty = 0.2),
               "did you mean \"sparsity\"")
})

test_that("C2d: the documented muMat spelling is caught, mu_mat works", {
  expect_error(sparsevar::simulate_var(n = 5, nobs = 100, muMat = 0.1),
               "did you mean \"mu_mat\"")
  set.seed(1)
  s <- sparsevar::simulate_var(n = 5, nobs = 100, mu_mat = 0.1, sd_mat = 0.5,
                               SNR = 2)
  expect_identical(ncol(s$series), 5L)
})

test_that("C2d: simulate_varx() and create_sparse_matrix() validate too", {
  expect_error(sparsevar::simulate_varx(n = 4, k = 2, sparsity_a1 = 0.3,
                                        sparsty_a2 = 0.9),
               "did you mean \"sparsity_a2\"")
  # simulate_var's fixedMat is not something simulate_varx() reads
  expect_error(sparsevar::simulate_varx(n = 4, k = 2, sparsity_a1 = 0.3,
                                        fixedMat = list()),
               "unknown option \"fixedMat\"")
  expect_error(sparsevar::create_sparse_matrix(n = 5, sparsity = 0.2,
                                               sdmat = 2),
               "did you mean \"sd_mat\"")
  set.seed(2)
  m <- sparsevar::create_sparse_matrix(n = 5, sparsity = 0.2, sd_mat = 2)
  expect_identical(dim(m), c(5L, 5L))
})

test_that("C2d: decompose_pi() takes no options", {
  set.seed(2)
  d <- apply(sparsevar::simulate_var(n = 4, p = 1, nobs = 200,
                                     sparsity = 0.3)$series, 2, cumsum) + 50
  v <- sparsevar::fit_vecm(d, p = 1)
  expect_error(sparsevar::decompose_pi(v, 1, method = "x"),
               "unknown option \"method\"")
  r <- sparsevar::decompose_pi(v, 2)
  expect_identical(dim(r$alpha), c(4L, 2L))
  expect_identical(dim(r$beta), c(4L, 2L))
  expect_equal(unname(r$beta[1:2, ]), diag(2))
})

# C2e: jackknife() has `mode` as a formal, so mode = "slow" bound to it, and
# the body then re-read it from `...`, found NULL and reset it to "fast".
test_that("C2e: mode = \"slow\" reaches the jackknife", {
  set.seed(1)
  d <- sparsevar::simulate_var(n = 4, p = 1, nobs = 150,
                               sparsity = 0.3)$series
  f <- sparsevar::fit_var(d, p = 1)
  irf <- sparsevar::impulse_response(f, len = 5)
  set.seed(3)
  fast <- sparsevar::error_bands_irf(f, irf, resampling = "jackknife",
                                     verbose = FALSE)
  set.seed(3)
  slow <- sparsevar::error_bands_irf(f, irf, resampling = "jackknife",
                                     verbose = FALSE, mode = "slow")
  # the slow path re-selects lambda on every draw, so the bands differ
  expect_false(isTRUE(all.equal(fast$irfUB, slow$irfUB)))
  expect_identical(attr(slow, "resampling"), "jackknife")
})

test_that("C2e: mode must be \"fast\" or \"slow\"", {
  set.seed(1)
  d <- sparsevar::simulate_var(n = 4, p = 1, nobs = 120,
                               sparsity = 0.3)$series
  f <- sparsevar::fit_var(d, p = 1)
  irf <- sparsevar::impulse_response(f, len = 5)
  # used to fall through to the slow branch
  expect_error(sparsevar::error_bands_irf(f, irf, verbose = FALSE,
                                          mode = "slwo"),
               "`mode` must be")
})

# C2f: cv fits named the field mse_sd, time-slice fits mseSD, and fit_vecm()
# read mseSD -- so fit_vecm(method = "cv")$mseSD was always NULL.
test_that("C2f: every fit path reports mse_sd", {
  set.seed(1)
  d <- sparsevar::simulate_var(n = 4, p = 1, nobs = 150,
                               sparsity = 0.3)$series
  dv <- apply(d, 2, cumsum) + 50
  for (meth in c("cv", "timeSlice")) {
    f <- sparsevar::fit_var(d, p = 1, method = meth)
    expect_true(is.numeric(f$mse_sd) && length(f$mse_sd) == 1, info = meth)
    expect_null(f$mseSD)
    v <- sparsevar::fit_vecm(dv, p = 1, method = meth)
    expect_true(is.numeric(v$mse_sd) && length(v$mse_sd) == 1, info = meth)
    expect_null(v$mseSD)
  }
})

# A1: fourteen incidental exports are deprecated and become internal in 1.2.0.
test_that("A1: deprecated exports warn from outside, and work", {
  m <- matrix(c(2, 0, 0, 1), 2)
  expect_warning(v <- sparsevar::l1norm(m), class = "deprecatedWarning")
  expect_identical(v, without_deprecation(sparsevar::l1norm(m)))
  expect_warning(sparsevar::spectral_radius(m),
                 "internal from sparsevar 1.2.0. Use max\\(Mod")
  expect_warning(sparsevar::check_is_var(list()), "inherits")
})

test_that("A1: the package's own calls do not warn", {
  # plot_var() draws; keep it from leaving an Rplots.pdf behind
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  set.seed(1)
  d <- sparsevar::simulate_var(n = 4, p = 1, nobs = 120,
                               sparsity = 0.3)$series
  expect_no_warning({
    f <- sparsevar::fit_var(d, p = 1)
    sparsevar::fit_var(d, p = 1, penalty = "SCAD", method = "timeSlice")
    irf <- sparsevar::impulse_response(f)
    eb <- sparsevar::error_bands_irf(f, irf, m = 10, verbose = FALSE)
    sparsevar::error_bands_irf(f, irf, resampling = "jackknife",
                               verbose = FALSE)
    sparsevar::test_granger(f, eb)
    sparsevar::compute_forecasts(f, 2)
    sparsevar::plot_var(f)
  })
})
