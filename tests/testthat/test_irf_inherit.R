# T3b: the IRF resampling refits use the fit's own settings. Before this,
# error_bands_irf() and jackknife() thresholded only if told to again (default
# FALSE), so a thresholded fit got bands from *un-thresholded* refits; and every
# ENET refit ran at alpha = 1 whatever alpha the fit used, because var_enet()
# never passed alpha to glmnet.

irf_data <- function(seed = 41) {
  set.seed(seed)
  sparsevar::simulate_var(n = 5, p = 1, nobs = 100, sparsity = 0.3)$series
}

# the "hard" cutoff at n = 5 (0.455) is large, so a thresholded draw is easy to
# tell from an un-thresholded one: no surviving entry lies below it
hard_cut <- 5^(-0.49)
all_above_cut <- function(a_boot) {
  nz <- a_boot[a_boot != 0]
  length(nz) > 0 && all(abs(nz) >= hard_cut)
}

test_that("T3b: unset options are taken from the fit", {
  inherit <- sparsevar:::inherit_threshold_opts
  v_th <- list(threshold = TRUE, threshold_type = "theory",
               threshold_const = 0.75)
  v_soft <- list(threshold = TRUE, threshold_type = "soft",
                 threshold_const = NA_real_)
  v_num <- list(threshold = 0.05, threshold_type = NA_character_,
                threshold_const = NA_real_)
  v_off <- list(threshold = FALSE, threshold_type = NA_character_,
                threshold_const = NA_real_)

  # nothing given: the fit's spec, whole
  expect_identical(inherit(list(), v_th),
                   list(threshold = TRUE, threshold_type = "theory",
                        threshold_const = 0.75))
  expect_identical(inherit(list(), v_num), list(threshold = 0.05))
  expect_identical(inherit(list(), v_off), list(threshold = FALSE))

  # a given option wins; the rest still come from the fit
  expect_identical(inherit(list(threshold_const = 2), v_th),
                   list(threshold_const = 2, threshold = TRUE,
                        threshold_type = "theory"))
  expect_identical(inherit(list(threshold = FALSE), v_th),
                   list(threshold = FALSE))
  expect_identical(inherit(list(threshold = TRUE), v_soft),
                   list(threshold = TRUE, threshold_type = "soft"))

  # type and const are not filled in under a numeric or absent threshold, so
  # no "ignored" warning fires for an option the user never gave
  expect_identical(inherit(list(threshold = 0.1), v_th),
                   list(threshold = 0.1))
  expect_silent(sparsevar:::resolve_threshold(inherit(list(threshold = 0.1),
                                                      v_th)))

  # objects that record nothing (simulations, pre-1.1.0 fits): unchanged
  expect_identical(inherit(list(verbose = FALSE), list(A = 1)),
                   list(verbose = FALSE))
})

test_that("T3b: bootstrap bands of a thresholded fit are thresholded", {
  d <- irf_data()
  v <- sparsevar::fit_var(d, p = 1, threshold = TRUE, threshold_type = "hard")
  irf <- sparsevar::impulse_response(v)
  for (mode in c("fast", "slow")) {
    set.seed(1)
    eb <- sparsevar::error_bands_irf(v, irf, m = 4, verbose = FALSE,
                                     mode = mode)
    expect_true(all_above_cut(eb$Aboot), info = mode)

    # an explicit option still overrides the fit
    set.seed(1)
    eb_off <- sparsevar::error_bands_irf(v, irf, m = 4, verbose = FALSE,
                                         mode = mode, threshold = FALSE)
    expect_false(all_above_cut(eb_off$Aboot), info = mode)
  }
})

test_that("T3b: jackknife bands of a thresholded fit are thresholded", {
  d <- irf_data()
  v <- sparsevar::fit_var(d, p = 1, threshold = TRUE, threshold_type = "hard")
  irf <- sparsevar::impulse_response(v)
  eb <- sparsevar::error_bands_irf(v, irf, resampling = "jackknife",
                                   verbose = FALSE)
  expect_true(all_above_cut(eb$Aboot))
})

test_that("T3b: a fit that records nothing keeps the old default", {
  d <- irf_data()
  v <- sparsevar::fit_var(d, p = 1, threshold = TRUE, threshold_type = "hard")
  v[c("threshold", "threshold_type", "threshold_const", "alpha")] <- NULL
  irf <- sparsevar::impulse_response(v)
  set.seed(1)
  eb <- sparsevar::error_bands_irf(v, irf, m = 4, verbose = FALSE)
  expect_false(all_above_cut(eb$Aboot))
})

test_that("T3b: var_enet() fits at the alpha it is given", {
  # the time-slice ENET path fits everything through var_enet(); it used to
  # take alpha only for its lambda grid and then fit the lasso regardless
  d <- irf_data()
  f <- sparsevar::fit_var(d, p = 1, method = "timeSlice", alpha = 0.5)
  tr <- without_deprecation(
    sparsevar::transform_data(d, 1, list(method = "timeSlice"))
  )
  refit <- function(alpha) {
    g <- glmnet::glmnet(tr$X, tr$y, alpha = alpha, lambda = f$lambda)
    matrix(as.numeric(stats::coef(g))[-1], 5, 5, byrow = TRUE)
  }
  expect_equal(unname(f$A[[1]]), refit(0.5), tolerance = 1e-10)
  expect_gt(max(abs(f$A[[1]] - refit(1))), 1e-4)
})

test_that("T3b: the bootstrap refits use the fit's alpha", {
  d <- irf_data()
  v5 <- sparsevar::fit_var(d, p = 1, alpha = 0.5)
  v1 <- v5
  v1$alpha <- 1
  irf <- sparsevar::impulse_response(v5)
  for (mode in c("fast", "slow")) {
    set.seed(2)
    eb5 <- sparsevar::error_bands_irf(v5, irf, m = 3, verbose = FALSE,
                                      mode = mode)
    set.seed(2)
    eb1 <- sparsevar::error_bands_irf(v1, irf, m = 3, verbose = FALSE,
                                      mode = mode)
    # same draws, same lambda: only alpha differs, and it must matter
    expect_false(isTRUE(all.equal(eb5$Aboot, eb1$Aboot)), info = mode)
  }
})

test_that("T3b: threshold_type or threshold_const alone is not a cutoff", {
  # `opt$threshold` partially matched these, so threshold_const = 0.75 alone
  # thresholded at a fixed 0.75 and threshold_type = "soft" alone errored
  d <- irf_data()
  set.seed(1)
  f0 <- sparsevar::fit_var(d, p = 1)
  set.seed(1)
  f1 <- expect_silent(sparsevar::fit_var(d, p = 1, threshold_const = 0.75))
  expect_identical(f1$threshold, FALSE)
  expect_identical(f1$A, f0$A)
  set.seed(1)
  f2 <- expect_silent(sparsevar::fit_var(d, p = 1, threshold_type = "soft"))
  expect_identical(f2$A, f0$A)
})

test_that("T3b: slow refits of a legacy-cutoff fit raise no warning", {
  # threshold_fit_args() used to forward threshold_const for every type, so
  # each slow refit of a "soft"/"hard" fit warned that it was ignored
  d <- irf_data()
  v <- sparsevar::fit_var(d, p = 1, threshold = TRUE, threshold_type = "soft")
  irf <- sparsevar::impulse_response(v)
  set.seed(1)
  expect_no_warning(
    sparsevar::error_bands_irf(v, irf, m = 2, verbose = FALSE, mode = "slow")
  )
})
