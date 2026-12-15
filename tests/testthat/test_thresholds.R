# T2: pin every cutoff's numeric value. Before these tests nothing asserted
# any cutoff's value, so "hard" was silently redefined into a copy of "soft"
# (1 / (p n log(T - p)) instead of n^-0.49) with the whole suite still green.
#
# apply_threshold() does not return its cutoff, so each test pins it from both
# sides: an entry a hair below tau is zeroed, one exactly at tau is kept
# (the rule is a * 1(|a| >= tau)).

# Thresholds a vector of entries placed around `tau` (scalar or matrix, the
# same shape as the coefficient matrix) and reports which survive.
kept_around <- function(tau, nc, p, nr, type, ...) {
  tau <- matrix(tau, nrow = nc, ncol = nc * p)
  below <- sparsevar:::apply_threshold(-tau * (1 - 1e-9), nr, nc, p,
                                       type = type, ...)
  at <- sparsevar:::apply_threshold(tau, nr, nc, p, type = type, ...)
  above <- sparsevar:::apply_threshold(-tau * (1 + 1e-9), nr, nc, p,
                                       type = type, ...)
  c(below = all(below == 0), at = all(at != 0), above = all(above != 0))
}

pinned <- c(below = TRUE, at = TRUE, above = TRUE)

test_that("T2: \"soft\" is 1 / (p n log(T - p))", {
  for (cfg in list(c(nc = 10, p = 2, nr = 198), c(nc = 4, p = 1, nr = 99),
                   c(nc = 30, p = 5, nr = 995))) {
    nc <- cfg[["nc"]]
    p <- cfg[["p"]]
    nr <- cfg[["nr"]]
    tau <- 1 / (p * nc * log(nr))
    expect_equal(kept_around(tau, nc, p, nr, "soft"), pinned,
                 info = paste(names(cfg), cfg, collapse = " "))
  }
})

test_that("T2: \"hard\" is n^-0.49, independent of T and p", {
  for (nc in c(4, 10, 30)) {
    tau <- nc^(-0.49)
    for (p in c(1, 5)) {
      for (nr in c(99, 198, 99999)) {
        expect_equal(kept_around(tau, nc, p, nr, "hard"), pinned,
                     info = paste("nc =", nc, "p =", p, "nr =", nr))
      }
    }
  }
  # the documented value at n = 10, which drives the small-n finding
  expect_equal(10^(-0.49), 0.3236, tolerance = 1e-4)
})

test_that("T2: \"theory\" is (sigma_i / s_j) C sqrt(log(n^2 p) / (T - p))", {
  nc <- 3
  p <- 2
  nr <- 198
  sigma <- c(0.5, 1, 2)
  s <- c(1, 4, 0.25)
  for (const in c(1, 0.75, 2)) {
    # row i, column (lag - 1) * n + j: s_j is tiled across both lag blocks
    tau <- outer(sigma, rep(s, p), "/") * const *
      sqrt(log(nc^2 * p) / nr)
    expect_equal(kept_around(tau, nc, p, nr, "theory",
                             sigma = sigma, s = s, const = const),
                 pinned, info = paste("C =", const))
  }
})

test_that("T2: \"soft\" and \"hard\" are different cutoffs", {
  # the regression this file exists for: two documented options collapsing
  # into one. At every setting here "hard" is several times "soft" (9.3x at
  # n = 4, p = 1, T - p = 99, the closest of the three).
  for (cfg in list(c(nc = 10, p = 2, nr = 198), c(nc = 4, p = 1, nr = 99),
                   c(nc = 30, p = 5, nr = 995))) {
    nc <- cfg[["nc"]]
    p <- cfg[["p"]]
    nr <- cfg[["nr"]]
    soft <- 1 / (p * nc * log(nr))
    hard <- nc^(-0.49)
    expect_gt(hard / soft, 5)

    # an entry between the two cutoffs separates them
    a <- matrix(sqrt(soft * hard), nrow = nc, ncol = nc * p)
    expect_true(all(sparsevar:::apply_threshold(a, nr, nc, p, "soft") != 0))
    expect_true(all(sparsevar:::apply_threshold(a, nr, nc, p, "hard") == 0))
  }
})

test_that("T2: the fit-path thresholding step routes each type to its cutoff", {
  # threshold_coefficients() is what every fit path calls; this checks the
  # type reaches apply_threshold() intact, not just that the formulas hold.
  set.seed(7)
  nc <- 5
  p <- 1
  series <- matrix(stats::rnorm(201 * nc), ncol = nc)
  nr <- nrow(series) - p
  soft <- 1 / (p * nc * log(nr))
  hard <- nc^(-0.49)
  a <- matrix(sqrt(soft * hard), nrow = nc, ncol = nc * p)

  thr <- function(type) {
    sparsevar:::resolve_threshold(list(threshold = TRUE,
                                       threshold_type = type))
  }
  out_soft <- sparsevar:::threshold_coefficients(a, series, nc, p, thr("soft"))
  out_hard <- sparsevar:::threshold_coefficients(a, series, nc, p, thr("hard"))
  expect_true(all(out_soft != 0))
  expect_true(all(out_hard == 0))
})

test_that("T2: the fit path feeds \"soft\" T - p design rows, not T", {
  # 09.7's original test compared two formulas written in the test itself;
  # this one goes through threshold_coefficients(). The cutoff falls as T
  # grows, so an entry just under the T - p cutoff (but above the T one)
  # is zeroed under T - p and would survive under T.
  set.seed(8)
  nc <- 4
  p <- 2
  series <- matrix(stats::rnorm(60 * nc), ncol = nc)
  big_t <- nrow(series)
  tau_tp <- 1 / (p * nc * log(big_t - p))
  tau_t <- 1 / (p * nc * log(big_t))
  expect_lt(tau_t, tau_tp * (1 - 1e-3))

  a <- matrix(tau_tp * (1 - 1e-4), nrow = nc, ncol = nc * p)
  thr <- sparsevar:::resolve_threshold(list(threshold = TRUE,
                                            threshold_type = "soft"))
  out <- sparsevar:::threshold_coefficients(a, series, nc, p, thr)
  expect_true(all(out == 0))
  expect_true(all(sparsevar:::threshold_coefficients(a / (1 - 1e-4), series,
                                                     nc, p, thr) != 0))
})
