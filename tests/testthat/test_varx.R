# C2: fit_varx() returned class "var", so every consumer read $A -- the joint
# (n + k)-series regression -- and treated each exogenous input as one more
# endogenous shock. No error, no warning, wrong numbers. And naming $A with
# the n endogenous names made fit_varx() fail on any data with column names.

varx_case <- function(k = 1, p = 1, m = 1, seed = 3) {
  set.seed(seed)
  sx <- sparsevar::simulate_varx(n = 4, k = k, p = p, m = m, nobs = 150,
                                 sparsity_a1 = 0.3,
                                 sparsity_a3 = if (k == 1) 1 else 0.5)
  list(y = sx$series, x = as.matrix(sx$Xt), sim = sx)
}

test_that("C2a: a fitted VARX is c(\"varx\", \"var\")", {
  d <- varx_case()
  f <- sparsevar::fit_varx(d$y, p = 1, xt_matrix = d$x, m = 1)
  expect_identical(class(f), c("varx", "var"))
  expect_true(inherits(f, "var"))
  expect_identical(attr(f, "type"), "fit")
})

test_that("C2b: impulse_response() and companion_var() use the endogenous block", {
  d <- varx_case()
  f <- sparsevar::fit_varx(d$y, p = 1, xt_matrix = d$x, m = 1)
  irf <- sparsevar::impulse_response(f, len = 10)
  expect_identical(dim(irf$irf), c(4L, 4L, 11L))
  expect_identical(dim(irf$oirf), c(4L, 4L, 11L))
  expect_identical(dim(irf$cholP), c(4L, 4L))
  # the first step of the IRF is the identity; the second is A_1 itself
  expect_equal(irf$irf[, , 2], unname(as.matrix(f$newA[[1]])))
  expect_equal(unname(as.matrix(sparsevar::companion_var(f))),
               unname(f$newA[[1]]))
})

test_that("C2b: the companion form has p lags of n series, whatever m is", {
  d <- varx_case(k = 2, p = 2, m = 1)
  f <- sparsevar::fit_varx(d$y, p = 2, xt_matrix = d$x, m = 1)
  expect_length(f$newA, 2)
  expect_length(f$B, 1)
  expect_identical(dim(sparsevar::companion_var(f)), c(8L, 8L))

  g <- sparsevar::fit_varx(d$y, p = 1, xt_matrix = d$x, m = 2)
  expect_length(g$newA, 1)
  expect_length(g$B, 2)
  expect_identical(dim(sparsevar::companion_var(g)), c(4L, 4L))
})

test_that("C2b: summary() describes the endogenous system", {
  d <- varx_case()
  f <- sparsevar::fit_varx(d$y, p = 1, xt_matrix = d$x, m = 1)
  s <- summary(f)
  expect_identical(s$n_series, 4L)
  expect_identical(s$n_exogenous, 1L)
  expect_identical(s$density$entries, 16L)
  expect_identical(s$density$non_zero, sum(f$newA[[1]] != 0))
  expect_identical(s$density_exogenous$entries, 4L)
  expect_length(s$residual_sd, 4)

  out <- capture.output(print(s))
  expect_match(out[1], "^Sparse VARX\\(1\\)$")
  expect_true(any(grepl("Endogenous series: 4    Exogenous: 1", out,
                        fixed = TRUE)))
  expect_true(any(grepl("B[1]:", out, fixed = TRUE)))

  # a plain VAR summary is unchanged
  sv <- summary(sparsevar::fit_var(d$y, p = 1))
  expect_null(sv$n_exogenous)
  expect_null(sv$density_exogenous)
})

test_that("C2c: fit_varx() accepts named data and names every block", {
  d <- varx_case()
  colnames(d$y) <- paste0("y", 1:4)
  colnames(d$x) <- "oil"
  f <- sparsevar::fit_varx(d$y, p = 1, xt_matrix = d$x, m = 1)
  expect_identical(dimnames(f$newA[[1]]), list(paste0("y", 1:4),
                                                paste0("y", 1:4)))
  expect_identical(dimnames(f$B[[1]]), list(paste0("y", 1:4), "oil"))
  expect_identical(colnames(f$A[[1]]), c(paste0("y", 1:4), "oil"))

  # named endogenous series with an unnamed input get a default input name
  g <- sparsevar::fit_varx(d$y, p = 1, xt_matrix = unname(d$x), m = 1)
  expect_identical(colnames(g$B[[1]]), "x1")
})

test_that("C2: one exogenous input still gives matrices, not vectors", {
  d <- varx_case(k = 1)
  f <- sparsevar::fit_varx(d$y, p = 1, xt_matrix = d$x, m = 1)
  expect_true(is.matrix(f$B[[1]]))
  expect_identical(dim(f$B[[1]]), c(4L, 1L))
})

test_that("C2: resampling a VARX refuses rather than mixing up the systems", {
  d <- varx_case()
  f <- sparsevar::fit_varx(d$y, p = 1, xt_matrix = d$x, m = 1)
  irf <- sparsevar::impulse_response(f)
  expect_error(sparsevar::error_bands_irf(f, irf, verbose = FALSE),
               "not yet supported for VARX")
  expect_error(sparsevar::test_granger(f, list()),
               "not yet supported for VARX")
})

test_that("C2: a simulated VARX prints its blocks", {
  d <- varx_case(k = 1, p = 2)
  out <- capture.output(print(d$sim))
  expect_match(out[1], "^Sparse VARX\\(2\\)$")
  expect_true(any(grepl("Endogenous series: 4    Exogenous: 1", out,
                        fixed = TRUE)))
})
