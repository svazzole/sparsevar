# C3: a time-slice fit used three windows. The coefficients came from all T
# rows, but $series/$residuals/$sigma (and the "theory" cutoff's inputs) came
# from rows 1..T-l and $mu from the mean of rows 1..T-2l, because
# standardization() dropped the last leaveOut rows a second time. So
# compute_forecasts() started from observation T - l and forecast periods
# already observed. The full sample is now canonical.

ts_data <- function() {
  set.seed(5)
  sparsevar::simulate_var(n = 5, p = 1, nobs = 200, sparsity = 0.25)$series + 3
}

test_that("C3: time-slice fits report the full sample", {
  d <- ts_data()
  for (pen in c("ENET", "SCAD", "MCP")) {
    f <- sparsevar::fit_var(d, p = 1, penalty = pen, method = "timeSlice",
                            leaveOut = 10)
    expect_identical(nrow(f$series), nrow(d), info = pen)
    expect_identical(nrow(f$residuals), nrow(d), info = pen)
    expect_equal(as.vector(f$mu), unname(colMeans(d)), info = pen)
    expect_equal(unname(f$series), unname(sweep(d, 2, colMeans(d))),
                 info = pen)
  }
})

test_that("C3: time-slice forecasts start from the last observation", {
  d <- ts_data()
  f <- sparsevar::fit_var(d, p = 1, method = "timeSlice", leaveOut = 10)
  mu <- as.vector(f$mu)
  expected <- f$A[[1]] %*% (d[nrow(d), ] - mu) + mu
  expect_equal(as.vector(sparsevar::compute_forecasts(f, 1)),
               as.vector(expected))
})

test_that("C3: the coefficients are the full-sample fit at the chosen lambda", {
  d <- ts_data()
  f <- sparsevar::fit_var(d, p = 1, method = "timeSlice", leaveOut = 10)
  g <- without_deprecation(sparsevar::var_enet(d, 1, f$lambda, list()))
  a <- matrix(stats::coef(g, s = f$lambda)[-1], nrow = 5, byrow = TRUE)
  expect_equal(unname(f$A[[1]]), a)
})

test_that("C3: centring uses exactly the rows passed, whatever the method", {
  d <- ts_data()
  for (meth in c("cv", "timeSlice")) {
    td <- without_deprecation(
      sparsevar::transform_data(d, 1, list(method = meth, leaveOut = 20))
    )
    expect_equal(as.vector(td$mu), unname(colMeans(d)), info = meth)
  }
})
