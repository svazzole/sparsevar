# C5: when floor(sparsity * n^2) == 0 the generator returns the all-zero
# matrix, whose spectral radius is exactly 0, and the simulators' stationarity
# loop `while ((l > 1) || (l == 0))` redraws it forever. A regression here is a
# hang, not a failure, so every call that used to loop runs under a time limit.
with_time_limit <- function(expr, seconds = 5) {
  setTimeLimit(elapsed = seconds, transient = TRUE)
  on.exit(setTimeLimit(elapsed = Inf), add = TRUE)
  expr
}

test_that("C5: simulate_var() errors instead of hanging at small n", {
  # the default sparsity = 0.05 gives zero non-zeros for every n <= 4
  for (n in 1:4) {
    expect_error(
      with_time_limit(simulate_var(n = n, p = 1, nobs = 50)),
      "sparsity.*non-zero",
      info = paste("n =", n)
    )
  }
  expect_error(
    with_time_limit(simulate_var(n = 10, p = 1, nobs = 50, sparsity = 0)),
    "sparsity.*non-zero"
  )
})

test_that("C5: the error names the smallest sparsity that works", {
  expect_error(with_time_limit(simulate_var(n = 4, p = 1, nobs = 50)),
               "0.0625", fixed = TRUE)
  # 1/9 is rounded up, so the value quoted is itself accepted
  expect_error(create_sparse_matrix(n = 3, sparsity = 0.05), "0.1112",
               fixed = TRUE)
  expect_equal(dim(create_sparse_matrix(n = 3, sparsity = 0.1112)), c(3, 3))
})

test_that("C5: the boundary itself still simulates", {
  set.seed(1)
  s <- with_time_limit(simulate_var(n = 4, p = 1, nobs = 50,
                                    sparsity = 1 / 16))
  expect_equal(dim(s$series), c(50, 4))
  set.seed(2)
  s <- with_time_limit(simulate_var(n = 5, p = 1, nobs = 50))
  expect_equal(dim(s$series), c(50, 5))
})

test_that("C5: create_sparse_matrix() rejects an empty or impossible density", {
  expect_error(create_sparse_matrix(n = 4, sparsity = 0.05), "non-zero")
  expect_error(create_sparse_matrix(n = 4, sparsity = 0), "non-zero")
  expect_error(create_sparse_matrix(n = 4, sparsity = 1.5))
  expect_error(create_sparse_matrix(n = 4, sparsity = NA))
  m <- create_sparse_matrix(n = 4, sparsity = 1 / 16)
  expect_equal(sum(m != 0), 1)
})

test_that("C5: simulate_varx() errors instead of hanging, naming the block", {
  # sparsity_a3 = 0.5 (default) is empty at k = 1
  expect_error(
    with_time_limit(simulate_varx(n = 10, k = 1, p = 1, nobs = 50)),
    "sparsity_a3"
  )
  # sparsity_a1 = 0.05 (default) is empty at n <= 4
  expect_error(
    with_time_limit(simulate_varx(n = 4, k = 3, p = 1, nobs = 50)),
    "sparsity_a1"
  )
  expect_error(
    with_time_limit(simulate_varx(n = 10, k = 3, p = 1, nobs = 50,
                                  sparsity_a2 = 0)),
    "sparsity_a2"
  )
})
