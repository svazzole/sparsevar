# C5: when floor(density * n^2) == 0 the generator returned the all-zero
# matrix, whose spectral radius is exactly 0, and the simulators' stationarity
# loop `while ((l > 1) || (l == 0))` redrew it forever. 1.1.0 first made that
# an error; C4 then made a too-small density round up to one non-zero entry,
# so small systems simulate with the defaults. A regression here is a hang,
# not a failure, so every call that used to loop runs under a time limit.
with_time_limit <- function(expr, seconds = 5) {
  setTimeLimit(elapsed = seconds, transient = TRUE)
  on.exit(setTimeLimit(elapsed = Inf), add = TRUE)
  expr
}

test_that("C5/C4: simulate_var() simulates small n with the default density", {
  # the default density = 0.05 gives floor(0.05 * n^2) = 0 for every n <= 4
  for (n in 1:4) {
    set.seed(n)
    s <- with_time_limit(simulate_var(n = n, p = 1, nobs = 50))
    expect_equal(dim(s$series), c(50, n), info = paste("n =", n))
    expect_gte(sum(s$A[[1]] != 0), 1)
  }
  set.seed(9)
  s <- with_time_limit(simulate_var(n = 3, p = 2, nobs = 60))
  expect_length(s$A, 2)
})

test_that("C5: an empty or impossible density is an error, not a hang", {
  expect_error(
    with_time_limit(simulate_var(n = 10, p = 1, nobs = 50, density = 0)),
    "`density` must be > 0"
  )
  expect_error(create_sparse_matrix(n = 4, density = 0), "must be > 0")
  expect_error(create_sparse_matrix(n = 4, density = 1.5))
  expect_error(create_sparse_matrix(n = 4, density = NA))
})

test_that("C4: a density too small for the matrix gives one non-zero entry", {
  set.seed(1)
  expect_equal(sum(create_sparse_matrix(n = 4, density = 0.05) != 0), 1)
  # at or above 1 / n^2 the count is floor(density * n^2), as it always was
  expect_equal(sum(create_sparse_matrix(n = 4, density = 1 / 16) != 0), 1)
  expect_equal(sum(create_sparse_matrix(n = 10, density = 0.05) != 0), 5)
})

test_that("C5/C4: simulate_varx() simulates with its default densities", {
  # density_a3 = 0.5 (default) is below one entry at k = 1, and
  # density_a1 = 0.05 (default) at n <= 4
  set.seed(1)
  s <- with_time_limit(simulate_varx(n = 10, k = 1, p = 1, nobs = 50))
  expect_equal(dim(s$series), c(50, 10))
  set.seed(2)
  s <- with_time_limit(simulate_varx(n = 4, k = 3, p = 1, nobs = 50))
  expect_equal(dim(s$series), c(50, 4))
  expect_error(
    with_time_limit(simulate_varx(n = 10, k = 3, p = 1, nobs = 50,
                                  density_a2 = 0)),
    "density_a2"
  )
})

# C4: the argument named `sparsity` set the proportion of non-zero entries.
reset_sparsity_notice <- function() {
  env <- sparsevar:::sparsity_renamed
  rm(list = ls(env), envir = env)
}

test_that("C4: `sparsity` still works, gives the same draw, and warns once", {
  reset_sparsity_notice()
  set.seed(4)
  expect_warning(old <- simulate_var(n = 6, p = 1, nobs = 80, sparsity = 0.2),
                 class = "deprecatedWarning")
  set.seed(4)
  new <- simulate_var(n = 6, p = 1, nobs = 80, density = 0.2)
  expect_identical(old$A, new$A)
  expect_identical(old$series, new$series)
  # once per session
  expect_no_warning(simulate_var(n = 6, p = 1, nobs = 80, sparsity = 0.2))
  # positional calls are unaffected: density took sparsity's place
  set.seed(4)
  pos <- simulate_var(6, 1, 80, 0.5, 0.2)
  expect_identical(pos$A, new$A)
})

test_that("C4: each renamed argument has its own alias", {
  reset_sparsity_notice()
  expect_warning(create_sparse_matrix(n = 5, sparsity = 0.2), "`density`")
  expect_warning(
    simulate_varx(n = 5, k = 2, nobs = 60, sparsity_a1 = 0.2),
    "`density_a1`"
  )
  expect_error(simulate_var(n = 5, density = 0.2, sparsity = 0.2),
               "not both")
})
