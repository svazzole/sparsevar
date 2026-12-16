# T3: a fit records the threshold and elastic-net settings it was produced
# with. Before this, a fit returned the same 12 fields whether or not it was
# thresholded, so neither the user nor print/summary could tell which cutoff
# (if any) had been applied. Fields record the *effective* settings: one that
# did not apply is NA, not the unused default.

settings_data <- function(seed = 31) {
  set.seed(seed)
  sparsevar::simulate_var(n = 4, p = 1, nobs = 100, sparsity = 0.3)$series
}

settings_of <- function(f) {
  f[c("threshold", "threshold_type", "threshold_const", "alpha")]
}

test_that("T3: every fit path records the settings when not thresholded", {
  d <- settings_data()
  for (pen in c("ENET", "SCAD", "MCP")) {
    for (meth in c("cv", "timeSlice")) {
      f <- sparsevar::fit_var(d, p = 1, penalty = pen, method = meth)
      tag <- paste(pen, meth, sep = "/")
      expect_identical(f$threshold, FALSE, info = tag)
      expect_identical(f$threshold_type, NA_character_, info = tag)
      expect_identical(f$threshold_const, NA_real_, info = tag)
      # alpha is an elastic-net parameter; SCAD and MCP never read it
      expect_identical(f$alpha, if (pen == "ENET") 1 else NA_real_,
                       info = tag)
    }
  }
})

test_that("T3: the default cutoff is recorded with its constant", {
  d <- settings_data()
  for (pen in c("ENET", "SCAD")) {
    for (meth in c("cv", "timeSlice")) {
      f <- suppressMessages(
        sparsevar::fit_var(d, p = 1, penalty = pen, method = meth,
                           threshold = TRUE)
      )
      expect_identical(settings_of(f)[1:3],
                       list(threshold = TRUE, threshold_type = "theory",
                            threshold_const = 1),
                       info = paste(pen, meth, sep = "/"))
    }
  }
  f <- sparsevar::fit_var(d, p = 1, threshold = TRUE,
                          threshold_type = "theory", threshold_const = 0.75)
  expect_identical(f$threshold_const, 0.75)
})

test_that("T3: legacy and numeric cutoffs record only what applied", {
  d <- settings_data()
  for (type in c("soft", "hard")) {
    f <- sparsevar::fit_var(d, p = 1, threshold = TRUE, threshold_type = type)
    expect_identical(settings_of(f)[1:3],
                     list(threshold = TRUE, threshold_type = type,
                          threshold_const = NA_real_),
                     info = type)
  }
  f <- sparsevar::fit_var(d, p = 1, threshold = 0.05)
  expect_identical(settings_of(f)[1:3],
                   list(threshold = 0.05, threshold_type = NA_character_,
                        threshold_const = NA_real_))
})

test_that("T3: alpha is recorded as used on both ENET paths", {
  d <- settings_data()
  for (meth in c("cv", "timeSlice")) {
    f <- sparsevar::fit_var(d, p = 1, method = meth, alpha = 0.5)
    expect_identical(f$alpha, 0.5, info = meth)
  }
})

test_that("T3c: alpha warns, and changes nothing, on SCAD and MCP", {
  d <- settings_data()
  for (pen in c("SCAD", "MCP")) {
    set.seed(1)
    f0 <- sparsevar::fit_var(d, p = 1, penalty = pen)
    set.seed(1)
    expect_warning(f1 <- sparsevar::fit_var(d, p = 1, penalty = pen,
                                            alpha = 0.5),
                   "applies only to penalty = \"ENET\"", info = pen)
    expect_identical(f1$A, f0$A, info = pen)
    expect_identical(f1$alpha, NA_real_, info = pen)
  }
  # ENET reads it, so no warning
  expect_no_warning(sparsevar::fit_var(d, p = 1, alpha = 0.5))
  x <- matrix(rnorm(nrow(d)), ncol = 1)
  expect_warning(sparsevar::fit_varx(d, p = 1, xt_matrix = x, m = 1,
                                     penalty = "SCAD", alpha = 0.5),
                 "applies only to penalty")
})

test_that("T3: fit_varx() and fit_vecm() carry the settings through", {
  set.seed(32)
  d <- settings_data()
  x <- matrix(stats::rnorm(nrow(d)), ncol = 1)
  fx <- sparsevar::fit_varx(d, p = 1, xt_matrix = x, m = 1,
                            threshold = TRUE, threshold_type = "soft")
  expect_identical(settings_of(fx),
                   list(threshold = TRUE, threshold_type = "soft",
                        threshold_const = NA_real_, alpha = 1))

  fv <- sparsevar::fit_vecm(exp(d / 10), p = 1, threshold = 0.05,
                            alpha = 0.5)
  expect_identical(settings_of(fv),
                   list(threshold = 0.05, threshold_type = NA_character_,
                        threshold_const = NA_real_, alpha = 0.5))
})

test_that("T3: print and summary report the threshold and alpha", {
  d <- settings_data()
  line <- function(f, fun = print) {
    out <- capture.output(fun(f))
    out[grepl("^Threshold", out)]
  }

  expect_identical(line(sparsevar::fit_var(d, p = 1)), "Threshold: none")
  f_th <- sparsevar::fit_var(d, p = 1, threshold = TRUE,
                             threshold_type = "theory")
  expect_identical(line(f_th), "Threshold: theory cutoff, C = 1")
  expect_identical(line(sparsevar::fit_var(d, p = 1, threshold = TRUE,
                                           threshold_type = "soft")),
                   "Threshold: soft cutoff (legacy)")
  expect_identical(line(sparsevar::fit_var(d, p = 1, threshold = 0.05)),
                   "Threshold: fixed cutoff 0.05")

  # summary() carries the fields and prints the same line
  s <- summary(f_th)
  expect_identical(s$threshold_type, "theory")
  expect_identical(s$alpha, 1)
  expect_identical(line(s), "Threshold: theory cutoff, C = 1")

  # alpha goes on the penalty line for ENET only
  out <- capture.output(print(f_th))
  expect_true(any(grepl("Penalty: ENET, alpha = 1 (", out, fixed = TRUE)))
  out <- capture.output(print(sparsevar::fit_var(d, p = 1, penalty = "SCAD")))
  expect_false(any(grepl("alpha", out, fixed = TRUE)))
})

test_that("T3: VARX and VECM prints show the threshold line too", {
  set.seed(33)
  d <- settings_data()
  x <- matrix(stats::rnorm(nrow(d)), ncol = 1)
  out <- capture.output(print(sparsevar::fit_varx(d, p = 1, xt_matrix = x,
                                                  m = 1)))
  expect_true("Threshold: none" %in% out)
  out <- capture.output(print(sparsevar::fit_vecm(exp(d / 10), p = 1,
                                                  threshold = 0.05)))
  expect_true("Threshold: fixed cutoff 0.05" %in% out)
})

test_that("T3: objects without the fields still print, with no line", {
  # simulations carry no fit settings, and fits saved by an earlier version
  # do not have the fields at all
  sim <- sparsevar::simulate_var(n = 5, p = 1, nobs = 50)
  out <- capture.output(print(sim))
  expect_false(any(grepl("Threshold|alpha", out)))

  f <- sparsevar::fit_var(settings_data(), p = 1)
  f[c("threshold", "threshold_type", "threshold_const", "alpha")] <- NULL
  out <- capture.output(print(f), print(summary(f)))
  expect_false(any(grepl("Threshold|alpha|NA", out)))
})
