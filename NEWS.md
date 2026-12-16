# sparsevar 1.1.0 (in development)

## Breaking changes

- `fit_var()`, `fit_varx()`, `error_bands_irf()` and `jackknife()` now reject
  unrecognised names passed through `...`, suggesting the nearest known option.
  Previously any misspelled option was silently ignored, so
  `fit_var(d, p = 1, thersholdd_type = "hard")` ran and quietly returned the
  default answer. Code that passes an option this package does not recognise
  will now fail loudly; that code was already not doing what it looked like.
- The legacy `thresholdType` spelling is no longer accepted anywhere. It has
  had no effect in `fit_var()` since version 1.0.0 and was never documented in
  any release; it is now an error suggesting `threshold_type`.
- `horizon` is rejected unless it is 1. It has been documented since 0.0.7 but
  never read — the time-slice loop only ever looked one step ahead.
- `threshold_type` now defaults to `"theory"` instead of `"soft"`. This changes
  results for anyone setting `threshold = TRUE` without naming a type: `"soft"`
  is close to a no-op, evaluating to 0.0018 at the largest setting in the
  package benchmark. A note naming the new default is shown once per session
  when the default is used; it will be removed in 1.2.0. Set
  `threshold_type = "soft"` for the previous behaviour.

- `simulate_var()`, `simulate_varx()`, `create_sparse_matrix()` and
  `decompose_pi()` now reject unrecognised names in `...`, as `fit_var()`
  already does, suggesting the nearest option or argument. A misspelled
  argument used to be silently discarded: `simulate_var(N = 4)` simulated the
  default 100 series. `decompose_pi()` reads no options at all, so anything
  passed through its `...` is an error.
- The standard deviation of the validation error is `mse_sd` on every fit.
  Time-slice fits (`method = "timeSlice"`) and `fit_vecm()` called it
  `mseSD`, while cross-validated fits called it `mse_sd`. Code reading
  `$mseSD` must now read `$mse_sd`.
- `error_bands_irf(resampling = "bootstrapOLS")` has been removed. It was
  never documented and failed with an error on every call; it now stops at
  once saying it was removed. `resampling` must be `"bootstrap"` or
  `"jackknife"`, and any other value is an error before any refitting is done.
- `error_bands_irf()` (bootstrap and jackknife) now refits with the settings
  the fit was produced with. Previously it thresholded its refits only if the
  threshold options were passed to it again. The default was `FALSE`, so the
  bands of a thresholded fit came from *un-thresholded* refits and described a
  different estimator from the point estimate. Unset threshold options now
  default to the ones recorded on the fit, and an option passed explicitly
  still wins. Objects that record no settings (simulations, fits made before
  1.1.0) keep the old default of no thresholding. Pass `threshold = FALSE` for
  the previous behaviour on a thresholded fit.

## Deprecated

- The argument `sparsity` of `simulate_var()` and `create_sparse_matrix()` is
  renamed `density`, and `simulate_varx()`'s `sparsity_a1`, `sparsity_a2` and
  `sparsity_a3` are renamed `density_a1`, `density_a2` and `density_a3`. They
  have always set the proportion of *non-zero* entries, so `sparsity = 0.8`
  meant a dense matrix. The old names still work, with identical results,
  and warn once per session; giving both an old and a new name is an error.
  Positional calls are unaffected.

- Fourteen exports that are not part of the package's interface are
  deprecated and will become internal in 1.2.0. Calling one from outside the
  package now warns; the package's own calls do not.
  - Matrix-norm helpers nothing in the package's documented workflow uses:
    `l1norm()`, `l2norm()`, `l_infty_norm()`, `max_norm()`,
    `spectral_norm()`, `spectral_radius()`.
  - The low-level fitters that `fit_var()` wraps at a fixed lambda:
    `var_enet()`, `var_scad()`, `var_mcp()`. Use `fit_var()`.
  - Internal plumbing: `transform_data()`, `bootstrapped_var()`,
    `check_impulse_zero()`, `check_is_var()` (use `inherits(x, "var")`) and
    `multiplot()`.

  `frob_norm()`, `accuracy()`, `true_positive_rate()` and
  `true_negative_rate()` stay exported: they are how simulation studies score
  a recovered structure. `companion_var()` stays exported for stability
  checks.

## New features

- `threshold_type = "theory"`, a per-coefficient cutoff
  `tau_ij = (sigma_i / s_j) * C * sqrt(log(n^2 p) / (T - p))`, where `sigma_i`
  is the residual standard deviation of equation `i` from the un-thresholded
  fit and `s_j` the standard deviation of series `j`. Unlike the two legacy
  cutoffs it is derived from the estimation theory and carries the units of
  the coefficients, so it is not distorted when series are measured on
  different scales. It is now the default.
- `threshold_const`, the constant `C` above, default 1. Calibrated by
  simulation; the optimum is flat over roughly [0.75, 1.5]. Applies only to
  `threshold_type = "theory"`, and warns if given with another type.
- `threshold` accepts a positive number as an explicit cutoff, in addition to
  `TRUE` and `FALSE`.
- Fitted objects now record the settings they were produced with:
  `threshold` (`FALSE`, `TRUE`, or the numeric cutoff), `threshold_type`,
  `threshold_const` and the elastic-net `alpha`. A field that did not apply is
  `NA`. For example, `threshold_const` is `NA` unless the `"theory"` cutoff was
  used, and `alpha` is `NA` for SCAD and MCP, which ignore it. Previously a
  thresholded and an un-thresholded fit had identical fields, so there was no
  way to tell from a fit whether, or by which cutoff, it had been thresholded.
  `print()` and `summary()` now report a `Threshold:` line and, for ENET, the
  `alpha` used. `fit_varx()` and `fit_vecm()` carry the same fields.
- `?fit_var` now documents all three cutoffs with their formulas, states that
  the rule applied is always hard thresholding, and states that thresholding
  controls over-selection rather than recovering the true support.

## Bug fixes

- `compute_forecasts()` was wrong for every VAR of order `p > 1`. It recycled
  the last `p` observations across `num_steps` columns, so the lags were
  matched to the wrong observations (which one depended on the parity of
  `num_steps`), and it advanced the forecast state once per lag instead of
  once per step. A one-step forecast from a VAR(2) failed with an error;
  longer horizons were silently off, by 0.22 to 0.54 on a 4-series example.
  VAR(1) forecasts were correct and are unchanged. Forecasts now follow the
  VAR recursion exactly, and `num_steps` must be a positive integer.
- `fit_var(..., return_fit = TRUE)` returned no fit object with
  `method = "timeSlice"`, and `returnFit = TRUE` returned none with
  `method = "cv"`: each path read only one of the two spellings. Both are now
  accepted on both paths.
- `plot_var()` called with no model now says so, instead of failing with
  "subscript out of bounds".
- `simulate_varx()` now checks `covariance` before drawing the coefficient
  matrices rather than after, and rejects a negative `SNR` as
  `simulate_var()` does, not only zero.
- The help pages for `print()`, `summary()` and their methods rendered their
  Markdown literally (backticks, `[fit_var()]`); they are now formatted.
  `?fit_var` and `?fit_varx` document every element of the returned object,
  and `leaveOut`'s default, which is 10 and not 15 as documented. The
  `?simulate_varx` page listed `"toeplitz"`, which the code rejects. The
  package help page listed functions renamed in 1.0.0.
- Twenty exported functions gained runnable examples, among them
  `fit_var()`, `fit_varx()`, `fit_vecm()`, `impulse_response()`,
  `error_bands_irf()`, `test_granger()` and `compute_forecasts()`.

- `threshold` given a number was silently swallowed: `threshold = 0.05`
  returned bit-for-bit the `"soft"` answer rather than thresholding at 0.05,
  because any non-zero number tested as `TRUE` and the value was then dropped.
  Numeric cutoffs are now honoured, and `threshold = 0`, a negative number, a
  vector, or a non-numeric value are errors instead of being silently coerced.
- The `"soft"` cutoff now uses the number of design rows, `T - p`, where it
  previously used `T`. This shifts it slightly: at `T = 100`, by about 0.2% at
  `p = 1` and 1.1% at `p = 5`. `"theory"` uses `T - p` from the start. `"hard"`,
  `n^(-0.49)`, does not depend on `T` and is unchanged.

- `fit_var(..., scale = TRUE)` returned forecasts on the standardized scale
  while adding back the raw-scale column means, so they were wrong by a factor
  of each column's standard deviation. `transform_data()` now records the
  column standard deviations as `sd`, fitted objects carry them, and
  `compute_forecasts()` inverts the standardization before restoring the means.
- `test_granger()` now stops when given error bands computed with a resampling
  scheme other than `"bootstrap"`. Jackknife perturbations are much smaller
  than sampling variability, so the studentized statistic was inflated and the
  test over-rejected.
- VARX fits were silently wrong downstream. `fit_varx()` returned class
  `"var"`, so `impulse_response()`, `companion_var()` and `summary()` read
  `$A`, which for a VARX is the joint regression over the endogenous series
  *and* the exogenous inputs: each input was treated as one more endogenous
  shock, and a fit with 4 series and 1 input returned 5 x 5 impulse responses.
  `fit_varx()` now returns class `c("varx", "var")`, and those three functions
  use the endogenous block `$newA` and the endogenous block of `$sigma`.
  `error_bands_irf()` and `test_granger()` now stop on a VARX fit instead of
  resampling the joint system; they are not yet supported for VARX.
- `fit_varx()` failed on any data with column names ("length of 'dimnames'
  [2] not equal to array extent"). `$newA`, `$B` and `$A` now each carry the
  names of their own rows and columns; unnamed inputs are called `x1`, `x2`,
  and so on.
- `fit_varx()` with a single exogenous input returned each `$B[[i]]` as a bare
  vector rather than an `n x 1` matrix.
- `print()` on a `simulate_varx()` result showed `Sparse VARX(0)` and `NULL`
  dimensions. It now reports the simulated blocks.
- `fit_var(..., lambdas_list = )` took its coefficients at the *first* value
  of the grid rather than at the lambda cross-validation selected, while
  reporting the selected one in `$lambda`. The option `lambda` was read as
  `opt$lambda`, which partially matched `lambdas_list`. With the grid
  `c(0.1, 0.05, 0.01)` on a 5-series example, CV selected 0.01 but the fit
  had the 3 non-zeros of 0.1 instead of 14. Coefficients are now taken at the
  selected lambda.
- `fit_var(..., lambda = "lambda.1se")` took coefficients at the 1-SE lambda
  but reported the CV minimum in `$lambda`, and `$mse` and `$mse_sd` at the
  minimum too. All three now describe the lambda actually used. A numeric
  `lambda` that is not on the CV grid gets `NA` for `$mse` and `$mse_sd`.
  `lambda` must now be `"lambda.min"`, `"lambda.1se"` or a non-negative
  number. It is now documented, together with `lambdas_list`.
- `fit_var()` and `fit_varx()` accepted options that the chosen path never
  reads, and silently ignored them. They now warn: `alpha` with SCAD or MCP,
  which always call `ncvreg` with `alpha = 1`; and `lambda` or `lambdas_list`
  with SCAD, MCP or `method = "timeSlice"`, which build their own grid and take
  its minimum. Results are unchanged.
- Time-slice fits (`method = "timeSlice"`) now report everything on the full
  sample the model is fitted on. Before, `$series`, `$residuals` and `$sigma`
  came from the training window, which stops `leaveOut` observations short,
  and `$mu` from a window shorter still, because the last `leaveOut` rows were
  dropped twice. As a result `compute_forecasts()` on a time-slice fit
  started from observation `T - leaveOut` rather than the last one, and
  forecast periods that had already been observed. On a 5-series example
  with `leaveOut = 10` the one-step forecast was off by up to 1.8. The
  `"theory"` threshold also took `sigma_i` and `s_j` from the shorter
  window. Fits are now centred on the full-sample mean, as cv fits always
  were. This shifts time-slice coefficients slightly: by at most 0.001 on 12
  simulated fits, with no change of support. Bootstrap refits of a
  time-slice fit are centred the same way.
- `fit_vecm(method = "cv")$mseSD` was always `NULL`: `fit_vecm()` read the
  time-slice spelling of the field. It now carries `mse_sd` on both paths.
- `error_bands_irf(resampling = "jackknife", mode = "slow")` silently ran the
  fast jackknife: `jackknife()` reset `mode` to `"fast"` whatever was passed.
  The slow jackknife, which re-selects lambda on every draw, can now be
  selected. `mode` must be `"fast"` or `"slow"`. Any other value used to run
  the slow bootstrap without a word.
- `?simulate_var` and `?simulate_varx` documented the options `muMat` and
  `sdMat`, but the code reads `mu_mat` and `sd_mat`, so the documented
  spelling did nothing. The documentation now gives `mu_mat`, `sd_mat`, `SNR`
  and, for `simulate_var()`, `fixedMat`; `muMat` is now an error suggesting
  `mu_mat`.
- `transform_data()`, which is exported, failed when called without a
  `method` option, and read `methodCov` in its place if that was given.
- `method = "timeSlice"` selected its penalty parameter by scoring candidate
  coefficients, which are fitted on centered data, against the raw uncentered
  held-out observation. The validation error was therefore dominated by the
  series' means and the selected lambda depended on where the data happened to
  sit: adding a constant to each column of a simulated series moved lambda from
  0.00055 to 0.16, and the fitted coefficients by 0.54 in absolute value. The
  held-out observation is now put on the same scale as the fit. Results are
  unchanged for series that are already centered, and change for any series
  with a non-zero mean — which is most real data.
- SCAD and MCP fits with `method = "timeSlice"` computed their residuals from
  the raw, uncentered series rather than the centered series the coefficients
  were fitted on, inflating the residual standard deviation by about 60% on a
  pure location shift. They also returned `T` rows of residuals against a
  `$series` of `T - leaveOut` rows. Both now match the ENET time-slice path,
  which was already correct: residuals are computed on `$series` and have the
  same number of rows. `$sigma`, which is estimated from these residuals, was
  affected too.
- SCAD and MCP fits with `method = "timeSlice"` refitted at a single lambda,
  which `ncvreg` warns risks converging to an inferior local optimum. The final
  refit now runs along the full decreasing lambda path and selects the chosen
  value from it.
- Class checks use `inherits()` instead of comparing `attr(x, "class")` to a
  string, which errored on objects carrying more than one class.
- Removed a dead `center` override in `fit_vecm()` that never reached
  `fit_var()`. Behaviour is unchanged: the data was, and still is, centered.
- `fit_var(method = "timeSlice", penalty = "ENET")` ignored `alpha` and always
  fitted the lasso. `alpha` set the candidate lambda grid, but every fit,
  including the final one, went through an internal helper that never passed
  it to `glmnet`. The same helper made every ENET refit in `error_bands_irf()`
  a lasso fit, whatever `alpha` the fit used; those refits now use the fit's
  `alpha`. Results with the default `alpha = 1` are unchanged.
- `threshold_const` or `threshold_type` given *without* `threshold` were
  misread as the cutoff itself, because `opt$threshold` partially matched
  them. `fit_var(d, threshold_const = 0.75)` thresholded at a fixed 0.75, with
  a warning about a numeric cutoff the user never gave, and
  `fit_var(d, threshold_type = "soft")` was an error. Both now leave the fit
  un-thresholded, as `threshold = FALSE` (the default) intends.
- The slow-mode refits in `error_bands_irf()` warned on every draw that
  `threshold_const` was ignored when the cutoff was `"soft"` or `"hard"`. The
  constant is now passed on only for `"theory"`.
- `simulate_var()` and `simulate_varx()` hung forever whenever a density gave
  fewer than one non-zero entry, i.e. `floor(sparsity * n^2) == 0`. With the
  default `sparsity = 0.05` that is every `simulate_var(n = 1)` to `n = 4`,
  and `simulate_varx()` with its defaults hung at `k = 1`. The generator
  returned the all-zero matrix, and the stationarity loop, which redraws until
  the spectral radius is non-zero, could never succeed. This was present in
  1.0.0. A density too small for its matrix now gives one non-zero entry, so
  these calls simulate, and every input that worked before draws exactly the
  same matrices and series. A density of 0 is an error, and so is one
  outside `[0, 1]`. `create_sparse_matrix()` no longer returns an all-zero
  matrix. `simulate_var(n = 1)` also returns its series as a one-column
  matrix rather than a vector.

# sparsevar 1.0.0

- Linted code: snake case for functions and variables
- Removed optional picasso dependency; SCAD estimation uses ncvreg only
- Minor bug fixing

# sparsevar 0.1.0

- Fix bug in plotIRF
- Linted code
- Fixed knitr/markdown/rmarkdown problems as in https://github.com/yihui/knitr/issues/1864

# sparsevar 0.0.11

- Added CV on a predefined list of lambdas (thanks to PierrickPiette) 

# sparsevar 0.0.10

- Added plotVECM function
- Removed plotComparisonVAR (substituted by plotVAR)
- Added the option to generate VARs with given matrices
- Fixed AIC
- Fixed problems with error bands options
- Added tests
- Added the function computeForecasts

# sparsevar 0.0.9

- Fast SCAD estimation for timeSlice SCAD
- Added function to compute VAR forecasts
- Added information criteria (AIC, Schwartz and Hannan-Quinn)
- Fixed mean estimation for timeSlice

# sparsevar 0.0.7

- Major code rewriting
- Remove dependencies from MTS and caret
- Added impulse response error bands (using bootstrap)
- Added plot functions for IRF
- New timeSlice estimation
- Removed repeated cross validation

# sparsevar 0.0.6

- Added impulse response function for VAR processes

# sparsevar 0.0.5

- Added timeSlice estimation
- Fixed normalization constant in creating sparse var matrix
- Fixed parallel backend in Windows 

# sparsevar 0.0.4

- Added as output the residuals of the estimation (for estimateVAR)
- Fixed parallel background in LASSO estimation
- Now repeatedCV returns MSE
