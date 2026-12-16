#' @title Multivariate VAR estimation
#'
#' @description A function to estimate a (possibly high-dimensional)
#' multivariate VAR time series using penalized least squares methods,
#' such as ENET, SCAD or MC+.
#'
#' @usage fit_var(data, p = 1, penalty = "ENET", method = "cv", ...)
#'
#' @param data the data from the time series: variables in columns and
#' observations in rows
#' @param p order of the VAR model
#' @param penalty the penalty function to use. Possible values
#' are \code{"ENET"}, \code{"SCAD"} or \code{"MCP"}
#' @param method possible values are \code{"cv"} or \code{"timeSlice"}
#' @param ... the options for the estimation. Unrecognised option names are an
#' error, not silently ignored. Global options are:
#' \code{threshold}: \code{FALSE} (default, no thresholding), \code{TRUE}
#' (threshold at the cutoff named by \code{threshold_type}), or a single
#' positive number used directly as the cutoff, in which case
#' \code{threshold_type} is ignored;
#' \code{threshold_type}: \code{"theory"} (default), \code{"soft"} or
#' \code{"hard"} -- see Details;
#' \code{threshold_const}: the constant \code{C} in the \code{"theory"} cutoff
#' (default = 1), ignored by the other two;
#' \code{scale}: scale the data (default = FALSE)?
#' \code{nfolds}: the number of folds used for cross validation (default = 10);
#' \code{parallel}: if \code{TRUE} use multicore backend (default = FALSE);
#' \code{ncores}: if \code{parallel} is \code{TRUE}, specify the number
#' of cores to use for parallel evaluation. Options for ENET estimation:
#' \code{alpha}: the value of alpha to use in elastic net
#' (0 is Ridge regression, 1 is LASSO (default)); ignored, with a warning,
#' for SCAD and MCP;
#' \code{type.measure}: the measure to use for error evaluation
#' (\code{"mse"} or \code{"mae"});
#' \code{nlambda}: the number of lambdas to use in the cross
#' validation (default = 100);
#' \code{lambda}: with \code{method = "cv"}, the lambda the coefficients are
#' taken at: \code{"lambda.min"} (default), \code{"lambda.1se"} or a number;
#' ignored, with a warning, for SCAD, MCP and \code{method = "timeSlice"},
#' which always use their own minimum;
#' \code{lambdas_list}: with \code{method = "cv"}, a grid of lambdas for
#' cross validation to search instead of the default path; ignored, with a
#' warning, where \code{lambda} is;
#' \code{leaveOut}: the number of final observations the time-slice
#' validation holds out, one at a time, to choose lambda (default = 10);
#' \code{return_fit}: if \code{TRUE}, also return the underlying fit
#' (\code{returnFit} is accepted too);
#' \code{horizon}: the forecast horizon used to score the time-slice
#' validation. Fixed at 1 in this version; other values are not yet
#' implemented and are rejected.
#'
#' @details
#' \strong{Thresholding.} Penalized estimates shrink coefficients but rarely
#' set enough of them to exactly zero, so a post-hoc cutoff is applied to the
#' estimated transition matrices. \code{threshold_type} selects the
#' \emph{cutoff}; the \emph{rule} is always hard thresholding,
#' \eqn{a \cdot 1(|a| \ge \tau)}. The names \code{"soft"} and \code{"hard"} are
#' therefore a misnomer -- they are two cutoffs under one rule -- and are kept
#' only for backward compatibility.
#'
#' \itemize{
#'   \item \code{"theory"} (default):
#'     \eqn{\tau_{ij} = (\sigma_i / s_j) \, C \sqrt{\log(n^2 p) / (T - p)}},
#'     where \eqn{\sigma_i} is the residual standard deviation of equation
#'     \eqn{i} taken from the un-thresholded fit, \eqn{s_j} is the standard
#'     deviation of series \eqn{j} (shared across all \eqn{p} lags), \eqn{n} is
#'     the number of series, \eqn{T} the number of observations, and \eqn{C} is
#'     \code{threshold_const}. The \eqn{\sigma_i / s_j} factor makes the cutoff
#'     dimensionally coherent, so it is not distorted when series are measured
#'     in different units.
#'   \item \code{"soft"}: \eqn{\tau = 1 / (p n \log(T - p))}.
#'   \item \code{"hard"}: \eqn{\tau = n^{-0.49}}.
#' }
#'
#' Neither legacy cutoff depends on \eqn{T} and \eqn{p} in a way derived from
#' theory -- \code{"hard"} does not depend on \eqn{T} at all -- which is why
#' \code{"theory"} is the default from version 1.1.0.
#'
#' \strong{Choosing \code{threshold_const}.} The default \eqn{C = 1} was
#' calibrated on a simulation grid over penalties, dimensions and sample sizes.
#' The optimum is \strong{flat}: performance is essentially unchanged for
#' \eqn{C} anywhere in \eqn{[0.75, 1.5]}, so 1 should not be read as a sharply
#' identified value. There is a mild dependence on the penalty -- SCAD and MCP
#' fits do slightly better at lower \eqn{C} (around 0.5 and 0.75 respectively)
#' -- so users fitting those penalties who care about the last fraction of
#' accuracy have a reason to lower it. A single default is used because
#' lowering it globally would cost the default ENET penalty more than it gains
#' the others.
#'
#' \strong{What thresholding does and does not do.} The cutoff \strong{controls
#' over-selection}: it removes spurious non-zero entries. It does \strong{not}
#' recover the true support. The supporting theory bounds false positives only,
#' under no minimum-signal (beta-min) condition, so there is no guarantee about
#' false negatives -- and in practice the thresholded estimator tends to
#' \emph{under}-select, discarding some genuinely non-zero coefficients along
#' with the spurious ones.
#'
#' @references
#' Basu, S. and Michailidis, G. (2015). Regularized estimation in sparse
#' high-dimensional time series models. \emph{The Annals of Statistics},
#' 43(4), 1535-1567. Proposition 4.1 states a thresholded estimator for this
#' model class and motivates the rate used here.
#'
#' Zhou, S. (2009). Thresholding procedures for high dimensional variable
#' selection and statistical estimation. \emph{Advances in Neural Information
#' Processing Systems}, 22.
#'
#' Bickel, P. J., Ritov, Y. and Tsybakov, A. B. (2009). Simultaneous analysis
#' of Lasso and Dantzig selector. \emph{The Annals of Statistics}, 37(4),
#' 1705-1732.
#'
#' The \code{"theory"} cutoff follows the noise-level form of the last two
#' references, specialised to the VAR parameter count and with a constant
#' calibrated by simulation; it is not stated verbatim in any of them.
#'
#' @return An object of class \code{"var"} (with attribute \code{type =
#' "fit"}), a list with elements:
#' \describe{
#'   \item{\code{A}}{the list of the \code{p} estimated \code{n x n}
#'     coefficient matrices, on the scale of \code{series}.}
#'   \item{\code{mu}, \code{sd}}{the column means and standard deviations the
#'     data were standardized with; \code{sd} is all ones unless
#'     \code{scale = TRUE}.}
#'   \item{\code{series}}{the standardized data the model was fitted on, all
#'     \code{T} rows, for either \code{method}.}
#'   \item{\code{residuals}}{the \code{T x n} residuals. The first \code{p}
#'     rows are not residuals, as there are no lags for them.}
#'   \item{\code{sigma}}{the shrinkage estimate of the residual covariance.}
#'   \item{\code{lambda}}{the penalty the coefficients were taken at.}
#'   \item{\code{mse}, \code{mse_sd}}{the validation error at that lambda and
#'     its standard deviation; \code{NA} if \code{lambda} was given as a number
#'     that is not on the cross-validation grid.}
#'   \item{\code{penalty}, \code{method}}{as given.}
#'   \item{\code{threshold}, \code{threshold_type}, \code{threshold_const}}{the
#'     thresholding actually applied: \code{threshold} is \code{FALSE},
#'     \code{TRUE} or the numeric cutoff given. \code{threshold_type} and
#'     \code{threshold_const} are \code{NA} where they did not apply: with no
#'     threshold, with a numeric cutoff, and, for the constant, with any
#'     cutoff other than \code{"theory"}.}
#'   \item{\code{alpha}}{the elastic-net mixing parameter used; \code{NA} for
#'     \code{"SCAD"} and \code{"MCP"}, which do not use it.}
#'   \item{\code{time}}{the elapsed time of the estimation.}
#'   \item{\code{fit}}{the underlying \pkg{glmnet} or \pkg{ncvreg} fit, only
#'     with \code{return_fit = TRUE}.}
#' }
#'
#' @examples
#' set.seed(1)
#' sim <- simulate_var(n = 5, p = 1, nobs = 150, density = 0.2)
#' fit <- fit_var(sim$series, p = 1, penalty = "ENET", method = "cv")
#' fit
#'
#' # post-hoc thresholding, with the per-coefficient "theory" cutoff
#' fit_thr <- fit_var(sim$series, p = 1, threshold = TRUE,
#'                    threshold_type = "theory")
#' # how much of the true structure was recovered
#' true_positive_rate(sim$A[[1]], fit_thr$A[[1]])
#' true_negative_rate(sim$A[[1]], fit_thr$A[[1]])
#' @export
fit_var <- function(data, p = 1, penalty = "ENET", method = "cv", ...) {

  checkmate::assert_choice(penalty, c("ENET", "SCAD", "MCP"))
  checkmate::assert_count(p, positive = TRUE)
  checkmate::assert_choice(method, c("cv", "timeSlice"))

  opt <- list(...)
  validate_fit_options(opt)
  check_path_options(opt, penalty, method)

  # convert data to matrix
  if (!is.matrix(data)) {
    data <- as.matrix(data)
  }
  cnames <- colnames(data)

  opt$method <- method
  if (method == "cv") {
    # use CV to find lambda
    out <- cv_var(data, p, penalty, opt)
  } else {
    # use timeslice to find lambda
    out <- time_slice_var(data, p, penalty, opt)
  }

  # Add the names of the variables to the matrices
  if (!is.null(cnames)) {
    for (k in seq_along(out$A)) {
      colnames(out$A[[k]]) <- cnames
      rownames(out$A[[k]]) <- cnames
    }
  }

  out
}

cv_var <- function(data, p, penalty = "ENET", opt = NULL) {
  nc <- ncol(data)

  thr <- resolve_threshold(opt)

  return_fit <- want_fit_object(opt)

  # transform the dataset
  tr_dt <- transform_data(data, p, opt)

  if (penalty == "ENET") {
    # fit the ENET model
    t <- Sys.time()
    fit <- cv_var_enet(tr_dt$X, tr_dt$y, nvar = nc, opt)
    elapsed <- Sys.time() - t

    # [[ ]], not $: opt$lambda partially matched lambdas_list when that was
    # given alone, so the coefficients came from lambdas_list[1] while
    # $lambda reported the CV minimum (C6).
    lam <- resolve_cv_lambda(fit, opt[["lambda"]])

    # extract the coefficients and reshape the matrix
    a_vector <- stats::coef(fit, s = lam$value)
    a <- matrix(
      a_vector[2:length(a_vector)],
      nrow = nc,
      ncol = nc * p,
      byrow = TRUE
    )

    lambda_used <- lam$value
    mse <- lam$mse
    mse_sd <- lam$mse_sd
  } else if (penalty == "SCAD") {
    # convert from sparse matrix to std matrix (SCAD does not work with sparse
    # matrices)
    tr_dt$X <- as.matrix(tr_dt$X)

    # fit the SCAD model
    t <- Sys.time()
    fit <- cv_var_scad(tr_dt$X, tr_dt$y, opt)
    elapsed <- Sys.time() - t

    # extract the coefficients and reshape the matrix
    a_vector <- stats::coef(fit, s = "lambda.min")
    a <- matrix(
      a_vector[2:length(a_vector)],
      nrow = nc,
      ncol = nc * p,
      byrow = TRUE
    )
    lambda_used <- fit$lambda.min
    mse <- fit$cve[fit$min]
    mse_sd <- fit$cvse[fit$min]
  } else if (penalty == "MCP") {
    # convert from sparse matrix to std matrix (MCP does not work with sparse
    # matrices)
    tr_dt$X <- as.matrix(tr_dt$X)

    # fit the MCP model
    t <- Sys.time()
    fit <- cv_var_mcp(tr_dt$X, tr_dt$y, opt)
    elapsed <- Sys.time() - t

    # extract the coefficients and reshape the matrix
    a_vector <- stats::coef(fit, s = "lambda.min")
    a <- matrix(
      a_vector[2:length(a_vector)],
      nrow = nc,
      ncol = nc * p,
      byrow = TRUE
    )
    lambda_used <- fit$lambda.min
    mse <- fit$cve[fit$min]
    mse_sd <- fit$cvse[fit$min]
  } else {
    # Unknown penalty error
    stop("Unknown penalty. Available penalties are: ENET, SCAD, MCP.")
  }

  # Set to zero all the entries smaller than the cutoff. "theory" needs the
  # un-thresholded residuals, so this must happen before split_matrix().
  a <- threshold_coefficients(a, tr_dt$series, nc, p, thr)

  # Get back the list of VAR matrices (of length p)
  a <- split_matrix(a, p)

  # Now that we have the matrices compute the residuals
  res <- compute_residuals(tr_dt$series, a)

  # Create the output
  output <- list()
  output$mu <- tr_dt$mu
  output$sd <- tr_dt$sd
  output$A <- a

  # Do you want the fit?
  if (return_fit) {
    output$fit <- fit
  }

  # the lambda the coefficients were taken at, not necessarily the CV minimum
  output$lambda <- lambda_used

  output$mse <- mse
  output$mse_sd <- mse_sd
  output$time <- elapsed
  output$series <- tr_dt$series
  output$residuals <- res

  # Variance/Covariance estimation
  output$sigma <- estimate_covariance(res)

  output$penalty <- penalty
  output$method <- "cv"
  output <- record_fit_settings(output, thr, penalty, opt)
  attr(output, "class") <- "var"
  attr(output, "type") <- "fit"
  output
}

cv_var_enet <- function(x, y, nvar, opt) {
  a <- opt_value(opt, "alpha", 1)
  nl <- opt_value(opt, "nlambda", 100)
  tm <- opt_value(opt, "type.measure", "mse")
  nf <- opt_value(opt, "nfolds", 10)
  parall <- opt_value(opt, "parallel", FALSE)
  ncores <- opt_value(opt, "ncores", 1)

  # Vector of lambdas to work on
  lambdas_list <- c(0)
  if (!is.null(opt$lambdas_list)) {
    lambdas_list <- opt$lambdas_list
  }

  # Assign ids to the CV-folds (useful for replication of results)
  folds_ids <- numeric(0)
  if (!is.null(opt$folds_ids)) {
    nr <- nrow(x)
    folds_ids <- rep(sort(rep(seq(nf), length.out = nr / nvar)), nvar)
  }

  if (parall) {
    if (ncores < 1) {
      stop("The number of cores must be > 1")
    } else {
      cl <- doParallel::registerDoParallel(cores = ncores)
    }
  }
  if (length(folds_ids) == 0) {
    if (length(lambdas_list) < 2) {
      cvfit <- glmnet::cv.glmnet(
        x,
        y,
        alpha = a,
        nlambda = nl,
        type.measure = tm,
        nfolds = nf,
        parallel = parall,
        standardize = FALSE
      )
    } else {
      cvfit <- glmnet::cv.glmnet(
        x,
        y,
        alpha = a,
        lambda = lambdas_list,
        type.measure = tm,
        nfolds = nf,
        parallel = parall,
        standardize = FALSE
      )
    }
  } else {
    if (length(lambdas_list) < 2) {
      cvfit <- glmnet::cv.glmnet(
        x,
        y,
        alpha = a,
        nlambda = nl,
        type.measure = tm,
        foldid = folds_ids,
        parallel = parall,
        standardize = FALSE
      )
    } else {
      cvfit <- glmnet::cv.glmnet(
        x,
        y,
        alpha = a,
        lambda = lambdas_list,
        type.measure = tm,
        foldid = folds_ids,
        parallel = parall,
        standardize = FALSE
      )
    }
  }
  if (parall) {
    parallel::stopCluster(cl)
  }

  cvfit
}

cv_var_scad <- function(x, y, opt) {
  e <- opt_value(opt, "eps", 0.01)
  nf <- opt_value(opt, "nfolds", 10)
  parall <- opt_value(opt, "parallel", FALSE)
  ncores <- opt_value(opt, "ncores", 1)

  if (parall) {
    if (ncores < 1) {
      stop("The number of cores must be > 1")
    } else {
      cl <- parallel::makeCluster(ncores)
      cvfit <- ncvreg::cv.ncvreg(
        x,
        y,
        nfolds = nf,
        penalty = "SCAD",
        eps = e,
        cluster = cl
      )
      parallel::stopCluster(cl)
    }
  } else {
    cvfit <- ncvreg::cv.ncvreg(x, y, nfolds = nf, penalty = "SCAD", eps = e)
  }
  cvfit
}

cv_var_mcp <- function(x, y, opt) {
  e <- opt_value(opt, "eps", 0.01)
  nf <- opt_value(opt, "nfolds", 10)
  parall <- opt_value(opt, "parallel", FALSE)
  ncores <- opt_value(opt, "ncores", 1)

  if (parall) {
    if (ncores < 1) {
      stop("The number of cores must be > 1")
    } else {
      cl <- parallel::makeCluster(ncores)
      cvfit <- ncvreg::cv.ncvreg(
        x,
        y,
        nfolds = nf,
        penalty = "MCP",
        eps = e,
        cluster = cl
      )
      parallel::stopCluster(cl)
    }
  } else {
    cvfit <- ncvreg::cv.ncvreg(x, y, nfolds = nf, penalty = "MCP", eps = e)
  }

  cvfit
}
