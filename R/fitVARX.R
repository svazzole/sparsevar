#' @title Multivariate VARX estimation
#'
#' @description A function to estimate a (possibly high-dimensional)
#' multivariate VARX time series using penalized least squares methods,
#' such as ENET, SCAD or MC+.
#'
#' @usage fit_varx(data, p = 1, xt_matrix, m = 1,
#' penalty = "ENET", method = "cv", ...)
#'
#' @param data the data from the time series: variables in columns and
#' observations in rows
#' @param p order of the VAR model
#' @param xt_matrix the exogenous variables
#' @param m order of the exogenous variables
#' @param penalty the penalty function to use. Possible values are
#' \code{"ENET"}, \code{"SCAD"} or \code{"MCP"}
#' @param method possible values are \code{"cv"} or \code{"timeSlice"}
#' @param ... the options for the estimation. Unrecognised option names are an
#' error, not silently ignored. Global options are:
#' \code{threshold}: \code{FALSE} (default), \code{TRUE}, or a single positive
#' number used directly as the cutoff;
#' \code{threshold_type}: \code{"theory"} (default), \code{"soft"} or
#' \code{"hard"};
#' \code{threshold_const}: the constant \code{C} in the \code{"theory"} cutoff
#' (default = 1). See \code{\link{fit_var}} for the formulas and for what
#' thresholding does and does not guarantee;
#' \code{scale}: scale the data (default = FALSE)?
#' \code{nfolds}: the number of folds used for cross validation (default = 10);
#' \code{parallel}: if \code{TRUE} use multicore backend (default = FALSE);
#' \code{ncores}: if \code{parallel} is \code{TRUE}, specify the number of
#' cores to use for parallel evaluation. Options for ENET estimation:
#' \code{alpha}: the value of alpha to use in elastic net (0 is Ridge
#' regression, 1 is LASSO (default)); ignored, with a warning, for SCAD and
#' MCP;
#' \code{type.measure}: the measure to use for error evaluation (\code{"mse"}
#' or \code{"mae"});
#' \code{nlambda}: the number of lambdas to use in the cross validation
#' (default = 100);
#' \code{lambda}: with \code{method = "cv"}, the lambda the coefficients are
#' taken at: \code{"lambda.min"} (default), \code{"lambda.1se"} or a number;
#' ignored, with a warning, for SCAD, MCP and \code{method = "timeSlice"},
#' which always use their own minimum;
#' \code{lambdas_list}: with \code{method = "cv"}, a grid of lambdas for
#' cross validation to search instead of the default path; ignored, with a
#' warning, where \code{lambda} is;
#' \code{leaveOut}: in the time slice validation leave out the last
#' \code{leaveOutLast} observations (default = 15);
#' \code{horizon}: the forecast horizon used to score the time-slice
#' validation. Fixed at 1 in this version; other values are not yet
#' implemented and are rejected.
#'
#' @return An object of class \code{c("varx", "var")} with elements:
#' @return \code{newA} the list (of length \code{p}) of the estimated
#' endogenous coefficient matrices, \code{n x n}
#' @return \code{B} the list (of length \code{m}) of the estimated exogenous
#' coefficient matrices, \code{n x k}
#' @return \code{A} the list of the matrices of the joint
#' \code{(n + k)}-series regression from which \code{newA} and \code{B} are
#' taken. \code{impulse_response()}, \code{companion_var()} and
#' \code{summary()} use \code{newA} and the endogenous block of
#' \code{sigma}, so the exogenous inputs are not treated as shocks.
#' \code{error_bands_irf()} and \code{test_granger()} do not yet support VARX
#' fits and stop.
#' @return \code{fit} the results of the penalized LS estimation
#' @return \code{mse} the mean square error of the cross validation
#' @return \code{time} elapsed time for the estimation
#' @return \code{residuals} the time series of the residuals
#' @return \code{threshold}, \code{threshold_type}, \code{threshold_const}
#' the thresholding actually applied: \code{threshold} is \code{FALSE},
#' \code{TRUE} or the numeric cutoff given. \code{threshold_type} and
#' \code{threshold_const} are \code{NA} where they did not apply: with no
#' threshold, with a numeric cutoff, and, for the constant, with any cutoff
#' other than \code{"theory"}.
#' @return \code{alpha} the elastic-net mixing parameter used; \code{NA} for
#' \code{"SCAD"} and \code{"MCP"}, which do not use it.
#'
#' @export
fit_varx <- function(data, p = 1,
                     xt_matrix, m = 1,
                     penalty = "ENET",
                     method = "cv", ...) {
  opt <- list(...)
  validate_fit_options(opt)
  check_path_options(opt, penalty, method)

  # convert data to matrix
  if (!is.matrix(data)) {
    data <- as.matrix(data)
  }

  # convert data to matrix
  if (!is.matrix(xt_matrix)) {
    xt_matrix <- as.matrix(xt_matrix)
  }

  data_xt <- cbind(data, xt_matrix)

  cnames <- colnames(data)

  px <- max(p, m)

  if (method == "cv") {
    # use CV to find lambda
    opt$method <- "cv"
    out <- cv_var(data_xt, px, penalty, opt)
  } else if (method == "timeSlice") {
    # use timeslice to find lambda
    opt$method <- "timeSlice"
    out <- time_slice_var(data_xt, px, penalty, opt)
  } else {
    # error: unknown method
    stop("Unknown method. Possible values are \"cv\" or \"timeSlice\"")
  }

  nc <- ncol(data)
  nc_x <- ncol(xt_matrix)

  out <- var_to_varx(out, p, m, nc, nc_x)
  out <- name_varx(out, cnames, colnames(xt_matrix))

  # "var" stays second so inherits(x, "var") and the var methods keep working
  class(out) <- c("varx", "var")
  attr(out, "type") <- "fit"
  out
}

# $A is the joint (n + k)-series system, $newA its endogenous block and $B the
# exogenous one, so each gets the names of its own rows and columns. Naming $A
# with the endogenous names alone, as before, failed for any named data.
name_varx <- function(v, endo_names, exo_names) {
  if (is.null(endo_names) && is.null(exo_names)) {
    return(v)
  }
  nc <- nrow(v$newA[[1]])
  nc_x <- ncol(v$B[[1]])
  if (is.null(endo_names)) endo_names <- paste0("y", seq_len(nc))
  if (is.null(exo_names)) exo_names <- paste0("x", seq_len(nc_x))
  all_names <- c(endo_names, exo_names)
  for (k in seq_along(v$A)) {
    dimnames(v$A[[k]]) <- list(all_names, all_names)
  }
  for (k in seq_along(v$newA)) {
    dimnames(v$newA[[k]]) <- list(endo_names, endo_names)
  }
  for (k in seq_along(v$B)) {
    dimnames(v$B[[k]]) <- list(endo_names, exo_names)
  }
  v
}

var_to_varx <- function(v, p, m, nc, nc_x) {
  l <- length(v$A)
  new_a <- list()
  b <- list()
  for (i in 1:l) {
    # drop = FALSE: one series or one input must still give a matrix
    new_a[[i]] <- v$A[[i]][1:nc, 1:nc, drop = FALSE]
    b[[i]] <- v$A[[i]][1:nc, (nc + 1):ncol(v$A[[i]]), drop = FALSE]
  }
  if (p < l) {
    v$newA <- new_a[-((p + 1):l)]
    v$B <- b
  } else if (m < l) {
    v$newA <- new_a
    v$B <- b[-((m + 1):l)]
  } else {
    v$newA <- new_a
    v$B <- b
  }
  v
}
