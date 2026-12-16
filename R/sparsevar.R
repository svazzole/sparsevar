#' sparsevar: A package to estimate multivariate time series models
#' (such as VAR and VECM), under the sparsity hypothesis.
#'
#' It performs the estimation of the matrices of the models using penalized
#' least squares methods such as the elastic net (including the LASSO), SCAD
#' and MCP.
#'
#' @section Main functions:
#' Estimation: \code{\link{fit_var}}, \code{\link{fit_varx}},
#' \code{\link{fit_vecm}} and \code{\link{decompose_pi}}.
#' Inference: \code{\link{impulse_response}}, \code{\link{error_bands_irf}}
#' and \code{\link{test_granger}}.
#' Forecasting and model choice: \code{\link{compute_forecasts}} and
#' \code{\link{inform_crit}}.
#' Simulation: \code{\link{simulate_var}}, \code{\link{simulate_varx}} and
#' \code{\link{create_sparse_matrix}}; scoring a recovered structure:
#' \code{\link{accuracy}}, \code{\link{true_positive_rate}},
#' \code{\link{true_negative_rate}} and \code{\link{frob_norm}}.
#' Plots: \code{\link{plot_var}}, \code{\link{plot_vecm}},
#' \code{\link{plot_matrix}}, \code{\link{plot_irf}} and
#' \code{\link{plot_irf_grid}}.
#'
#' @name sparsevar
#'
"_PACKAGE"
