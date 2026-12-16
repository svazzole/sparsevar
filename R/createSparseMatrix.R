#' @title Create Sparse Matrix
#'
#' @description Creates a sparse square matrix with a given sparsity and
#' distribution.
#'
#' @param n the dimension of the square matrix
#' @param sparsity the density of non zero elements: the matrix has
#' \code{floor(sparsity * n^2)} of them. It must be at least \code{1 / n^2},
#' so that the matrix has at least one non-zero entry.
#' @param method the method used to generate the entries of the matrix.
#' Possible values are \code{"normal"} (default) or \code{"bimodal"}.
#' @param stationary should the spectral radius of the matrix be smaller than 1?
#' Possible values are \code{TRUE} or \code{FALSE}. Default is \code{FALSE}.
#' @param p normalization constant (used for VAR of order greater than 1,
#' default = 1)
#' @param ... other options for the matrix (you can specify the mean
#' \code{mu_mat} and the standard deviation \code{sd_mat}).
#' @return An nxn sparse matrix.
#' @examples
#' M <- create_sparse_matrix(
#'   n = 30, sparsity = 0.05, method = "normal",
#'   stationary = TRUE
#' )
#' @export
create_sparse_matrix <- function(
  n,
  sparsity,
  method = "normal",
  stationary = FALSE,
  p = 1,
  ...
) {
  opt <- list(...)
  validate_options(opt, c("mu_mat", "sd_mat"),
                   names(formals(create_sparse_matrix)))
  mu <- ifelse(!is.null(opt$mu_mat), opt$mu_mat, 0)
  sd <- ifelse(!is.null(opt$sd_mat), opt$sd_mat, 1)
  check_nonempty_density(sparsity, n)
  non_zero_elms <- floor(sparsity * (n^2))

  if (method == "normal") {
    # normal distributed nonzero entries
    non_zero_entries <- stats::rnorm(non_zero_elms, mean = mu, sd = sd)
    entries <- sample(x = 1:(n^2), size = non_zero_elms, replace = FALSE)
    a_tmp <- numeric(length = (n^2))
    a_tmp[entries] <- non_zero_entries
    a_mat <- matrix(a_tmp, nrow = n, ncol = n)
  } else if (method == "bimodal") {
    # bimodal (bi-normal) distributed nonzero entries
    non_zero_entries_left <- stats::rnorm(non_zero_elms, mean = -mu, sd = sd)
    non_zero_entries_right <- stats::rnorm(non_zero_elms, mean = mu, sd = sd)
    non_zero_entries <- sample(
      x = c(
        non_zero_entries_left,
        non_zero_entries_right
      ),
      size = non_zero_elms,
      replace = FALSE
    )
    entries <- sample(x = 1:(n^2), size = non_zero_elms, replace = FALSE)
    a_tmp <- numeric(length = (n^2))
    a_tmp[entries] <- non_zero_entries
    a_mat <- matrix(a_tmp, nrow = n, ncol = n)
  } else if (method == "full") {
    # full matrix: used only for tests
    e <- 0.9^(1:n)
    d <- diag(e)
    p <- matrix(0, n, n)
    while (det(p) == 0) {
      p <- create_sparse_matrix(n = n, sparsity = 1, method = "bimodal")
    }
    a_mat <- solve(p) %*% d %*% p
    stationary <- FALSE
  } else {
    # invalid method
    stop("Unknown method. Possible methods are normal or bimodal.")
  }

  if (stationary == TRUE) {
    # if spectral radius < 1 is needed, return the re-normalized matrix
    k <- 1
    a_mat <- 1 / (k * base::sqrt(p * sparsity * n * sd)) * a_mat
  }
  a_mat
}

# The generator draws floor(sparsity * n^2) non-zero entries. When that is 0 it
# returns the all-zero matrix, and the simulators' stationarity loops, which
# redraw until the spectral radius is non-zero, never terminate. So an empty
# density is an error here, naming the smallest value that yields one entry.
# `arg` is the caller's argument name, so simulate_varx() can name its block.
check_nonempty_density <- function(sparsity, n, arg = "sparsity") {
  checkmate::assert_number(sparsity, lower = 0, upper = 1, .var.name = arg)
  if (floor(sparsity * n^2) < 1) {
    # round 1/n^2 up at the 4th decimal, so the value quoted is itself accepted
    smallest <- ceiling(1e4 / n^2 - 1e-8) / 1e4
    stop(
      "`", arg, "` = ", format(sparsity), " gives floor(", format(sparsity),
      " * ", n, "^2) = 0 non-zero entries for a ", n, " x ", n,
      " matrix. Use `", arg, "` >= ", format(smallest), " (1 / ", n, "^2).",
      call. = FALSE
    )
  }
  invisible(TRUE)
}
