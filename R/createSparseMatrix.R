#' @title Create Sparse Matrix
#'
#' @description Creates a sparse square matrix with a given density of
#' non-zero entries and a given distribution for them.
#'
#' @param n the dimension of the square matrix
#' @param density the proportion of non-zero entries, in \code{(0, 1]}: the
#' matrix has \code{max(1, floor(density * n^2))} of them, so a density too
#' small for an \code{n x n} matrix still gives one non-zero entry.
#' @param method the method used to generate the entries of the matrix.
#' Possible values are \code{"normal"} (default) or \code{"bimodal"}.
#' @param stationary should the spectral radius of the matrix be smaller than 1?
#' Possible values are \code{TRUE} or \code{FALSE}. Default is \code{FALSE}.
#' @param p normalization constant (used for VAR of order greater than 1,
#' default = 1)
#' @param ... other options for the matrix (you can specify the mean
#' \code{mu_mat} and the standard deviation \code{sd_mat}).
#' @param sparsity deprecated alias of \code{density}, which is what it always
#' meant. Warns once per session.
#' @return An nxn sparse matrix.
#' @examples
#' M <- create_sparse_matrix(
#'   n = 30, density = 0.05, method = "normal",
#'   stationary = TRUE
#' )
#' @export
create_sparse_matrix <- function(
  n,
  density,
  method = "normal",
  stationary = FALSE,
  p = 1,
  ...,
  sparsity
) {
  if (!missing(sparsity)) {
    density <- renamed_density(sparsity, !missing(density),
                               "density", "sparsity")
  }
  opt <- list(...)
  validate_options(opt, c("mu_mat", "sd_mat"),
                   names(formals(create_sparse_matrix)))
  mu <- ifelse(!is.null(opt$mu_mat), opt$mu_mat, 0)
  sd <- ifelse(!is.null(opt$sd_mat), opt$sd_mat, 1)
  non_zero_elms <- density_count(density, n)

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
      p <- create_sparse_matrix(n = n, density = 1, method = "bimodal")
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
    # The nominal density, as before, wherever it gives at least one entry,
    # so every matrix that could be drawn before is drawn bit-identically.
    # Below that, the one entry actually drawn: the nominal value would blow
    # the entry up by sqrt(1 / (density * n^2)).
    eff_density <- max(density, 1 / n^2)
    a_mat <- 1 / (k * base::sqrt(p * eff_density * n * sd)) * a_mat
  }
  a_mat
}

# The number of non-zero entries for a density, validated. An all-zero matrix
# is never returned: the simulators' stationarity loops redraw until the
# spectral radius is non-zero, so an empty matrix used to hang them forever
# (C5), and 1.1.0 at first made that an error. A density too small for the
# matrix now rounds up to one entry instead (C4), so small systems simulate
# with the default density. `arg` is the caller's argument name, so
# simulate_varx() can name its block.
density_count <- function(density, n, arg = "density") {
  checkmate::assert_number(density, lower = 0, upper = 1, .var.name = arg)
  if (density == 0) {
    stop("`", arg, "` must be > 0: an all-zero coefficient matrix cannot be ",
         "drawn to a non-zero spectral radius.", call. = FALSE)
  }
  max(1, floor(density * n^2))
}

# C4: `sparsity` set the proportion of *non-zero* entries, so sparsity = 0.8
# meant a dense matrix. It is renamed `density`; the old name still works,
# warns once per session per name, and cannot be combined with the new one.
sparsity_renamed <- new.env(parent = emptyenv())

renamed_density <- function(value, new_given, new, old) {
  if (new_given) {
    stop("Give `", new, "` or its deprecated alias `", old, "`, not both.",
         call. = FALSE)
  }
  if (!isTRUE(sparsity_renamed[[old]])) {
    sparsity_renamed[[old]] <- TRUE
    .Deprecated(msg = paste0(
      "`", old, "` is deprecated; use `", new, "`. It has always set the ",
      "proportion of non-zero entries, which is what `", new, "` names. ",
      "Shown once per session."
    ))
  }
  value
}
