#' Generate random correlation matrices or Cholesky factors from the LKJ distribution
#'
#' @param n Positive integer number of matrices to generate.
#' @param d Positive integer dimension of each matrix.
#' @param eta Positive numeric LKJ shape parameter (default \code{1}).
#' @param method Construction method: \code{"cvine"} (default) or \code{"onion"}.
#' @param output Output type: \code{"R"} (default) for correlation matrices or \code{"L"} for Cholesky factors.
#' @param seed Optional integer seed; if \code{NULL}, draws from R's RNG so \code{set.seed()} controls reproducibility.
#'
#' @return If \code{n = 1}, a \code{d x d} matrix; if \code{n > 1}, a \code{c(d, d, n)} array.
#' @examples
#' set.seed(1L)
#' R <- rlkj(1L, d = 3L, eta = 2)
#' arr <- rlkj(4L, d = 3L, eta = 1, method = "onion")
#' @export
rlkj <- function(n, d, eta = 1,
                 method = c("cvine", "onion"),
                 output = c("R", "L"),
                 seed = NULL) {
  method <- match.arg(method)
  output <- match.arg(output)
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n != as.integer(n) || n < 1L) {
    stop("n must be a positive integer")
  }
  d_int <- .validate_d_eta(d, eta)
  n_int <- as.integer(n)
  seeds <- if (is.null(seed)) {
    sample.int(.Machine$integer.max, 2L, replace = TRUE)
  } else {
    c(0L, as.integer(seed)[1L])
  }
  lkj_rlkj_batch_ffi(
    n_int, d_int, as.double(eta),
    onion = (method == "onion"),
    want_corr = (output == "R"),
    seed_hi = seeds[1L],
    seed_lo = seeds[2L]
  )
}
