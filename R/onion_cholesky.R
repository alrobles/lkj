#' Build Cholesky factor L from unconstrained extended-onion parameters
#'
#' @param v Numeric vector of length \code{d * (d + 1) / 2 - 2} for \code{d >= 2} (or \code{0} for \code{d = 1}).
#' @param d Positive integer dimension.
#' @param eta Positive numeric LKJ shape parameter.
#' @return A \code{d x d} lower-triangular Cholesky factor \eqn{L}.
#' @examples
#' L <- onion_cholesky(rep(0, 4), d = 3L, eta = 1)
#' @export
onion_cholesky <- function(v, d, eta = 1) {
  d_int <- .validate_d_eta(d, eta)
  if (!is.numeric(v)) stop("v must be numeric")
  m_needed <- if (d_int == 1L) 0L else if (d_int == 2L) 1L else ((d_int * (d_int + 1L)) %/% 2L) - 2L
  if (length(v) != m_needed) {
    stop(sprintf("v must have length %d for d=%d (got %d).", m_needed, d_int, length(v)))
  }
  lkj_transform_ffi(
    as.double(v), d_int, as.double(eta),
    onion = TRUE, tanh_link = FALSE, want_corr = FALSE
  )
}

onion_cholesky_cpp <- function(v, d, eta = 1.0) {
  onion_cholesky(v, d, eta = eta)
}
