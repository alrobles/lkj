#' Build Cholesky factor L from unconstrained C-vine parameters
#'
#' @param v Numeric vector of length \code{d * (d - 1) / 2}.
#' @param d Positive integer dimension.
#' @param eta Positive numeric LKJ shape parameter.
#' @param link Link function: \code{"beta"} (default) or \code{"tanh"}.
#' @return A \code{d x d} lower-triangular Cholesky factor \eqn{L}.
#' @examples
#' L <- cvine_cholesky(c(-0.5, 0.3, 1.2), d = 3L, eta = 1)
#' @export
cvine_cholesky <- function(v, d, eta = 1, link = c("beta", "tanh")) {
  link <- match.arg(link)
  d_int <- .validate_d_eta(d, eta)
  if (!is.numeric(v)) stop("v must be numeric")
  m_needed <- (d_int * (d_int - 1L)) %/% 2L
  if (length(v) != m_needed) {
    stop(sprintf("v must have length %d for d=%d (got %d).", m_needed, d_int, length(v)))
  }
  lkj_transform_ffi(
    as.double(v), d_int, as.double(eta),
    onion = FALSE, tanh_link = (link == "tanh"), want_corr = FALSE
  )
}

cvine_cholesky_cpp <- function(v, d, eta = 1.0) {
  cvine_cholesky(v, d, eta = eta, link = "beta")
}
