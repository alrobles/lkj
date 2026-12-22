.validate_d_eta <- function(d, eta) {
  if (!is.numeric(d) || length(d) != 1L || is.na(d) || d != as.integer(d) || d < 1L) {
    stop("d must be >= 1")
  }
  if (!is.numeric(eta) || length(eta) != 1L || !is.finite(eta) || eta <= 0) {
    stop(sprintf("eta must be > 0 (got %s)", as.character(eta)))
  }
  as.integer(d)
}

#' Deterministic mapping from unconstrained reals to a Cholesky factor or correlation matrix
#'
#' Maps a vector of unconstrained real numbers to the lower-triangular Cholesky
#' factor \eqn{L} or the correlation matrix \eqn{R = L L^\top} under the LKJ
#' parameterization (Lewandowski, Kurowicka, & Joe, 2009).
#'
#' @param v Numeric vector of unconstrained real parameters.
#' @param d Positive integer dimension of the target correlation matrix.
#' @param eta Positive numeric LKJ shape parameter (\code{eta = 1} gives uniform).
#' @param method Construction method: \code{"cvine"} (default) or \code{"onion"}.
#' @param output Output matrix: \code{"R"} (default) for correlation matrix or \code{"L"} for Cholesky factor.
#' @param link Link for C-vine partial correlations: \code{"beta"} (default, exact Beta-PIT) or \code{"tanh"} (CPC \code{tanh(v)}).
#'
#' @return A \code{d x d} numeric matrix.
#' @references
#' Lewandowski, D., Kurowicka, D., & Joe, H. (2009). Generating random
#' correlation matrices based on vines and extended onion method.
#' \emph{Journal of Multivariate Analysis}, 100(9), 1989--2001.
#' @examples
#' v <- c(-0.5, 0.3, 1.2, -0.8, 0.1, 0.6)
#' R <- lkj(v, d = 4L, eta = 1, method = "cvine")
#' @export
lkj <- function(v, d, eta = 1,
                method = c("cvine", "onion"),
                output = c("R", "L"),
                link = c("beta", "tanh")) {
  method <- match.arg(method)
  output <- match.arg(output)
  link <- match.arg(link)
  d_int <- .validate_d_eta(d, eta)
  if (!is.numeric(v)) stop("v must be numeric")
  lkj_transform_ffi(
    as.double(v), d_int, as.double(eta),
    onion = (method == "onion"),
    tanh_link = (link == "tanh"),
    want_corr = (output == "R")
  )
}
