#' Canonical inverse of the extended-onion LKJ mapping
#'
#' @param R A \code{d x d} correlation matrix (or Cholesky factor \eqn{L} when \code{input = "L"}).
#' @param eta Positive numeric LKJ shape parameter.
#' @param input Input matrix type: \code{"R"} (default) or \code{"L"}.
#' @return Numeric vector of length \code{d * (d + 1) / 2 - 2} for \code{d >= 2} (or \code{numeric(0)} for \code{d = 1}).
#' @examples
#' R <- rlkj(1L, d = 4L, eta = 1.5, method = "onion")
#' v <- onion_inverse(R, eta = 1.5)
#' @export
onion_inverse <- function(R, eta = 1, input = c("R", "L")) {
  input <- match.arg(input)
  d <- .validate_corr_or_chol(R, eta, input)
  if (d == 1L) return(numeric(0L))
  lkj_onion_inverse_ffi(
    matrix(as.double(R), d, d), d, as.double(eta),
    is_chol = (input == "L")
  )
}
