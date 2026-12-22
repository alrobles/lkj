.validate_corr_or_chol <- function(R, eta, input) {
  if (!is.matrix(R)) stop("R must be a matrix")
  if (nrow(R) != ncol(R)) stop("R must be square")
  if (!is.numeric(R)) stop("R must be numeric")
  if (!is.numeric(eta) || length(eta) != 1L || !is.finite(eta) || eta <= 0) {
    stop("eta must be > 0")
  }
  d <- nrow(R)
  if (input == "R") {
    if (!isTRUE(all.equal(diag(R), rep(1.0, d), tolerance = 1e-8))) {
      stop("R must have unit diagonal (it must be a correlation matrix).")
    }
    if (!isTRUE(all.equal(R, t(R), tolerance = 1e-8))) {
      stop("R must be symmetric.")
    }
    is_pd <- tryCatch({ chol(R); TRUE }, error = function(e) FALSE)
    if (!is_pd) {
      stop("R must be positive definite (Cholesky factorization failed).")
    }
  }
  d
}

#' Inverse of the C-vine LKJ mapping
#'
#' @param R A \code{d x d} correlation matrix (or Cholesky factor \eqn{L} when \code{input = "L"}).
#' @param eta Positive numeric LKJ shape parameter.
#' @param link Link function: \code{"beta"} (default) or \code{"tanh"}.
#' @param input Input matrix type: \code{"R"} (default) or \code{"L"}.
#' @return Numeric vector of length \code{d * (d - 1) / 2}.
#' @examples
#' v <- c(-0.5, 0.3, 1.2)
#' R <- lkj(v, d = 3L, eta = 1)
#' v_back <- cvine_inverse(R, eta = 1)
#' @export
cvine_inverse <- function(R, eta = 1, link = c("beta", "tanh"), input = c("R", "L")) {
  link <- match.arg(link)
  input <- match.arg(input)
  d <- .validate_corr_or_chol(R, eta, input)
  if (d == 1L) return(numeric(0L))
  lkj_cvine_inverse_ffi(
    matrix(as.double(R), d, d), d, as.double(eta),
    tanh_link = (link == "tanh"), is_chol = (input == "L")
  )
}

cvine_inverse_cpp <- function(R, d, eta = 1.0) {
  cvine_inverse(R, eta = eta, link = "beta", input = "R")
}
