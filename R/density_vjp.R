#' Exact LKJ density or log-density
#'
#' @param R A \code{d x d} correlation matrix (or Cholesky factor \eqn{L} when \code{input = "L"}).
#' @param eta Positive numeric LKJ shape parameter.
#' @param log Logical; if \code{TRUE} (default), return log-density.
#' @param input Input matrix type: \code{"R"} (default) or \code{"L"}.
#' @return Numeric scalar density or log-density.
#' @examples
#' R <- diag(3)
#' dlkj(R, eta = 2, log = TRUE)
#' @export
dlkj <- function(R, eta = 1, log = TRUE, input = c("R", "L")) {
  input <- match.arg(input)
  d <- .validate_corr_or_chol(R, eta, input)
  lkj_dlkj_ffi(matrix(as.double(R), d, d), d, as.double(eta), is_chol = (input == "L"), log_density = isTRUE(log))
}

#' Exact log-abs-Jacobian determinant of the C-vine transformation
#'
#' @param v Numeric vector of unconstrained C-vine parameters.
#' @param d Positive integer dimension.
#' @param eta Positive numeric LKJ shape parameter.
#' @param link Link function: \code{"beta"} (default) or \code{"tanh"}.
#' @param target Target parameterization: \code{"R"} (default, strictly lower triangle of \eqn{R}) or \code{"L"} (Cholesky \eqn{L}).
#' @return Numeric scalar log-abs-Jacobian determinant.
#' @examples
#' cvine_log_jacobian(c(0, 0, 0), d = 3L, eta = 1)
#' @export
cvine_log_jacobian <- function(v, d, eta = 1, link = c("beta", "tanh"), target = c("R", "L")) {
  link <- match.arg(link)
  target <- match.arg(target)
  d_int <- .validate_d_eta(d, eta)
  lkj_cvine_log_jacobian_ffi(
    as.double(v), d_int, as.double(eta),
    tanh_link = (link == "tanh"), target_chol = (target == "L")
  )
}

#' Reverse-mode vector-Jacobian product (VJP) for \code{cvine_cholesky}
#'
#' @param v Numeric vector of unconstrained C-vine parameters.
#' @param d Positive integer dimension.
#' @param l_bar A \code{d x d} sensitivity matrix \eqn{\partial \mathcal{L} / \partial L}.
#' @param eta Positive numeric LKJ shape parameter.
#' @param link Link function: \code{"beta"} (default) or \code{"tanh"}.
#' @return Numeric gradient vector \eqn{\partial \mathcal{L} / \partial v}.
#' @examples
#' v <- c(-0.2, 0.4, 0.1)
#' cvine_vjp(v, d = 3L, l_bar = diag(3), eta = 1)
#' @export
cvine_vjp <- function(v, d, l_bar, eta = 1, link = c("beta", "tanh")) {
  link <- match.arg(link)
  d_int <- .validate_d_eta(d, eta)
  if (!is.matrix(l_bar) || nrow(l_bar) != d_int || ncol(l_bar) != d_int) {
    stop("l_bar must be a d x d matrix")
  }
  lkj_cvine_vjp_ffi(
    as.double(v), d_int, as.double(eta),
    tanh_link = (link == "tanh"), l_bar = matrix(as.double(l_bar), d_int, d_int)
  )
}

#' Reverse-mode vector-Jacobian product (VJP) for \code{onion_cholesky}
#'
#' @param v Numeric vector of unconstrained extended-onion parameters.
#' @param d Positive integer dimension.
#' @param l_bar A \code{d x d} sensitivity matrix \eqn{\partial \mathcal{L} / \partial L}.
#' @param eta Positive numeric LKJ shape parameter.
#' @return Numeric gradient vector \eqn{\partial \mathcal{L} / \partial v}.
#' @examples
#' v <- c(0.1, -0.2, 0.3, 0.4)
#' onion_vjp(v, d = 3L, l_bar = diag(3), eta = 1)
#' @export
onion_vjp <- function(v, d, l_bar, eta = 1) {
  d_int <- .validate_d_eta(d, eta)
  if (!is.matrix(l_bar) || nrow(l_bar) != d_int || ncol(l_bar) != d_int) {
    stop("l_bar must be a d x d matrix")
  }
  lkj_onion_vjp_ffi(
    as.double(v), d_int, as.double(eta),
    l_bar = matrix(as.double(l_bar), d_int, d_int)
  )
}
