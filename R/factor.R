#' Build a pivoted K-truncated LKJ C-vine correlation factor
#'
#' @param mat A \code{m x m} symmetric correlation (or covariance) matrix.
#' @param max_rank Positive integer truncation rank \eqn{K}.
#' @param eta Positive numeric LKJ shrinkage parameter (default \code{2}).
#' @param is_cor Logical; \code{TRUE} if \code{mat} is a correlation matrix, \code{FALSE} for covariance.
#' @return An S3 object of class \code{"lkj_cvine_factor"}.
#' @examples
#' R <- rlkj(1L, d = 5L, eta = 2)
#' fac <- cvine_factor(R, max_rank = 3L, eta = 2)
#' x <- cvine_solve(fac, rep(1, 5L))
#' @export
cvine_factor <- function(mat, max_rank = ncol(mat), eta = 2, is_cor = TRUE) {
  if (!is.matrix(mat) || nrow(mat) != ncol(mat) || !is.numeric(mat)) {
    stop("mat must be a square numeric matrix")
  }
  m <- nrow(mat)
  fac <- LkjCVineFactor$build(
    matrix(as.double(mat), m, m),
    as.integer(m),
    as.integer(max_rank),
    as.double(eta),
    isTRUE(is_cor)
  )
  structure(list(ptr = fac, dim = fac$dim(), rank = fac$rank(), log_det = fac$log_det()),
            class = "lkj_cvine_factor")
}

#' Solve (W W^T) x = rhs in O(m K) using a C-vine factor
#'
#' @param factor An \code{"lkj_cvine_factor"} object created by \code{\link{cvine_factor}}.
#' @param rhs Numeric right-hand side vector of length \code{m}.
#' @return Numeric solution vector \code{x} of length \code{m}.
#' @examples
#' R <- rlkj(1L, d = 5L, eta = 2)
#' fac <- cvine_factor(R, max_rank = 3L, eta = 2)
#' x <- cvine_solve(fac, rep(1, 5L))
#' @export
cvine_solve <- function(factor, rhs) {
  if (!inherits(factor, "lkj_cvine_factor")) stop("factor must be an 'lkj_cvine_factor' object")
  factor$ptr$solve(as.double(rhs))
}

#' @export
as.matrix.lkj_cvine_factor <- function(x, ...) {
  x$ptr$dense_corr()
}

#' @export
print.lkj_cvine_factor <- function(x, ...) {
  cat(sprintf("<lkj_cvine_factor m=%d rank=%d log_det=%.4f>\n", x$dim, x$rank, x$log_det))
  invisible(x)
}
