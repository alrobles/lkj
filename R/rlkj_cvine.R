#' Generate random correlation matrices from the LKJ distribution via C-vine
#'
#' @param n Positive integer number of matrices to generate.
#' @param d Positive integer dimension of each matrix.
#' @param eta Positive numeric shape parameter (default \code{1}).
#' @return If \code{n = 1}, a \code{d x d} matrix; if \code{n > 1}, a \code{c(d, d, n)} array.
#' @examples
#' R <- rlkj_cvine(1L, d = 4L, eta = 2)
#' @export
rlkj_cvine <- function(n, d, eta = 1) {
  rlkj(n = n, d = d, eta = eta, method = "cvine", output = "R")
}

#' Generate a single correlation matrix via the extended onion method
#'
#' @param d Positive integer dimension.
#' @param eta Positive numeric shape parameter.
#' @return A \code{d x d} correlation matrix.
#' @examples
#' R <- onion_corr(d = 4L, eta = 2)
#' @export
onion_corr <- function(d, eta = 1) {
  rlkj(n = 1L, d = d, eta = eta, method = "onion", output = "R")
}

#' Generate multiple correlation matrices via the extended onion method
#'
#' @param n Positive integer number of matrices to generate.
#' @param d Positive integer dimension.
#' @param eta Positive numeric shape parameter.
#' @return If \code{n = 1}, a \code{d x d} matrix; if \code{n > 1}, a \code{c(d, d, n)} array.
#' @examples
#' arr <- ronion(5L, d = 3L, eta = 1)
#' @export
ronion <- function(n, d, eta = 1) {
  rlkj(n = n, d = d, eta = eta, method = "onion", output = "R")
}
