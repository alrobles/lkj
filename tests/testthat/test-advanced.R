library(testthat)

test_that("dlkj returns exact normalizing constant and density", {
  R <- diag(3)
  expect_equal(dlkj(R, eta = 1, log = TRUE), log(2 / (pi^2)), tolerance = 1e-12)
  expect_equal(dlkj(R, eta = 2, log = FALSE), exp(dlkj(R, eta = 2, log = TRUE)), tolerance = 1e-12)

  R4 <- rlkj(1L, d = 4L, eta = 1.5)
  L4 <- t(chol(R4))
  expect_equal(dlkj(R4, eta = 1.5, input = "R"), dlkj(L4, eta = 1.5, input = "L"), tolerance = 1e-12)
})

test_that("link = 'tanh' round-trips via cvine_inverse", {
  v <- c(-0.7, 0.3, 1.1, -0.4, 0.2, 0.6)
  R <- lkj(v, d = 4L, eta = 1.5, method = "cvine", output = "R", link = "tanh")
  L <- cvine_cholesky(v, d = 4L, eta = 1.5, link = "tanh")
  expect_equal(R, L %*% t(L), tolerance = 1e-12)
  expect_equal(cvine_inverse(R, eta = 1.5, link = "tanh"), v, tolerance = 1e-12)
  expect_equal(cvine_inverse(L, eta = 1.5, link = "tanh", input = "L"), v, tolerance = 1e-12)
})

test_that("onion_inverse recovers correlation matrix in R->v->R", {
  set.seed(101L)
  R <- rlkj(1L, d = 5L, eta = 2.0, method = "onion")
  v <- onion_inverse(R, eta = 2.0)
  R_back <- lkj(v, d = 5L, eta = 2.0, method = "onion", output = "R")
  expect_equal(R_back, R, tolerance = 1e-12)
})

test_that("cvine_vjp and onion_vjp match finite differences", {
  eps <- 1e-6
  d <- 4L
  l_bar <- matrix(seq(0.1, 1.6, length.out = d * d), d, d)
  l_bar[upper.tri(l_bar)] <- 0

  vc <- c(-0.3, 0.2, 0.5, -0.1, 0.4, -0.2)
  for (lk in c("beta", "tanh")) {
    g <- cvine_vjp(vc, d, l_bar, eta = 1.5, link = lk)
    fd <- numeric(length(vc))
    for (i in seq_along(vc)) {
      vp <- vc; vm <- vc
      vp[i] <- vp[i] + eps; vm[i] <- vm[i] - eps
      Lp <- cvine_cholesky(vp, d, eta = 1.5, link = lk)
      Lm <- cvine_cholesky(vm, d, eta = 1.5, link = lk)
      fd[i] <- sum((Lp - Lm) * l_bar) / (2 * eps)
    }
    expect_equal(g, fd, tolerance = 1e-6)
  }

  vo <- seq(-0.4, 0.4, length.out = ((d * (d + 1L)) %/% 2L) - 2L)
  go <- onion_vjp(vo, d, l_bar, eta = 1.5)
  fdo <- numeric(length(vo))
  for (i in seq_along(vo)) {
    vp <- vo; vm <- vo
    vp[i] <- vp[i] + eps; vm[i] <- vm[i] - eps
    Lp <- onion_cholesky(vp, d, eta = 1.5)
    Lm <- onion_cholesky(vm, d, eta = 1.5)
    fdo[i] <- sum((Lp - Lm) * l_bar) / (2 * eps)
  }
  expect_equal(go, fdo, tolerance = 1e-6)
})

test_that("cvine_log_jacobian and cvine_factor / cvine_solve work", {
  lj <- cvine_log_jacobian(c(0, 0, 0), d = 3L, eta = 1, link = "tanh", target = "R")
  expect_true(is.finite(lj) && abs(lj) < 1e-12)

  set.seed(11L)
  R <- rlkj(1L, d = 8L, eta = 2.0)
  fac <- cvine_factor(R, max_rank = 5L, eta = 2.0)
  rhs <- seq(-1, 1, length.out = 8L)
  x <- cvine_solve(fac, rhs)
  R_fac <- as.matrix(fac)
  expect_equal(as.vector(R_fac %*% x), rhs, tolerance = 1e-11)
})
