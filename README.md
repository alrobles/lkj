# lkj

<!-- badges: start -->
[![R-CMD-check](https://github.com/alrobles/lkj/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/alrobles/lkj/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

**`lkj`** is a pure-Rust (`lkj-core`, `#![forbid(unsafe_code)]`, `no_std`-capable) library with `savvy` R bindings, a C99 ABI, a standalone header-only `C++17` interface (`inst/include/lkj_standalone.hpp`), and `PyO3` Python bindings for **Lewandowski–Kurowicka–Joe (LKJ)** correlation matrices (Lewandowski, Kurowicka, & Joe, 2009, <doi:10.1016/j.jmva.2009.04.008>).

## Capabilities

- **Bijections & Inverses**: `lkj()`, `cvine_cholesky()`, `cvine_inverse()`, `onion_cholesky()`, `onion_corr()`, and `onion_inverse()` supporting both exact Beta-PIT (`link = "beta"`) and Stan-style CPC (`link = "tanh"`) partial-correlation parameterizations.
- **Exact Densities, Jacobians & Reverse-Mode Autodiff**: `dlkj()`, `cvine_log_jacobian()`, `cvine_vjp()`, and `onion_vjp()`.
- **Vectorized Random Sampling**: `rlkj()`, `rlkj_cvine()`, and `ronion()` preserving R `set.seed()` reproducibility.
- **Truncated C-Vine Correlation Factor Solvers**: Pivoted $K$-truncated C-vine factorization (`cvine_factor()`) and $O(mK)$ linear solves (`cvine_solve()`).

## Installation

```r
# From GitHub (requires Rust >= 1.88.0)
remotes::install_github("alrobles/lkj")
```

## Quick Example

```r
library(lkj)

v <- c(-0.5, 0.3, 1.2, -0.8, 0.1, 0.6)
R <- lkj(v, d = 4L, eta = 1.5, method = "cvine")
v_back <- cvine_inverse(R, eta = 1.5)
all.equal(v, v_back)

# Log-density and log-Jacobian
dlkj(R, eta = 1.5, log = TRUE)
cvine_log_jacobian(v, d = 4L, eta = 1.5)

# Batched random sampling
R_samples <- rlkj(5L, d = 4L, eta = 2)

# Pivoted truncated C-vine factor solve
fac <- cvine_factor(R, max_rank = 3L, eta = 2)
x <- cvine_solve(fac, rep(1, 4L))
```

## License

Licensed under **GPL (>= 3)**.
