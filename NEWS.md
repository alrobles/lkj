# lkj 0.2.1

* Added `no_std` + `libm` support in `lkj-core` (`--no-default-features`) along
  with zero-allocation `cvine_cholesky_scratch()` and
  `cvine_cholesky_vjp_scratch()` kernels for embedded/WASM/kernel-level callers.
* Aligned crate and Python package versions to `0.2.1`, removed unused
  `LazyData: true` from `DESCRIPTION`, excluded `.github/` and `.aspell/` from
  CRAN source tarballs, and added `@examples` for `cvine_solve()`.
* Rewrote `README.md` for CRAN compliance and added multi-platform GitHub
  Actions `R-CMD-check` CI (Linux, macOS, Windows).

# lkj 0.2.0

* Migrated core mathematics from `Rcpp`/`Rmath` to a zero-dependency pure-Rust
  core (`lkj-core`, `#![forbid(unsafe_code)]`) with `savvy` R bindings, C99 ABI,
  standalone header-only `C++17` (`inst/include/lkj_standalone.hpp`), and
  Python `PyO3`/`maturin` bindings.
* Replaced $O(d^3)$ Yule-Kendall peeling in `cvine_cholesky()` with direct
  $O(d^2)$ spherical recursion; added `link = c("beta", "tanh")`.
* Restored `onion_cholesky()`, `onion_corr()`, `ronion()`, and added
  `onion_inverse()`, `dlkj()`, `cvine_log_jacobian()`, `cvine_vjp()`,
  `onion_vjp()`, `cvine_factor()`, and `cvine_solve()`.
* Vectorized `rlkj()` batch generation in a single native call while preserving
  R `set.seed()` reproducibility.
