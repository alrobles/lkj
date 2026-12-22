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
