"""Python bindings for the pure-Rust LKJ correlation library."""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray

from lkj._lkj_rs import (
    CVineFactor,
    cvine_inverse as _cvine_inverse,
    cvine_log_jacobian as _cvine_log_jacobian,
    cvine_vjp as _cvine_vjp,
    dlkj as _dlkj,
    onion_inverse as _onion_inverse,
    onion_vjp as _onion_vjp,
    rlkj_batch_py as _rlkj_batch,
    transform as _transform,
)


def _as_f64_1d(arr: ArrayLike) -> NDArray[np.float64]:
    return np.ascontiguousarray(arr, dtype=np.float64).ravel()


def _as_f64_2d(mat: ArrayLike) -> NDArray[np.float64]:
    out = np.ascontiguousarray(mat, dtype=np.float64)
    if out.ndim != 2:
        raise ValueError("input must be a 2D array")
    return out


def lkj(
    v: ArrayLike,
    d: int,
    eta: float = 1.0,
    method: str = "cvine",
    output: str = "R",
    link: str = "beta",
) -> NDArray[np.float64]:
    """Map unconstrained reals ``v`` to correlation matrix ``R`` or Cholesky factor ``L``."""
    if output not in ("R", "L"):
        raise ValueError("output must be 'R' or 'L'")
    return _transform(_as_f64_1d(v), int(d), float(eta), method, link, output == "R")


def cvine_cholesky(
    v: ArrayLike,
    d: int,
    eta: float = 1.0,
    link: str = "beta",
) -> NDArray[np.float64]:
    """Map unconstrained reals ``v`` to C-vine Cholesky factor ``L``."""
    return _transform(_as_f64_1d(v), int(d), float(eta), "cvine", link, False)


def onion_cholesky(v: ArrayLike, d: int, eta: float = 1.0) -> NDArray[np.float64]:
    """Map unconstrained reals ``v`` to extended-onion Cholesky factor ``L``."""
    return _transform(_as_f64_1d(v), int(d), float(eta), "onion", "beta", False)


def cvine_inverse(
    mat: ArrayLike,
    eta: float = 1.0,
    link: str = "beta",
    input_type: str = "R",
) -> NDArray[np.float64]:
    """Invert C-vine correlation matrix ``R`` (or Cholesky ``L``) back to ``v``."""
    if input_type not in ("R", "L"):
        raise ValueError("input_type must be 'R' or 'L'")
    return _cvine_inverse(_as_f64_2d(mat), float(eta), link, input_type == "L")


def onion_inverse(
    mat: ArrayLike,
    eta: float = 1.0,
    input_type: str = "R",
) -> NDArray[np.float64]:
    """Canonical inverse of extended-onion correlation matrix ``R`` (or ``L``) to ``v``."""
    if input_type not in ("R", "L"):
        raise ValueError("input_type must be 'R' or 'L'")
    return _onion_inverse(_as_f64_2d(mat), float(eta), input_type == "L")


def dlkj(
    mat: ArrayLike,
    eta: float = 1.0,
    log: bool = True,
    input_type: str = "R",
) -> float:
    """Exact LKJ(eta) density or log-density at ``R`` (or Cholesky ``L``)."""
    if input_type not in ("R", "L"):
        raise ValueError("input_type must be 'R' or 'L'")
    return float(_dlkj(_as_f64_2d(mat), float(eta), input_type == "L", bool(log)))


def cvine_log_jacobian(
    v: ArrayLike,
    d: int,
    eta: float = 1.0,
    link: str = "beta",
    target: str = "R",
) -> float:
    """Exact log-abs-Jacobian determinant of C-vine mapping."""
    if target not in ("R", "L"):
        raise ValueError("target must be 'R' or 'L'")
    return float(_cvine_log_jacobian(_as_f64_1d(v), int(d), float(eta), link, target == "L"))


def cvine_vjp(
    v: ArrayLike,
    l_bar: ArrayLike,
    eta: float = 1.0,
    link: str = "beta",
) -> NDArray[np.float64]:
    """Reverse-mode VJP through ``cvine_cholesky``."""
    return _cvine_vjp(_as_f64_1d(v), _as_f64_2d(l_bar), float(eta), link)


def onion_vjp(
    v: ArrayLike,
    l_bar: ArrayLike,
    eta: float = 1.0,
) -> NDArray[np.float64]:
    """Reverse-mode VJP through ``onion_cholesky``."""
    return _onion_vjp(_as_f64_1d(v), _as_f64_2d(l_bar), float(eta))


def rlkj(
    n: int,
    d: int,
    eta: float = 1.0,
    method: str = "cvine",
    output: str = "R",
    seed: int = 1,
    squeeze: bool = True,
) -> NDArray[np.float64]:
    """Generate ``n`` random ``d x d`` LKJ correlation matrices or Cholesky factors."""
    if output not in ("R", "L"):
        raise ValueError("output must be 'R' or 'L'")
    arr = _rlkj_batch(int(n), int(d), float(eta), method, output == "R", int(seed))
    if squeeze and n == 1:
        return arr[0]
    return arr


__all__ = [
    "CVineFactor",
    "cvine_cholesky",
    "cvine_inverse",
    "cvine_log_jacobian",
    "cvine_vjp",
    "dlkj",
    "lkj",
    "onion_cholesky",
    "onion_inverse",
    "onion_vjp",
    "rlkj",
]
