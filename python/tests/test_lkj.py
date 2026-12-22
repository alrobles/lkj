import math
import numpy as np

import lkj


def test_cvine_forward_inverse_and_links() -> None:
    v = np.array([-0.5, 0.3, 1.1, -0.4, 0.2, 0.6], dtype=np.float64)
    for link in ("beta", "tanh"):
        R = lkj.lkj(v, d=4, eta=1.5, method="cvine", output="R", link=link)
        L = lkj.cvine_cholesky(v, d=4, eta=1.5, link=link)
        assert np.allclose(L @ L.T, R, atol=1e-12)
        assert np.allclose(lkj.cvine_inverse(R, eta=1.5, link=link), v, atol=1e-11)
        assert np.allclose(lkj.cvine_inverse(L, eta=1.5, link=link, input_type="L"), v, atol=1e-11)


def test_onion_forward_inverse_and_rlkj() -> None:
    R = lkj.rlkj(1, d=5, eta=2.0, method="onion", seed=42)
    assert R.shape == (5, 5)
    v = lkj.onion_inverse(R, eta=2.0)
    R_back = lkj.lkj(v, d=5, eta=2.0, method="onion", output="R")
    assert np.allclose(R_back, R, atol=1e-12)

    batch = lkj.rlkj(4, d=4, eta=1.5, method="cvine", seed=7)
    assert batch.shape == (4, 4, 4)
    assert np.allclose(np.diagonal(batch, axis1=1, axis2=2), 1.0, atol=1e-12)


def test_dlkj_and_vjps() -> None:
    assert math.isclose(lkj.dlkj(np.eye(3), eta=1.0, log=True), math.log(2.0 / (math.pi**2)), rel_tol=1e-12)

    eps = 1e-6
    d = 4
    l_bar = np.tril(np.arange(1, d * d + 1, dtype=np.float64).reshape(d, d) * 0.05)

    vc = np.array([-0.3, 0.2, 0.5, -0.1, 0.4, -0.2], dtype=np.float64)
    g = lkj.cvine_vjp(vc, l_bar, eta=1.5, link="tanh")
    fd = np.zeros_like(vc)
    for i in range(len(vc)):
        vp, vm = vc.copy(), vc.copy()
        vp[i] += eps
        vm[i] -= eps
        fd[i] = np.sum((lkj.cvine_cholesky(vp, d, 1.5, "tanh") - lkj.cvine_cholesky(vm, d, 1.5, "tanh")) * l_bar) / (2.0 * eps)
    assert np.allclose(g, fd, atol=1e-6)

    vo = np.linspace(-0.3, 0.3, d * (d + 1) // 2 - 2)
    go = lkj.onion_vjp(vo, l_bar, eta=1.5)
    fdo = np.zeros_like(vo)
    for i in range(len(vo)):
        vp, vm = vo.copy(), vo.copy()
        vp[i] += eps
        vm[i] -= eps
        fd_val = np.sum((lkj.onion_cholesky(vp, d, 1.5) - lkj.onion_cholesky(vm, d, 1.5)) * l_bar) / (2.0 * eps)
        fdo[i] = fd_val
    assert np.allclose(go, fdo, atol=1e-6)


def test_cvine_factor_solver() -> None:
    R = lkj.rlkj(1, d=8, eta=2.0, seed=99)
    fac = lkj.CVineFactor.build(R, max_rank=5, eta=2.0, is_cor=True)
    rhs = np.linspace(-1.0, 1.0, 8)
    x = fac.solve_corr(rhs)
    assert np.allclose(fac.to_dense_corr() @ x, rhs, atol=1e-11)
    assert np.allclose(fac.matvec_corr(x), rhs, atol=1e-11)
    _, ld = np.linalg.slogdet(fac.to_dense_corr())
    assert math.isclose(fac.log_det_corr(), float(ld), rel_tol=1e-11)
