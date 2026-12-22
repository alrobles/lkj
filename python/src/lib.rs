use lkj_core::{
    CVineFactor, JacobianTarget, LkjError, LkjLink, LkjMethod, MatrixOrder, cvine_cholesky_vjp,
    cvine_inverse_from_chol, cvine_inverse_from_corr, cvine_log_jacobian as core_cvine_log_jacobian,
    cvine_param_count, dlkj_from_chol, dlkj_from_corr, lkj_transform, onion_cholesky_vjp,
    onion_inverse_from_chol, onion_inverse_from_corr, onion_param_count, rlkj_batch,
};
use numpy::{
    IntoPyArray, PyArray1, PyArray2, PyArray3, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2,
    PyUntypedArrayMethods,
};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

fn to_py_err(e: LkjError) -> PyErr {
    PyValueError::new_err(e.to_string())
}

fn parse_link(link: &str) -> PyResult<LkjLink> {
    match link {
        "beta" => Ok(LkjLink::BetaPit),
        "tanh" => Ok(LkjLink::TanhCpc),
        _ => Err(PyValueError::new_err("link must be 'beta' or 'tanh'")),
    }
}

fn parse_method(method: &str) -> PyResult<LkjMethod> {
    match method {
        "cvine" => Ok(LkjMethod::CVine),
        "onion" => Ok(LkjMethod::Onion),
        _ => Err(PyValueError::new_err("method must be 'cvine' or 'onion'")),
    }
}

#[pyfunction]
fn transform<'py>(
    py: Python<'py>,
    v: PyReadonlyArray1<'py, f64>,
    d: usize,
    eta: f64,
    method: &str,
    link: &str,
    want_corr: bool,
) -> PyResult<Bound<'py, PyArray2<f64>>> {
    let m = parse_method(method)?;
    let lk = parse_link(link)?;
    let vs = v.as_slice()?;
    let buf = lkj_transform(vs, d, eta, m, lk, want_corr, MatrixOrder::RowMajor)
        .map_err(to_py_err)?;
    let arr = PyArray1::from_vec(py, buf);
    arr.reshape([d, d]).map_err(|e| PyValueError::new_err(e.to_string()))
}

#[pyfunction]
fn cvine_inverse<'py>(
    py: Python<'py>,
    mat: PyReadonlyArray2<'py, f64>,
    eta: f64,
    link: &str,
    is_chol: bool,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let lk = parse_link(link)?;
    let shape = mat.shape();
    if shape[0] != shape[1] {
        return Err(PyValueError::new_err("matrix must be square"));
    }
    let d = shape[0];
    let ms = mat.as_slice()?;
    let res = if is_chol {
        cvine_inverse_from_chol(ms, d, eta, lk, MatrixOrder::RowMajor)
    } else {
        cvine_inverse_from_corr(ms, d, eta, lk, MatrixOrder::RowMajor)
    }
    .map_err(to_py_err)?;
    Ok(res.into_pyarray(py))
}

#[pyfunction]
fn onion_inverse<'py>(
    py: Python<'py>,
    mat: PyReadonlyArray2<'py, f64>,
    eta: f64,
    is_chol: bool,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let shape = mat.shape();
    if shape[0] != shape[1] {
        return Err(PyValueError::new_err("matrix must be square"));
    }
    let d = shape[0];
    let ms = mat.as_slice()?;
    let res = if is_chol {
        onion_inverse_from_chol(ms, d, eta, MatrixOrder::RowMajor)
    } else {
        onion_inverse_from_corr(ms, d, eta, MatrixOrder::RowMajor)
    }
    .map_err(to_py_err)?;
    Ok(res.into_pyarray(py))
}

#[pyfunction]
fn dlkj(mat: PyReadonlyArray2<'_, f64>, eta: f64, is_chol: bool, log_density: bool) -> PyResult<f64> {
    let shape = mat.shape();
    if shape[0] != shape[1] {
        return Err(PyValueError::new_err("matrix must be square"));
    }
    let d = shape[0];
    let ms = mat.as_slice()?;
    if is_chol {
        dlkj_from_chol(ms, d, eta, MatrixOrder::RowMajor, log_density)
    } else {
        dlkj_from_corr(ms, d, eta, MatrixOrder::RowMajor, log_density)
    }
    .map_err(to_py_err)
}

#[pyfunction]
fn cvine_log_jacobian(
    v: PyReadonlyArray1<'_, f64>,
    d: usize,
    eta: f64,
    link: &str,
    target_chol: bool,
) -> PyResult<f64> {
    let lk = parse_link(link)?;
    let target = if target_chol {
        JacobianTarget::CholeskyL
    } else {
        JacobianTarget::CorrelationR
    };
    core_cvine_log_jacobian(v.as_slice()?, d, eta, lk, target).map_err(to_py_err)
}

#[pyfunction]
fn cvine_vjp<'py>(
    py: Python<'py>,
    v: PyReadonlyArray1<'py, f64>,
    l_bar: PyReadonlyArray2<'py, f64>,
    eta: f64,
    link: &str,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let lk = parse_link(link)?;
    let shape = l_bar.shape();
    if shape[0] != shape[1] {
        return Err(PyValueError::new_err("l_bar must be square"));
    }
    let d = shape[0];
    let mut v_bar = vec![0.0_f64; cvine_param_count(d)];
    cvine_cholesky_vjp(
        v.as_slice()?,
        d,
        eta,
        lk,
        MatrixOrder::RowMajor,
        l_bar.as_slice()?,
        &mut v_bar,
    )
    .map_err(to_py_err)?;
    Ok(v_bar.into_pyarray(py))
}

#[pyfunction]
fn onion_vjp<'py>(
    py: Python<'py>,
    v: PyReadonlyArray1<'py, f64>,
    l_bar: PyReadonlyArray2<'py, f64>,
    eta: f64,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let shape = l_bar.shape();
    if shape[0] != shape[1] {
        return Err(PyValueError::new_err("l_bar must be square"));
    }
    let d = shape[0];
    let mut v_bar = vec![0.0_f64; onion_param_count(d)];
    onion_cholesky_vjp(
        v.as_slice()?,
        d,
        eta,
        MatrixOrder::RowMajor,
        l_bar.as_slice()?,
        &mut v_bar,
    )
    .map_err(to_py_err)?;
    Ok(v_bar.into_pyarray(py))
}

#[pyfunction]
fn rlkj_batch_py<'py>(
    py: Python<'py>,
    n: usize,
    d: usize,
    eta: f64,
    method: &str,
    want_corr: bool,
    seed: u64,
) -> PyResult<Bound<'py, PyArray3<f64>>> {
    let m = parse_method(method)?;
    let buf = py
        .allow_threads(|| rlkj_batch(n, d, eta, m, want_corr, MatrixOrder::RowMajor, seed))
        .map_err(to_py_err)?;
    let arr = PyArray1::from_vec(py, buf);
    arr.reshape([n, d, d]).map_err(|e| PyValueError::new_err(e.to_string()))
}

#[pyclass(name = "CVineFactor")]
pub struct PyCVineFactor {
    inner: CVineFactor,
}

#[pymethods]
impl PyCVineFactor {
    #[staticmethod]
    #[pyo3(signature = (mat, max_rank=None, eta=2.0, is_cor=true))]
    fn build(
        mat: PyReadonlyArray2<'_, f64>,
        max_rank: Option<usize>,
        eta: f64,
        is_cor: bool,
    ) -> PyResult<Self> {
        let shape = mat.shape();
        if shape[0] != shape[1] {
            return Err(PyValueError::new_err("mat must be square"));
        }
        let m = shape[0];
        let rank = max_rank.unwrap_or(m);
        let ms = mat.as_slice()?;
        let inner = if is_cor {
            CVineFactor::from_corr_matrix(ms, m, rank, eta, MatrixOrder::RowMajor)
        } else {
            CVineFactor::from_cov_matrix(ms, m, rank, eta, MatrixOrder::RowMajor)
        }
        .map_err(to_py_err)?;
        Ok(Self { inner })
    }

    #[getter]
    fn dim(&self) -> usize {
        self.inner.m
    }

    #[getter]
    fn rank(&self) -> usize {
        self.inner.k
    }

    fn log_det_corr(&self) -> f64 {
        self.inner.log_det_corr()
    }

    fn solve_corr<'py>(
        &self,
        py: Python<'py>,
        rhs: PyReadonlyArray1<'py, f64>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let sol = self.inner.solve_corr(rhs.as_slice()?).map_err(to_py_err)?;
        Ok(sol.into_pyarray(py))
    }

    fn matvec_corr<'py>(
        &self,
        py: Python<'py>,
        x: PyReadonlyArray1<'py, f64>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let mut out = vec![0.0_f64; self.inner.m];
        self.inner.matvec_corr(x.as_slice()?, &mut out).map_err(to_py_err)?;
        Ok(out.into_pyarray(py))
    }

    fn to_dense_corr<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyArray2<f64>>> {
        let m = self.inner.m;
        let r = self.inner.to_dense_corr(MatrixOrder::RowMajor);
        let arr = PyArray1::from_vec(py, r);
        arr.reshape([m, m]).map_err(|e| PyValueError::new_err(e.to_string()))
    }
}

#[pymodule]
fn _lkj_rs(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(transform, m)?)?;
    m.add_function(wrap_pyfunction!(cvine_inverse, m)?)?;
    m.add_function(wrap_pyfunction!(onion_inverse, m)?)?;
    m.add_function(wrap_pyfunction!(dlkj, m)?)?;
    m.add_function(wrap_pyfunction!(cvine_log_jacobian, m)?)?;
    m.add_function(wrap_pyfunction!(cvine_vjp, m)?)?;
    m.add_function(wrap_pyfunction!(onion_vjp, m)?)?;
    m.add_function(wrap_pyfunction!(rlkj_batch_py, m)?)?;
    m.add_class::<PyCVineFactor>()?;
    Ok(())
}
