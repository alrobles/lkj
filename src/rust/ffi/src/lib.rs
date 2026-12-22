#![allow(clippy::missing_safety_doc, clippy::too_many_arguments)]
//! C99 FFI layer over `lkj-core`.

use lkj_core::{
    CVineFactor, JacobianTarget, LkjError, LkjLink, LkjMethod, MatrixOrder, cvine_cholesky_into,
    cvine_cholesky_vjp, cvine_inverse_from_chol, cvine_inverse_from_corr, cvine_log_jacobian,
    cvine_param_count, dlkj_from_chol, dlkj_from_corr, lkj_transform, onion_cholesky_into,
    onion_cholesky_vjp, onion_inverse_from_chol, onion_inverse_from_corr, onion_param_count,
    rlkj_batch,
};
use std::slice;

pub const LKJ_OK: i32 = 0;
pub const LKJ_ERR_NULL_PTR: i32 = -1;
pub const LKJ_ERR_INVALID_DIM: i32 = -2;
pub const LKJ_ERR_INVALID_ETA: i32 = -3;
pub const LKJ_ERR_INVALID_LEN: i32 = -4;
pub const LKJ_ERR_NOT_CORR: i32 = -5;
pub const LKJ_ERR_NOT_PD: i32 = -6;
pub const LKJ_ERR_NUMERICAL: i32 = -7;

fn err_code(e: LkjError) -> i32 {
    match e {
        LkjError::InvalidDimension => LKJ_ERR_INVALID_DIM,
        LkjError::InvalidEta => LKJ_ERR_INVALID_ETA,
        LkjError::InvalidLength { .. } => LKJ_ERR_INVALID_LEN,
        LkjError::NotCorrelationMatrix(_) => LKJ_ERR_NOT_CORR,
        LkjError::NotPositiveDefinite => LKJ_ERR_NOT_PD,
        LkjError::NumericalFailure(_) => LKJ_ERR_NUMERICAL,
    }
}

#[inline]
fn parse_method(method: i32) -> LkjMethod {
    if method == 1 {
        LkjMethod::Onion
    } else {
        LkjMethod::CVine
    }
}

#[inline]
fn parse_link(link: i32) -> LkjLink {
    if link == 1 {
        LkjLink::TanhCpc
    } else {
        LkjLink::BetaPit
    }
}

#[inline]
fn parse_order(col_major: i32) -> MatrixOrder {
    if col_major != 0 {
        MatrixOrder::ColMajor
    } else {
        MatrixOrder::RowMajor
    }
}

#[inline]
unsafe fn in_slice<'a>(ptr: *const f64, len: usize) -> Result<&'a [f64], i32> {
    if len == 0 {
        return Ok(&[]);
    }
    if ptr.is_null() {
        return Err(LKJ_ERR_NULL_PTR);
    }
    Ok(unsafe { slice::from_raw_parts(ptr, len) })
}

#[inline]
unsafe fn out_slice<'a>(ptr: *mut f64, len: usize) -> Result<&'a mut [f64], i32> {
    if len == 0 {
        return Ok(&mut []);
    }
    if ptr.is_null() {
        return Err(LKJ_ERR_NULL_PTR);
    }
    Ok(unsafe { slice::from_raw_parts_mut(ptr, len) })
}

/// Forward transform (`method`: 0=cvine, 1=onion; `link`: 0=beta, 1=tanh; `want_corr`: 0=L, 1=R).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn lkj_transform_f64(
    v: *const f64,
    v_len: usize,
    d: usize,
    eta: f64,
    method: i32,
    link: i32,
    want_corr: i32,
    col_major: i32,
    out: *mut f64,
) -> i32 {
    let m = parse_method(method);
    let vs = match unsafe { in_slice(v, v_len) } {
        Ok(s) => s,
        Err(c) => return c,
    };
    let os = match unsafe { out_slice(out, d.saturating_mul(d)) } {
        Ok(s) => s,
        Err(c) => return c,
    };
    match lkj_transform(
        vs,
        d,
        eta,
        m,
        parse_link(link),
        want_corr != 0,
        parse_order(col_major),
    ) {
        Ok(res) => {
            os.copy_from_slice(&res);
            LKJ_OK
        }
        Err(e) => err_code(e),
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn lkj_cvine_cholesky_f64(
    v: *const f64,
    v_len: usize,
    d: usize,
    eta: f64,
    link: i32,
    col_major: i32,
    l_out: *mut f64,
) -> i32 {
    let vs = match unsafe { in_slice(v, v_len) } {
        Ok(s) => s,
        Err(c) => return c,
    };
    let os = match unsafe { out_slice(l_out, d.saturating_mul(d)) } {
        Ok(s) => s,
        Err(c) => return c,
    };
    match cvine_cholesky_into(vs, d, eta, parse_link(link), parse_order(col_major), os) {
        Ok(()) => LKJ_OK,
        Err(e) => err_code(e),
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn lkj_onion_cholesky_f64(
    v: *const f64,
    v_len: usize,
    d: usize,
    eta: f64,
    col_major: i32,
    l_out: *mut f64,
) -> i32 {
    let vs = match unsafe { in_slice(v, v_len) } {
        Ok(s) => s,
        Err(c) => return c,
    };
    let os = match unsafe { out_slice(l_out, d.saturating_mul(d)) } {
        Ok(s) => s,
        Err(c) => return c,
    };
    match onion_cholesky_into(vs, d, eta, parse_order(col_major), os) {
        Ok(()) => LKJ_OK,
        Err(e) => err_code(e),
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn lkj_cvine_inverse_f64(
    mat: *const f64,
    d: usize,
    eta: f64,
    link: i32,
    is_chol: i32,
    col_major: i32,
    v_out: *mut f64,
) -> i32 {
    let ms = match unsafe { in_slice(mat, d.saturating_mul(d)) } {
        Ok(s) => s,
        Err(c) => return c,
    };
    let m_out = cvine_param_count(d);
    let os = match unsafe { out_slice(v_out, m_out) } {
        Ok(s) => s,
        Err(c) => return c,
    };
    let res = if is_chol != 0 {
        cvine_inverse_from_chol(ms, d, eta, parse_link(link), parse_order(col_major))
    } else {
        cvine_inverse_from_corr(ms, d, eta, parse_link(link), parse_order(col_major))
    };
    match res {
        Ok(v) => {
            os.copy_from_slice(&v);
            LKJ_OK
        }
        Err(e) => err_code(e),
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn lkj_onion_inverse_f64(
    mat: *const f64,
    d: usize,
    eta: f64,
    is_chol: i32,
    col_major: i32,
    v_out: *mut f64,
) -> i32 {
    let ms = match unsafe { in_slice(mat, d.saturating_mul(d)) } {
        Ok(s) => s,
        Err(c) => return c,
    };
    let m_out = onion_param_count(d);
    let os = match unsafe { out_slice(v_out, m_out) } {
        Ok(s) => s,
        Err(c) => return c,
    };
    let res = if is_chol != 0 {
        onion_inverse_from_chol(ms, d, eta, parse_order(col_major))
    } else {
        onion_inverse_from_corr(ms, d, eta, parse_order(col_major))
    };
    match res {
        Ok(v) => {
            os.copy_from_slice(&v);
            LKJ_OK
        }
        Err(e) => err_code(e),
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn lkj_dlkj_f64(
    mat: *const f64,
    d: usize,
    eta: f64,
    is_chol: i32,
    col_major: i32,
    log_density: i32,
    out_val: *mut f64,
) -> i32 {
    if out_val.is_null() {
        return LKJ_ERR_NULL_PTR;
    }
    let ms = match unsafe { in_slice(mat, d.saturating_mul(d)) } {
        Ok(s) => s,
        Err(c) => return c,
    };
    let res = if is_chol != 0 {
        dlkj_from_chol(ms, d, eta, parse_order(col_major), log_density != 0)
    } else {
        dlkj_from_corr(ms, d, eta, parse_order(col_major), log_density != 0)
    };
    match res {
        Ok(val) => {
            unsafe { *out_val = val };
            LKJ_OK
        }
        Err(e) => err_code(e),
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn lkj_cvine_log_jacobian_f64(
    v: *const f64,
    v_len: usize,
    d: usize,
    eta: f64,
    link: i32,
    target_chol: i32,
    out_val: *mut f64,
) -> i32 {
    if out_val.is_null() {
        return LKJ_ERR_NULL_PTR;
    }
    let vs = match unsafe { in_slice(v, v_len) } {
        Ok(s) => s,
        Err(c) => return c,
    };
    let target = if target_chol != 0 {
        JacobianTarget::CholeskyL
    } else {
        JacobianTarget::CorrelationR
    };
    match cvine_log_jacobian(vs, d, eta, parse_link(link), target) {
        Ok(val) => {
            unsafe { *out_val = val };
            LKJ_OK
        }
        Err(e) => err_code(e),
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn lkj_cvine_vjp_f64(
    v: *const f64,
    v_len: usize,
    d: usize,
    eta: f64,
    link: i32,
    col_major: i32,
    l_bar: *const f64,
    v_bar: *mut f64,
) -> i32 {
    let vs = match unsafe { in_slice(v, v_len) } {
        Ok(s) => s,
        Err(c) => return c,
    };
    let lbs = match unsafe { in_slice(l_bar, d.saturating_mul(d)) } {
        Ok(s) => s,
        Err(c) => return c,
    };
    let vbs = match unsafe { out_slice(v_bar, cvine_param_count(d)) } {
        Ok(s) => s,
        Err(c) => return c,
    };
    match cvine_cholesky_vjp(
        vs,
        d,
        eta,
        parse_link(link),
        parse_order(col_major),
        lbs,
        vbs,
    ) {
        Ok(()) => LKJ_OK,
        Err(e) => err_code(e),
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn lkj_onion_vjp_f64(
    v: *const f64,
    v_len: usize,
    d: usize,
    eta: f64,
    col_major: i32,
    l_bar: *const f64,
    v_bar: *mut f64,
) -> i32 {
    let vs = match unsafe { in_slice(v, v_len) } {
        Ok(s) => s,
        Err(c) => return c,
    };
    let lbs = match unsafe { in_slice(l_bar, d.saturating_mul(d)) } {
        Ok(s) => s,
        Err(c) => return c,
    };
    let vbs = match unsafe { out_slice(v_bar, onion_param_count(d)) } {
        Ok(s) => s,
        Err(c) => return c,
    };
    match onion_cholesky_vjp(vs, d, eta, parse_order(col_major), lbs, vbs) {
        Ok(()) => LKJ_OK,
        Err(e) => err_code(e),
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn lkj_rlkj_batch_f64(
    n: usize,
    d: usize,
    eta: f64,
    method: i32,
    want_corr: i32,
    col_major: i32,
    seed: u64,
    out: *mut f64,
) -> i32 {
    let os = match unsafe { out_slice(out, n.saturating_mul(d).saturating_mul(d)) } {
        Ok(s) => s,
        Err(c) => return c,
    };
    match rlkj_batch(
        n,
        d,
        eta,
        parse_method(method),
        want_corr != 0,
        parse_order(col_major),
        seed,
    ) {
        Ok(buf) => {
            os.copy_from_slice(&buf);
            LKJ_OK
        }
        Err(e) => err_code(e),
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn lkj_cvine_factor_solve_corr_f64(
    corr: *const f64,
    m: usize,
    max_rank: usize,
    lkj_eta: f64,
    col_major: i32,
    rhs: *const f64,
    x_out: *mut f64,
) -> i32 {
    let cs = match unsafe { in_slice(corr, m.saturating_mul(m)) } {
        Ok(s) => s,
        Err(c) => return c,
    };
    let rs = match unsafe { in_slice(rhs, m) } {
        Ok(s) => s,
        Err(c) => return c,
    };
    let xs = match unsafe { out_slice(x_out, m) } {
        Ok(s) => s,
        Err(c) => return c,
    };
    let fac = match CVineFactor::from_corr_matrix(cs, m, max_rank, lkj_eta, parse_order(col_major))
    {
        Ok(f) => f,
        Err(e) => return err_code(e),
    };
    match fac.solve_corr(rs) {
        Ok(sol) => {
            xs.copy_from_slice(&sol);
            LKJ_OK
        }
        Err(e) => err_code(e),
    }
}
