use lkj_core::{
    CVineFactor, JacobianTarget, LkjError, LkjLink, LkjMethod, MatrixOrder, cvine_cholesky_vjp,
    cvine_inverse_from_chol, cvine_inverse_from_corr, cvine_log_jacobian, cvine_param_count,
    dlkj_from_chol, dlkj_from_corr, lkj_transform, onion_cholesky_vjp, onion_inverse_from_chol,
    onion_inverse_from_corr, onion_param_count, rlkj_batch,
};
use savvy::{OwnedLogicalSexp, OwnedRealSexp, RealSexp, Sexp, savvy};

fn to_savvy_err(e: LkjError) -> savvy::Error {
    savvy::Error::new(e.to_string())
}

fn parse_dim(d: i32) -> savvy::Result<usize> {
    if d < 1 {
        return Err(savvy::Error::new("d must be >= 1"));
    }
    Ok(d as usize)
}

#[savvy]
pub fn lkj_transform_ffi(
    v: RealSexp,
    d: i32,
    eta: f64,
    onion: bool,
    tanh_link: bool,
    want_corr: bool,
) -> savvy::Result<Sexp> {
    let dim = parse_dim(d)?;
    let method = if onion {
        LkjMethod::Onion
    } else {
        LkjMethod::CVine
    };
    let link = if tanh_link {
        LkjLink::TanhCpc
    } else {
        LkjLink::BetaPit
    };
    let res = lkj_transform(
        v.as_slice(),
        dim,
        eta,
        method,
        link,
        want_corr,
        MatrixOrder::ColMajor,
    )
    .map_err(to_savvy_err)?;
    let mut out = OwnedRealSexp::new(res.len())?;
    out.as_mut_slice().copy_from_slice(&res);
    let _ = out.set_dim(&[d, d]);
    Ok(out.into())
}

#[savvy]
pub fn lkj_cvine_inverse_ffi(
    mat: RealSexp,
    d: i32,
    eta: f64,
    tanh_link: bool,
    is_chol: bool,
) -> savvy::Result<Sexp> {
    let dim = parse_dim(d)?;
    let link = if tanh_link {
        LkjLink::TanhCpc
    } else {
        LkjLink::BetaPit
    };
    let res = if is_chol {
        cvine_inverse_from_chol(mat.as_slice(), dim, eta, link, MatrixOrder::ColMajor)
    } else {
        cvine_inverse_from_corr(mat.as_slice(), dim, eta, link, MatrixOrder::ColMajor)
    }
    .map_err(to_savvy_err)?;
    Ok(OwnedRealSexp::try_from_slice(&res)?.into())
}

#[savvy]
pub fn lkj_onion_inverse_ffi(
    mat: RealSexp,
    d: i32,
    eta: f64,
    is_chol: bool,
) -> savvy::Result<Sexp> {
    let dim = parse_dim(d)?;
    let res = if is_chol {
        onion_inverse_from_chol(mat.as_slice(), dim, eta, MatrixOrder::ColMajor)
    } else {
        onion_inverse_from_corr(mat.as_slice(), dim, eta, MatrixOrder::ColMajor)
    }
    .map_err(to_savvy_err)?;
    Ok(OwnedRealSexp::try_from_slice(&res)?.into())
}

#[savvy]
pub fn lkj_dlkj_ffi(
    mat: RealSexp,
    d: i32,
    eta: f64,
    is_chol: bool,
    log_density: bool,
) -> savvy::Result<Sexp> {
    let dim = parse_dim(d)?;
    let val = if is_chol {
        dlkj_from_chol(mat.as_slice(), dim, eta, MatrixOrder::ColMajor, log_density)
    } else {
        dlkj_from_corr(mat.as_slice(), dim, eta, MatrixOrder::ColMajor, log_density)
    }
    .map_err(to_savvy_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
pub fn lkj_cvine_log_jacobian_ffi(
    v: RealSexp,
    d: i32,
    eta: f64,
    tanh_link: bool,
    target_chol: bool,
) -> savvy::Result<Sexp> {
    let dim = parse_dim(d)?;
    let link = if tanh_link {
        LkjLink::TanhCpc
    } else {
        LkjLink::BetaPit
    };
    let target = if target_chol {
        JacobianTarget::CholeskyL
    } else {
        JacobianTarget::CorrelationR
    };
    let val = cvine_log_jacobian(v.as_slice(), dim, eta, link, target).map_err(to_savvy_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
pub fn lkj_cvine_vjp_ffi(
    v: RealSexp,
    d: i32,
    eta: f64,
    tanh_link: bool,
    l_bar: RealSexp,
) -> savvy::Result<Sexp> {
    let dim = parse_dim(d)?;
    let link = if tanh_link {
        LkjLink::TanhCpc
    } else {
        LkjLink::BetaPit
    };
    let mut v_bar = vec![0.0_f64; cvine_param_count(dim)];
    cvine_cholesky_vjp(
        v.as_slice(),
        dim,
        eta,
        link,
        MatrixOrder::ColMajor,
        l_bar.as_slice(),
        &mut v_bar,
    )
    .map_err(to_savvy_err)?;
    Ok(OwnedRealSexp::try_from_slice(&v_bar)?.into())
}

#[savvy]
pub fn lkj_onion_vjp_ffi(v: RealSexp, d: i32, eta: f64, l_bar: RealSexp) -> savvy::Result<Sexp> {
    let dim = parse_dim(d)?;
    let mut v_bar = vec![0.0_f64; onion_param_count(dim)];
    onion_cholesky_vjp(
        v.as_slice(),
        dim,
        eta,
        MatrixOrder::ColMajor,
        l_bar.as_slice(),
        &mut v_bar,
    )
    .map_err(to_savvy_err)?;
    Ok(OwnedRealSexp::try_from_slice(&v_bar)?.into())
}

#[savvy]
pub fn lkj_rlkj_batch_ffi(
    n: i32,
    d: i32,
    eta: f64,
    onion: bool,
    want_corr: bool,
    seed_hi: i32,
    seed_lo: i32,
) -> savvy::Result<Sexp> {
    if n < 1 {
        return Err(savvy::Error::new("n must be >= 1"));
    }
    let dim = parse_dim(d)?;
    let method = if onion {
        LkjMethod::Onion
    } else {
        LkjMethod::CVine
    };
    let seed = (((seed_hi as u32) as u64) << 32) | ((seed_lo as u32) as u64);
    let buf = rlkj_batch(
        n as usize,
        dim,
        eta,
        method,
        want_corr,
        MatrixOrder::ColMajor,
        seed,
    )
    .map_err(to_savvy_err)?;
    let mut out = OwnedRealSexp::new(buf.len())?;
    out.as_mut_slice().copy_from_slice(&buf);
    if n == 1 {
        let _ = out.set_dim(&[d, d]);
    } else {
        let _ = out.set_dim(&[d, d, n]);
    }
    Ok(out.into())
}

#[savvy]
pub struct LkjCVineFactor {
    inner: CVineFactor,
}

#[savvy]
impl LkjCVineFactor {
    pub fn build(
        mat: RealSexp,
        m: i32,
        max_rank: i32,
        lkj_eta: f64,
        is_cor: bool,
    ) -> savvy::Result<Self> {
        let dim = parse_dim(m)?;
        let rank = if max_rank < 1 { 1 } else { max_rank as usize };
        let inner = if is_cor {
            CVineFactor::from_corr_matrix(mat.as_slice(), dim, rank, lkj_eta, MatrixOrder::ColMajor)
        } else {
            CVineFactor::from_cov_matrix(mat.as_slice(), dim, rank, lkj_eta, MatrixOrder::ColMajor)
        }
        .map_err(to_savvy_err)?;
        Ok(Self { inner })
    }

    pub fn dim(&self) -> savvy::Result<Sexp> {
        Ok(savvy::OwnedIntegerSexp::try_from_scalar(self.inner.m as i32)?.into())
    }

    pub fn rank(&self) -> savvy::Result<Sexp> {
        Ok(savvy::OwnedIntegerSexp::try_from_scalar(self.inner.k as i32)?.into())
    }

    pub fn log_det(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_scalar(self.inner.log_det_corr())?.into())
    }

    pub fn solve(&self, rhs: RealSexp) -> savvy::Result<Sexp> {
        let sol = self
            .inner
            .solve_corr(rhs.as_slice())
            .map_err(to_savvy_err)?;
        Ok(OwnedRealSexp::try_from_slice(&sol)?.into())
    }

    pub fn matvec(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let mut out = vec![0.0_f64; self.inner.m];
        self.inner
            .matvec_corr(x.as_slice(), &mut out)
            .map_err(to_savvy_err)?;
        Ok(OwnedRealSexp::try_from_slice(&out)?.into())
    }

    pub fn dense_corr(&self) -> savvy::Result<Sexp> {
        let m = self.inner.m as i32;
        let r = self.inner.to_dense_corr(MatrixOrder::ColMajor);
        let mut out = OwnedRealSexp::new(r.len())?;
        out.as_mut_slice().copy_from_slice(&r);
        let _ = out.set_dim(&[m, m]);
        Ok(out.into())
    }
}

#[allow(dead_code)]
fn _keep_logical_import(_: OwnedLogicalSexp) {}
