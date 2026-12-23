use lkj_core::{
    JacobianTarget, LkjLink, MatrixOrder, cvine_cholesky_scratch, cvine_cholesky_vjp_scratch,
    cvine_log_jacobian, cvine_param_count,
};

#[test]
fn nostd_cvine_scratch_and_vjp_work_on_stack() {
    let d = 4usize;
    let m = cvine_param_count(d);
    assert_eq!(m, 6);

    let v = [-0.4, 0.25, 0.9, -0.5, 0.15, 0.35];
    let mut s_rem = [0.0; 4];
    let mut l_out = [0.0; 16];
    cvine_cholesky_scratch(
        &v,
        d,
        1.5,
        LkjLink::BetaPit,
        MatrixOrder::ColMajor,
        &mut s_rem,
        &mut l_out,
    )
    .expect("cvine_cholesky_scratch succeeds");

    for col in 0..d {
        let mut row_norm_sq = 0.0;
        for row in 0..=col {
            let val = l_out[row * d + col];
            row_norm_sq += val * val;
        }
        assert!((row_norm_sq - 1.0).abs() < 1e-12);
    }

    let lj = cvine_log_jacobian(&v, d, 1.5, LkjLink::BetaPit, JacobianTarget::CorrelationR)
        .expect("cvine_log_jacobian succeeds");
    assert!(lj.is_finite());

    let l_bar = [1.0; 16];
    let mut p_scr = [0.0; 6];
    let mut dp_scr = [0.0; 6];
    let mut s_hist = [0.0; 16];
    let mut v_bar = [0.0; 6];
    cvine_cholesky_vjp_scratch(
        &v,
        d,
        1.5,
        LkjLink::BetaPit,
        MatrixOrder::ColMajor,
        &l_bar,
        &mut p_scr,
        &mut dp_scr,
        &mut s_hist,
        &mut v_bar,
    )
    .expect("cvine_cholesky_vjp_scratch succeeds");

    for &g in &v_bar {
        assert!(g.is_finite());
    }
}
