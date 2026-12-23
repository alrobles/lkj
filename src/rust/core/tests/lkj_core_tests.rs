#![cfg(feature = "std")]

use lkj_core::special::{lgamma, pbeta, pnorm, qbeta, qnorm};
use lkj_core::{
    CVineFactor, JacobianTarget, LkjLink, LkjMethod, MatrixOrder, chol_corr_lower, chol_to_corr,
    cvine_cholesky_into, cvine_cholesky_vjp, cvine_inverse_from_chol, cvine_inverse_from_corr,
    cvine_log_jacobian, cvine_param_count, dlkj_from_chol, dlkj_from_corr, generate_lkj_single,
    lkj_log_norm_const, lkj_transform, onion_cholesky_into, onion_cholesky_vjp,
    onion_inverse_from_corr, onion_param_count, rlkj_batch,
};
use std::f64::consts::PI;

#[test]
fn special_functions_round_trip_and_extremes() {
    assert!((lgamma(1.0) - 0.0).abs() < 1e-15);
    assert!((lgamma(0.5) - 0.5 * PI.ln()).abs() < 1e-15);
    assert!((lgamma(6.0) - 120.0_f64.ln()).abs() < 1e-14);

    for &u in &[
        1e-12,
        1e-6,
        0.01,
        0.25,
        0.5,
        0.75,
        0.99,
        1.0 - 1e-6,
        1.0 - 1e-12,
    ] {
        let z = qnorm(u);
        let u_back = pnorm(z);
        assert!((u_back - u).abs() < 1e-13, "u={u}, z={z}, back={u_back}");
    }

    let shapes = [0.25, 0.5, 1.0, 2.5, 15.0, 80.0];
    let probs = [
        1e-10,
        1e-4,
        0.05,
        0.3,
        0.5,
        0.7,
        0.95,
        1.0 - 1e-4,
        1.0 - 1e-10,
    ];
    for &a in &shapes {
        for &b in &shapes {
            for &u in &probs {
                if (1.0_f64 - u).powf(1.0 / b) < 1e-13 {
                    // Near x -> 1, (1 - x) ~ (1 - u)^(1/b) approaches f64 ULP at 1.0.
                    continue;
                }
                let x = qbeta(u, a, b);
                let u_back = pbeta(x, a, b);
                let tol = if 1.0 - x < 1e-6 {
                    1e-10
                } else if !(1e-8..=1.0 - 1e-8).contains(&u) {
                    1e-11
                } else {
                    1e-12
                };
                assert!(
                    (u_back - u).abs() < tol,
                    "a={a}, b={b}, u={u}, x={x}, back={u_back}"
                );
            }
        }
    }
}

fn cvine_yule_kendall_ref(v: &[f64], d: usize, eta: f64) -> Vec<f64> {
    let mut p = vec![0.0; d * d];
    let mut idx = 0;
    for k in 0..(d - 1) {
        let phi_k = eta + 0.5 * ((d - k - 2) as f64);
        for ell in (k + 1)..d {
            let u = lkj_core::special::sigmoid_clamped(v[idx]);
            idx += 1;
            p[k * d + ell] = (2.0 * qbeta(u, phi_k, phi_k) - 1.0).clamp(-1.0 + 1e-15, 1.0 - 1e-15);
        }
    }
    let mut l = vec![0.0; d * d];
    for i in 0..d {
        l[i * d + i] = 1.0;
    }
    for j in 1..d {
        let mut r = vec![0.0; j];
        r[0] = p[j];
        for i in 1..j {
            let mut rij = p[i * d + j];
            for m in (0..i).rev() {
                let rim = p[m * d + i];
                let rjm = p[m * d + j];
                rij = rij * ((1.0 - rim * rim) * (1.0 - rjm * rjm)).max(0.0).sqrt() + rim * rjm;
            }
            r[i] = rij;
        }
        let mut g = vec![0.0; j];
        for i in 0..j {
            let mut s = r[i];
            for k in 0..i {
                s -= l[i * d + k] * g[k];
            }
            g[i] = s / l[i * d + i];
            l[j * d + i] = g[i];
        }
        let norm2: f64 = g.iter().map(|x| x * x).sum();
        l[j * d + j] = (1.0 - norm2).max(0.0).sqrt();
    }
    l
}

#[test]
fn cvine_matches_yule_kendall_and_round_trips() {
    for d in 2..=8 {
        let m = cvine_param_count(d);
        let v: Vec<f64> = (0..m)
            .map(|i| 0.35 * ((i as f64) - 0.5 * (m as f64)))
            .collect();
        for &eta in &[0.7, 1.0, 2.5] {
            let l_ref = cvine_yule_kendall_ref(&v, d, eta);
            let mut l_fast = vec![0.0; d * d];
            cvine_cholesky_into(
                &v,
                d,
                eta,
                LkjLink::BetaPit,
                MatrixOrder::RowMajor,
                &mut l_fast,
            )
            .unwrap();
            for (a, b) in l_ref.iter().zip(l_fast.iter()) {
                assert!((a - b).abs() < 1e-13, "d={d} eta={eta}: {a} vs {b}");
            }

            let v_from_l =
                cvine_inverse_from_chol(&l_fast, d, eta, LkjLink::BetaPit, MatrixOrder::RowMajor)
                    .unwrap();
            for (a, b) in v.iter().zip(v_from_l.iter()) {
                assert!((a - b).abs() < 1e-11, "v->L->v d={d}: {a} vs {b}");
            }

            let r = lkj_transform(
                &v,
                d,
                eta,
                LkjMethod::CVine,
                LkjLink::BetaPit,
                true,
                MatrixOrder::ColMajor,
            )
            .unwrap();
            let v_from_r =
                cvine_inverse_from_corr(&r, d, eta, LkjLink::BetaPit, MatrixOrder::ColMajor)
                    .unwrap();
            for (a, b) in v.iter().zip(v_from_r.iter()) {
                assert!((a - b).abs() < 1e-11, "v->R->v d={d}: {a} vs {b}");
            }
        }
    }
}

#[test]
fn onion_forward_and_canonical_inverse_round_trip() {
    for d in 2..=7 {
        let m = onion_param_count(d);
        let v: Vec<f64> = (0..m).map(|i| 0.25 * (((i % 5) as f64) - 2.0)).collect();
        let r = lkj_transform(
            &v,
            d,
            1.8,
            LkjMethod::Onion,
            LkjLink::BetaPit,
            true,
            MatrixOrder::RowMajor,
        )
        .unwrap();
        let v_inv = onion_inverse_from_corr(&r, d, 1.8, MatrixOrder::RowMajor).unwrap();
        let r_back = lkj_transform(
            &v_inv,
            d,
            1.8,
            LkjMethod::Onion,
            LkjLink::BetaPit,
            true,
            MatrixOrder::RowMajor,
        )
        .unwrap();
        for (a, b) in r.iter().zip(r_back.iter()) {
            assert!((a - b).abs() < 1e-12, "onion R->v->R d={d}: {a} vs {b}");
        }
    }
}

#[test]
fn dlkj_and_cvine_log_jacobian_integrate_to_one() {
    assert!((lkj_log_norm_const(3, 1.0).unwrap() - (2.0 / (PI * PI)).ln()).abs() < 1e-14);

    // 1D quadrature for d=2 across links and eta
    let n_pts = 800;
    let lo = -20.0_f64;
    let hi = 20.0_f64;
    let h = (hi - lo) / (n_pts as f64);
    for link in [LkjLink::BetaPit, LkjLink::TanhCpc] {
        for &eta in &[0.7, 1.0, 2.5] {
            let mut integral = 0.0;
            for i in 0..n_pts {
                let v = [lo + (i as f64 + 0.5) * h];
                let r = lkj_transform(
                    &v,
                    2,
                    eta,
                    LkjMethod::CVine,
                    link,
                    true,
                    MatrixOrder::RowMajor,
                )
                .unwrap();
                let lp = dlkj_from_corr(&r, 2, eta, MatrixOrder::RowMajor, true).unwrap();
                let lj =
                    cvine_log_jacobian(&v, 2, eta, link, JacobianTarget::CorrelationR).unwrap();
                integral += (lp + lj).exp() * h;
            }
            assert!(
                (integral - 1.0).abs() < 1e-5,
                "link={link:?} eta={eta} int={integral}"
            );
        }
    }

    // Check R_tril vs L_tril density consistency at d=4
    let v4 = vec![-0.4, 0.2, 0.7, -0.3, 0.5, -0.1];
    let l4 = lkj_transform(
        &v4,
        4,
        1.5,
        LkjMethod::CVine,
        LkjLink::TanhCpc,
        false,
        MatrixOrder::ColMajor,
    )
    .unwrap();
    let r4 = lkj_transform(
        &v4,
        4,
        1.5,
        LkjMethod::CVine,
        LkjLink::TanhCpc,
        true,
        MatrixOrder::ColMajor,
    )
    .unwrap();
    let lp_l = dlkj_from_chol(&l4, 4, 1.5, MatrixOrder::ColMajor, true).unwrap();
    let lp_r = dlkj_from_corr(&r4, 4, 1.5, MatrixOrder::ColMajor, true).unwrap();
    assert!((lp_l - lp_r).abs() < 1e-13);
}

#[test]
fn cvine_and_onion_vjp_match_finite_differences_above_32() {
    let eps = 1.0e-6;
    for &d in &[2usize, 5usize, 40usize] {
        let m_c = cvine_param_count(d);
        let v_c: Vec<f64> = (0..m_c).map(|i| 0.05 * (((i % 7) as f64) - 3.0)).collect();
        let l_bar: Vec<f64> = (0..(d * d))
            .map(|i| {
                if i / d >= i % d {
                    0.1 * (((i % 11) as f64) - 5.0)
                } else {
                    0.0
                }
            })
            .collect();

        for link in [LkjLink::BetaPit, LkjLink::TanhCpc] {
            let mut v_bar = vec![0.0; m_c];
            cvine_cholesky_vjp(
                &v_c,
                d,
                1.5,
                link,
                MatrixOrder::RowMajor,
                &l_bar,
                &mut v_bar,
            )
            .unwrap();

            // Check a deterministic sample of coordinates (all for d <= 5, stride for d = 40)
            let step = if d <= 5 { 1 } else { 31 };
            let mut l_p = vec![0.0; d * d];
            let mut l_m = vec![0.0; d * d];
            let mut vp = v_c.clone();
            let mut vm = v_c.clone();
            for idx in (0..m_c).step_by(step) {
                vp[idx] = v_c[idx] + eps;
                vm[idx] = v_c[idx] - eps;
                cvine_cholesky_into(&vp, d, 1.5, link, MatrixOrder::RowMajor, &mut l_p).unwrap();
                cvine_cholesky_into(&vm, d, 1.5, link, MatrixOrder::RowMajor, &mut l_m).unwrap();
                let fd: f64 = l_p
                    .iter()
                    .zip(l_m.iter())
                    .zip(l_bar.iter())
                    .map(|((&a, &b), &w)| (a - b) * w)
                    .sum::<f64>()
                    / (2.0 * eps);
                vp[idx] = v_c[idx];
                vm[idx] = v_c[idx];
                assert!(
                    (v_bar[idx] - fd).abs() < 1e-6 * (1.0 + fd.abs()),
                    "cvine vjp d={d} idx={idx} link={link:?}: analytic={} vs fd={fd}",
                    v_bar[idx]
                );
            }
        }
    }

    for &d in &[2usize, 5usize, 18usize] {
        let m_o = onion_param_count(d);
        let v_o: Vec<f64> = (0..m_o).map(|i| 0.08 * (((i % 5) as f64) - 2.0)).collect();
        let l_bar: Vec<f64> = (0..(d * d))
            .map(|i| {
                if i / d >= i % d {
                    0.12 * (((i % 9) as f64) - 4.0)
                } else {
                    0.0
                }
            })
            .collect();
        let mut v_bar = vec![0.0; m_o];
        onion_cholesky_vjp(&v_o, d, 1.7, MatrixOrder::ColMajor, &l_bar, &mut v_bar).unwrap();
        let step = if d <= 5 { 1 } else { 11 };
        let mut l_p = vec![0.0; d * d];
        let mut l_m = vec![0.0; d * d];
        let mut vp = v_o.clone();
        let mut vm = v_o.clone();
        for idx in (0..m_o).step_by(step) {
            vp[idx] = v_o[idx] + eps;
            vm[idx] = v_o[idx] - eps;
            onion_cholesky_into(&vp, d, 1.7, MatrixOrder::ColMajor, &mut l_p).unwrap();
            onion_cholesky_into(&vm, d, 1.7, MatrixOrder::ColMajor, &mut l_m).unwrap();
            let fd: f64 = l_p
                .iter()
                .zip(l_m.iter())
                .zip(l_bar.iter())
                .map(|((&a, &b), &w)| (a - b) * w)
                .sum::<f64>()
                / (2.0 * eps);
            vp[idx] = v_o[idx];
            vm[idx] = v_o[idx];
            assert!(
                (v_bar[idx] - fd).abs() < 1e-6 * (1.0 + fd.abs()),
                "onion vjp d={d} idx={idx}: analytic={} vs fd={fd}",
                v_bar[idx]
            );
        }
    }
}

#[test]
fn cvine_factor_solve_matvec_and_batch_sampling() {
    let batch = rlkj_batch(
        4,
        10,
        2.0,
        LkjMethod::CVine,
        true,
        MatrixOrder::RowMajor,
        42,
    )
    .unwrap();
    assert_eq!(batch.len(), 4 * 100);
    let r = &batch[0..100];

    let fac = CVineFactor::from_corr_matrix(r, 10, 6, 2.0, MatrixOrder::RowMajor).unwrap();
    let rhs: Vec<f64> = (0..10).map(|i| ((i as f64) - 4.0) * 0.3).collect();
    let sol = fac.solve_corr(&rhs).unwrap();
    let mut prod = vec![0.0; 10];
    fac.matvec_corr(&sol, &mut prod).unwrap();
    for (a, b) in prod.iter().zip(rhs.iter()) {
        assert!((a - b).abs() < 1e-11);
    }

    let dense = fac.to_dense_corr(MatrixOrder::RowMajor);
    let l = chol_corr_lower(&dense, 10, MatrixOrder::RowMajor).unwrap();
    let ld_chol: f64 = (0..10).map(|i| 2.0 * l[i * 10 + i].ln()).sum();
    assert!((fac.log_det_corr() - ld_chol).abs() < 1e-11);

    let single = generate_lkj_single(6, 1.5, LkjMethod::Onion, MatrixOrder::ColMajor, 9).unwrap();
    let mut r_check = vec![0.0; 36];
    chol_to_corr(&single.cholesky, 6, MatrixOrder::ColMajor, &mut r_check).unwrap();
    for (a, b) in single.cor.iter().zip(r_check.iter()) {
        assert!((a - b).abs() < 1e-13);
    }
}
