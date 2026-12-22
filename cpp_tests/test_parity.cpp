#include "lkj.hpp"
#include "lkj_standalone.hpp"

#include <cassert>
#include <cmath>
#include <iostream>
#include <vector>

static double max_diff(const std::vector<double> &a, const std::vector<double> &b) {
    assert(a.size() == b.size());
    double md = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        md = std::max(md, std::abs(a[i] - b[i]));
    }
    return md;
}

int main() {
    const std::size_t d = 5;
    const double eta = 1.75;
    const std::vector<double> vc = {-0.5, 0.3, 1.1, -0.8, 0.1, 0.6, -0.2, 0.4, -0.9, 0.25};
    const std::vector<double> vo = {0.3, -0.2, 0.7, -0.5, 0.1, 0.4, -0.6, 0.8, -0.1, 0.2, -0.3, 0.5, 0.0};

    // 1. C-vine forward + inverse parity (BetaPit and TanhCpc)
    for (int lk = 0; lk < 2; ++lk) {
        const auto link_s = lk == 0 ? lkj::Link::BetaPit : lkj::Link::TanhCpc;
        const auto link_f = lk == 0 ? lkj::ffi::Link::BetaPit : lkj::ffi::Link::TanhCpc;

        auto r_s = lkj::lkj_transform(vc, d, eta, lkj::Method::CVine, link_s, true);
        auto r_f = lkj::ffi::transform(vc, d, eta, lkj::ffi::Method::CVine, link_f, true);
        assert(max_diff(r_s, r_f) < 1e-12);

        auto v_s = lkj::cvine_inverse(r_s, d, eta, link_s);
        auto v_f = lkj::ffi::cvine_inverse(r_f, d, eta, link_f);
        assert(max_diff(v_s, vc) < 1e-11);
        assert(max_diff(v_s, v_f) < 1e-12);

        const double lp_s = lkj::dlkj(r_s, d, eta);
        const double lp_f = lkj::ffi::dlkj(r_f, d, eta);
        assert(std::abs(lp_s - lp_f) < 1e-12);

        const double lj_s = lkj::cvine_log_jacobian(vc, d, eta, link_s);
        const double lj_f = lkj::ffi::cvine_log_jacobian(vc, d, eta, link_f);
        assert(std::abs(lj_s - lj_f) < 1e-12);
    }

    // 2. Onion forward + inverse parity
    auto ro_s = lkj::lkj_transform(vo, d, eta, lkj::Method::Onion, lkj::Link::BetaPit, true);
    auto ro_f = lkj::ffi::transform(vo, d, eta, lkj::ffi::Method::Onion, lkj::ffi::Link::BetaPit, true);
    assert(max_diff(ro_s, ro_f) < 1e-12);

    auto vo_inv_s = lkj::onion_inverse(ro_s, d, eta);
    auto vo_inv_f = lkj::ffi::onion_inverse(ro_f, d, eta);
    assert(max_diff(vo_inv_s, vo_inv_f) < 1e-12);
    auto ro_back = lkj::lkj_transform(vo_inv_s, d, eta, lkj::Method::Onion, lkj::Link::BetaPit, true);
    assert(max_diff(ro_s, ro_back) < 1e-12);

    // 3. VJP parity (C-vine and Onion)
    std::vector<double> l_bar(d * d, 0.0);
    for (std::size_t i = 0; i < d; ++i)
        for (std::size_t j = 0; j <= i; ++j)
            l_bar[i * d + j] = 0.1 * static_cast<double>(i + 1) - 0.05 * static_cast<double>(j);

    auto cvjp_s = lkj::cvine_vjp(vc, d, l_bar, eta);
    auto cvjp_f = lkj::ffi::cvine_vjp(vc, d, l_bar, eta);
    assert(max_diff(cvjp_s, cvjp_f) < 1e-12);

    auto ovjp_s = lkj::onion_vjp(vo, d, l_bar, eta);
    auto ovjp_f = lkj::ffi::onion_vjp(vo, d, l_bar, eta);
    assert(max_diff(ovjp_s, ovjp_f) < 1e-12);

    // 4. Batched rlkj + CVineFactor::solve_corr parity
    auto batch_s = lkj::rlkj(3, d, 2.0, lkj::Method::CVine, true, lkj::MatrixOrder::RowMajor, 77);
    auto batch_f = lkj::ffi::rlkj(3, d, 2.0, lkj::ffi::Method::CVine, true, false, 77);
    assert(max_diff(batch_s, batch_f) < 1e-12);

    std::vector<double> r0(batch_s.begin(), batch_s.begin() + static_cast<std::ptrdiff_t>(d * d));
    std::vector<double> rhs = {1.0, -0.5, 0.25, 0.8, -1.2};
    auto fac = lkj::CVineFactor::from_corr_matrix(r0, d, 4, 2.0);
    auto sol_s = fac.solve_corr(rhs);
    auto sol_f = lkj::ffi::cvine_factor_solve_corr(r0, d, 4, 2.0, rhs);
    assert(max_diff(sol_s, sol_f) < 1e-12);

    std::cout << "C++17 standalone vs Rust FFI parity OK (all < 1e-12)\n";
    return 0;
}
