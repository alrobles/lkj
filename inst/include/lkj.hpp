#ifndef LKJ_HPP
#define LKJ_HPP

#include "lkj.h"
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace lkj::ffi {

enum class Method : int32_t { CVine = 0, Onion = 1 };
enum class Link : int32_t { BetaPit = 0, TanhCpc = 1 };

inline void check_status(int32_t code, const char *fn) {
    if (code == LKJ_OK) return;
    if (code == LKJ_ERR_INVALID_DIM || code == LKJ_ERR_INVALID_ETA || code == LKJ_ERR_INVALID_LEN) {
        throw std::invalid_argument(std::string(fn) + " failed with code " + std::to_string(code));
    }
    throw std::runtime_error(std::string(fn) + " failed with code " + std::to_string(code));
}

inline std::vector<double> transform(
    const std::vector<double> &v, std::size_t d, double eta = 1.0,
    Method method = Method::CVine, Link link = Link::BetaPit,
    bool want_corr = true, bool col_major = false) {
    std::vector<double> out(d * d, 0.0);
    check_status(
        lkj_transform_f64(v.data(), v.size(), d, eta, static_cast<int32_t>(method),
                          static_cast<int32_t>(link), want_corr ? 1 : 0, col_major ? 1 : 0,
                          out.data()),
        "lkj_transform_f64");
    return out;
}

inline std::vector<double> cvine_inverse(
    const std::vector<double> &mat, std::size_t d, double eta = 1.0,
    Link link = Link::BetaPit, bool is_chol = false, bool col_major = false) {
    std::vector<double> out(d <= 1 ? 0 : d * (d - 1) / 2, 0.0);
    check_status(
        lkj_cvine_inverse_f64(mat.data(), d, eta, static_cast<int32_t>(link),
                              is_chol ? 1 : 0, col_major ? 1 : 0, out.data()),
        "lkj_cvine_inverse_f64");
    return out;
}

inline std::vector<double> onion_inverse(
    const std::vector<double> &mat, std::size_t d, double eta = 1.0,
    bool is_chol = false, bool col_major = false) {
    const std::size_t m = (d <= 1) ? 0 : (d == 2 ? 1 : d * (d + 1) / 2 - 2);
    std::vector<double> out(m, 0.0);
    check_status(
        lkj_onion_inverse_f64(mat.data(), d, eta, is_chol ? 1 : 0, col_major ? 1 : 0, out.data()),
        "lkj_onion_inverse_f64");
    return out;
}

inline double dlkj(const std::vector<double> &mat, std::size_t d, double eta = 1.0,
                   bool is_chol = false, bool col_major = false, bool log_density = true) {
    double val = 0.0;
    check_status(
        lkj_dlkj_f64(mat.data(), d, eta, is_chol ? 1 : 0, col_major ? 1 : 0,
                     log_density ? 1 : 0, &val),
        "lkj_dlkj_f64");
    return val;
}

inline double cvine_log_jacobian(
    const std::vector<double> &v, std::size_t d, double eta = 1.0,
    Link link = Link::BetaPit, bool target_chol = false) {
    double val = 0.0;
    check_status(
        lkj_cvine_log_jacobian_f64(v.data(), v.size(), d, eta, static_cast<int32_t>(link),
                                   target_chol ? 1 : 0, &val),
        "lkj_cvine_log_jacobian_f64");
    return val;
}

inline std::vector<double> cvine_vjp(
    const std::vector<double> &v, std::size_t d, const std::vector<double> &l_bar,
    double eta = 1.0, Link link = Link::BetaPit, bool col_major = false) {
    std::vector<double> out(d <= 1 ? 0 : d * (d - 1) / 2, 0.0);
    check_status(
        lkj_cvine_vjp_f64(v.data(), v.size(), d, eta, static_cast<int32_t>(link),
                          col_major ? 1 : 0, l_bar.data(), out.data()),
        "lkj_cvine_vjp_f64");
    return out;
}

inline std::vector<double> onion_vjp(
    const std::vector<double> &v, std::size_t d, const std::vector<double> &l_bar,
    double eta = 1.0, bool col_major = false) {
    const std::size_t m = (d <= 1) ? 0 : (d == 2 ? 1 : d * (d + 1) / 2 - 2);
    std::vector<double> out(m, 0.0);
    check_status(
        lkj_onion_vjp_f64(v.data(), v.size(), d, eta, col_major ? 1 : 0, l_bar.data(), out.data()),
        "lkj_onion_vjp_f64");
    return out;
}

inline std::vector<double> rlkj(
    std::size_t n, std::size_t d, double eta = 1.0, Method method = Method::CVine,
    bool want_corr = true, bool col_major = false, uint64_t seed = 1) {
    std::vector<double> out(n * d * d, 0.0);
    check_status(
        lkj_rlkj_batch_f64(n, d, eta, static_cast<int32_t>(method),
                           want_corr ? 1 : 0, col_major ? 1 : 0, seed, out.data()),
        "lkj_rlkj_batch_f64");
    return out;
}

inline std::vector<double> cvine_factor_solve_corr(
    const std::vector<double> &corr, std::size_t m, std::size_t max_rank,
    double lkj_eta, const std::vector<double> &rhs, bool col_major = false) {
    std::vector<double> out(m, 0.0);
    check_status(
        lkj_cvine_factor_solve_corr_f64(corr.data(), m, max_rank, lkj_eta,
                                        col_major ? 1 : 0, rhs.data(), out.data()),
        "lkj_cvine_factor_solve_corr_f64");
    return out;
}

} // namespace lkj::ffi

#endif // LKJ_HPP
