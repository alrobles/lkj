#ifndef LKJ_DETAIL_VINES_HPP
#define LKJ_DETAIL_VINES_HPP

#include "detail_special.hpp"

namespace lkj {

inline std::size_t cvine_param_count(std::size_t d) { return d <= 1 ? 0 : d * (d - 1) / 2; }
inline std::size_t onion_param_count(std::size_t d) {
    return d <= 1 ? 0 : (d == 2 ? 1 : d * (d + 1) / 2 - 2);
}

inline std::vector<double> chol_corr_lower(
    const double *r, std::size_t r_len, std::size_t d, MatrixOrder order = MatrixOrder::RowMajor) {
    if (d == 0) throw std::invalid_argument("d must be >= 1");
    if (r_len != d * d) throw std::invalid_argument("matrix length mismatch");
    for (std::size_t i = 0; i < d; ++i) {
        const double diag = r[detail::mat_idx(i, i, d, order)];
        if (!std::isfinite(diag) || std::abs(diag - 1.0) > 1.0e-8)
            throw std::runtime_error("unit diagonal required");
        for (std::size_t j = 0; j < i; ++j) {
            const double rij = r[detail::mat_idx(i, j, d, order)];
            const double rji = r[detail::mat_idx(j, i, d, order)];
            if (!std::isfinite(rij) || !std::isfinite(rji) || std::abs(rij - rji) > 1.0e-8)
                throw std::runtime_error("matrix must be symmetric");
        }
    }
    std::vector<double> l(d * d, 0.0);
    for (std::size_t i = 0; i < d; ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            double s = r[detail::mat_idx(i, j, d, order)];
            for (std::size_t k = 0; k < j; ++k) s -= l[i * d + k] * l[j * d + k];
            if (i == j) {
                if (!std::isfinite(s) || s <= 1.0e-15) throw std::runtime_error("matrix not PD");
                l[i * d + j] = std::sqrt(s);
            } else {
                l[i * d + j] = s / l[j * d + j];
            }
        }
    }
    return l;
}

inline std::vector<double> chol_to_corr(
    const std::vector<double> &l, std::size_t d, MatrixOrder order = MatrixOrder::RowMajor) {
    if (d == 0 || l.size() != d * d) throw std::invalid_argument("invalid Cholesky dimensions");
    std::vector<double> r(d * d, 0.0);
    for (std::size_t i = 0; i < d; ++i) {
        r[detail::mat_idx(i, i, d, order)] = 1.0;
        for (std::size_t j = 0; j < i; ++j) {
            double sum = 0.0;
            for (std::size_t k = 0; k <= j; ++k)
                sum += l[detail::mat_idx(i, k, d, order)] * l[detail::mat_idx(j, k, d, order)];
            r[detail::mat_idx(i, j, d, order)] = sum;
            r[detail::mat_idx(j, i, d, order)] = sum;
        }
    }
    return r;
}

inline double lkj_log_norm_const(std::size_t d, double eta = 1.0) {
    detail::validate_d_eta(d, eta);
    if (d == 1) return 0.0;
    double ln_c = 0.0;
    for (std::size_t k = 0; k + 1 < d; ++k) {
        const double phi_k = eta + 0.5 * static_cast<double>(d - k - 2);
        const double mult = static_cast<double>(d - 1 - k);
        const double ln_b = 2.0 * std::lgamma(phi_k) - std::lgamma(2.0 * phi_k);
        ln_c += mult * ((1.0 - 2.0 * phi_k) * detail::LN_2 - ln_b);
    }
    return ln_c;
}

inline double dlkj(const std::vector<double> &mat, std::size_t d, double eta = 1.0,
                   bool is_chol = false, MatrixOrder order = MatrixOrder::RowMajor,
                   bool log_density = true) {
    detail::validate_d_eta(d, eta);
    if (mat.size() != d * d) throw std::invalid_argument("matrix length mismatch");
    double log_det = 0.0;
    if (is_chol) {
        for (std::size_t i = 0; i < d; ++i) {
            const double diag = mat[detail::mat_idx(i, i, d, order)];
            if (!std::isfinite(diag) || diag <= 0.0) throw std::runtime_error("matrix not PD");
            double n2 = diag * diag;
            for (std::size_t k = 0; k < i; ++k) {
                const double v = mat[detail::mat_idx(i, k, d, order)];
                n2 += v * v;
            }
            if (std::abs(n2 - 1.0) > 1.0e-7) throw std::runtime_error("unit row norm required");
            log_det += 2.0 * std::log(diag);
        }
    } else {
        auto l = chol_corr_lower(mat.data(), mat.size(), d, order);
        for (std::size_t i = 0; i < d; ++i) log_det += 2.0 * std::log(l[i * d + i]);
    }
    const double lp = lkj_log_norm_const(d, eta) + (eta - 1.0) * log_det;
    return log_density ? lp : std::exp(lp);
}

namespace detail {
inline std::pair<double, double> partial_from_v(double v, double phi_k, Link link) {
    if (link == Link::TanhCpc) {
        const double p = clamp_val(std::tanh(v), -1.0 + EPS_OPEN, 1.0 - EPS_OPEN);
        return {p, std::max(0.0, 1.0 - p * p)};
    }
    const double u = sigmoid_clamped(v);
    const double x = qbeta(u, phi_k, phi_k);
    const double p = clamp_val(2.0 * x - 1.0, -1.0 + EPS_OPEN, 1.0 - EPS_OPEN);
    double dp_dv = 0.0;
    if (u > EPS_UNIT && u < 1.0 - EPS_UNIT) {
        const double xc = clamp_val(x, EPS_OPEN, 1.0 - EPS_OPEN);
        const double dx_du = std::exp(
            lbeta(phi_k, phi_k) - (phi_k - 1.0) * std::log(xc) - (phi_k - 1.0) * std::log1p(-xc));
        dp_dv = 2.0 * dx_du * u * (1.0 - u);
    }
    return {p, dp_dv};
}
inline double v_from_partial(double p, double phi_k, Link link) {
    const double pc = clamp_val(p, -1.0 + EPS_OPEN, 1.0 - EPS_OPEN);
    if (link == Link::TanhCpc) return 0.5 * std::log((1.0 + pc) / (1.0 - pc));
    return logit_clamped(pbeta(0.5 * (pc + 1.0), phi_k, phi_k));
}
} // namespace detail

inline std::vector<double> cvine_cholesky(
    const std::vector<double> &v, std::size_t d, double eta = 1.0,
    Link link = Link::BetaPit, MatrixOrder order = MatrixOrder::RowMajor) {
    detail::validate_d_eta(d, eta);
    if (v.size() != cvine_param_count(d)) throw std::invalid_argument("invalid v length");
    std::vector<double> l(d * d, 0.0);
    if (d == 1) { l[0] = 1.0; return l; }
    std::vector<double> s_rem(d, 1.0);
    std::size_t idx = 0;
    for (std::size_t k = 0; k + 1 < d; ++k) {
        const double phi_k = eta + 0.5 * static_cast<double>(d - k - 2);
        l[detail::mat_idx(k, k, d, order)] = s_rem[k];
        for (std::size_t j = k + 1; j < d; ++j) {
            const auto [p, _] = detail::partial_from_v(v[idx++], phi_k, link);
            l[detail::mat_idx(j, k, d, order)] = p * s_rem[j];
            s_rem[j] *= std::sqrt(std::max(1.0e-30, 1.0 - p * p));
        }
    }
    l[detail::mat_idx(d - 1, d - 1, d, order)] = s_rem[d - 1];
    return l;
}

inline std::vector<double> onion_cholesky(
    const std::vector<double> &v, std::size_t d, double eta = 1.0,
    MatrixOrder order = MatrixOrder::RowMajor) {
    detail::validate_d_eta(d, eta);
    if (v.size() != onion_param_count(d)) throw std::invalid_argument("invalid v length");
    std::vector<double> l(d * d, 0.0);
    l[detail::mat_idx(0, 0, d, order)] = 1.0;
    if (d == 1) return l;
    double beta = eta + 0.5 * static_cast<double>(d - 2);
    const double r12 = detail::clamp_val(
        2.0 * detail::qbeta(detail::sigmoid_clamped(v[0]), beta, beta) - 1.0,
        -1.0 + detail::EPS_OPEN, 1.0 - detail::EPS_OPEN);
    l[detail::mat_idx(1, 0, d, order)] = r12;
    l[detail::mat_idx(1, 1, d, order)] = std::sqrt(std::max(0.0, 1.0 - r12 * r12));
    if (d == 2) return l;
    std::size_t idx = 1;
    std::vector<double> z_buf;
    z_buf.reserve(d);
    for (std::size_t k = 2; k < d; ++k) {
        beta -= 0.5;
        const double y = detail::clamp_val(
            detail::qbeta(detail::sigmoid_clamped(v[idx++]), 0.5 * static_cast<double>(k), beta),
            detail::EPS_OPEN, 1.0 - detail::EPS_OPEN);
        z_buf.clear();
        double norm2 = 0.0;
        for (std::size_t i = 0; i < k; ++i) {
            const double z = detail::qnorm(detail::sigmoid_clamped(v[idx++]));
            norm2 += z * z;
            z_buf.push_back(z);
        }
        const double norm = std::sqrt(norm2), sqrt_y = std::sqrt(y);
        if (norm < 1.0e-12) l[detail::mat_idx(k, 0, d, order)] = sqrt_y;
        else {
            const double sc = sqrt_y / norm;
            for (std::size_t j = 0; j < k; ++j) l[detail::mat_idx(k, j, d, order)] = sc * z_buf[j];
        }
        l[detail::mat_idx(k, k, d, order)] = std::sqrt(std::max(0.0, 1.0 - y));
    }
    return l;
}

inline std::vector<double> lkj_transform(
    const std::vector<double> &v, std::size_t d, double eta = 1.0,
    Method method = Method::CVine, Link link = Link::BetaPit,
    bool want_corr = true, MatrixOrder order = MatrixOrder::RowMajor) {
    auto l = (method == Method::CVine) ? cvine_cholesky(v, d, eta, link, order)
                                       : onion_cholesky(v, d, eta, order);
    return want_corr ? chol_to_corr(l, d, order) : l;
}

inline std::vector<double> cvine_inverse(
    const std::vector<double> &mat, std::size_t d, double eta = 1.0,
    Link link = Link::BetaPit, bool is_chol = false, MatrixOrder order = MatrixOrder::RowMajor) {
    detail::validate_d_eta(d, eta);
    if (d == 1) return {};
    std::vector<double> l_storage;
    const double *l_ptr = mat.data();
    MatrixOrder l_ord = order;
    if (!is_chol) {
        l_storage = chol_corr_lower(mat.data(), mat.size(), d, order);
        l_ptr = l_storage.data();
        l_ord = MatrixOrder::RowMajor;
    }
    std::vector<double> v;
    v.reserve(cvine_param_count(d));
    std::vector<double> s_rem(d, 1.0);
    for (std::size_t k = 0; k + 1 < d; ++k) {
        const double phi_k = eta + 0.5 * static_cast<double>(d - k - 2);
        for (std::size_t j = k + 1; j < d; ++j) {
            const double ljk = l_ptr[detail::mat_idx(j, k, d, l_ord)];
            const double p = (s_rem[j] > 1.0e-15)
                ? detail::clamp_val(ljk / s_rem[j], -1.0 + detail::EPS_OPEN, 1.0 - detail::EPS_OPEN)
                : 0.0;
            s_rem[j] *= std::sqrt(std::max(1.0e-30, 1.0 - p * p));
            v.push_back(detail::v_from_partial(p, phi_k, link));
        }
    }
    return v;
}

inline std::vector<double> onion_inverse(
    const std::vector<double> &mat, std::size_t d, double eta = 1.0,
    bool is_chol = false, MatrixOrder order = MatrixOrder::RowMajor) {
    detail::validate_d_eta(d, eta);
    if (d == 1) return {};
    std::vector<double> l_storage;
    const double *l_ptr = mat.data();
    MatrixOrder l_ord = order;
    if (!is_chol) {
        l_storage = chol_corr_lower(mat.data(), mat.size(), d, order);
        l_ptr = l_storage.data();
        l_ord = MatrixOrder::RowMajor;
    }
    std::vector<double> v;
    v.reserve(onion_param_count(d));
    double beta = eta + 0.5 * static_cast<double>(d - 2);
    const double r12 = detail::clamp_val(l_ptr[detail::mat_idx(1, 0, d, l_ord)],
                                         -1.0 + detail::EPS_OPEN, 1.0 - detail::EPS_OPEN);
    v.push_back(detail::logit_clamped(detail::pbeta(0.5 * (r12 + 1.0), beta, beta)));
    if (d == 2) return v;
    for (std::size_t k = 2; k < d; ++k) {
        beta -= 0.5;
        double sum_sq = 0.0;
        for (std::size_t j = 0; j < k; ++j) {
            const double val = l_ptr[detail::mat_idx(k, j, d, l_ord)];
            sum_sq += val * val;
        }
        const double y = detail::clamp_val(sum_sq, detail::EPS_OPEN, 1.0 - detail::EPS_OPEN);
        v.push_back(detail::logit_clamped(detail::pbeta(y, 0.5 * static_cast<double>(k), beta)));
        const double inv_sy = (sum_sq > 1.0e-24) ? (1.0 / std::sqrt(sum_sq)) : 0.0;
        for (std::size_t j = 0; j < k; ++j) {
            const double uj = (inv_sy > 0.0) ? (l_ptr[detail::mat_idx(k, j, d, l_ord)] * inv_sy)
                                             : (j == 0 ? 1.0 : 0.0);
            v.push_back(detail::logit_clamped(detail::pnorm(uj)));
        }
    }
    return v;
}

inline double cvine_log_jacobian(
    const std::vector<double> &v, std::size_t d, double eta = 1.0,
    Link link = Link::BetaPit, JacobianTarget target = JacobianTarget::CorrelationR) {
    detail::validate_d_eta(d, eta);
    if (v.size() != cvine_param_count(d)) throw std::invalid_argument("invalid v length");
    if (d == 1) return 0.0;
    double log_jac = 0.0;
    std::size_t idx = 0;
    for (std::size_t k = 0; k + 1 < d; ++k) {
        const double phi_k = eta + 0.5 * static_cast<double>(d - k - 2);
        const double lb = detail::lbeta(phi_k, phi_k);
        for (std::size_t j = k + 1; j < d; ++j) {
            const double vi = v[idx++];
            double p = 0.0, ln_d = 0.0;
            if (link == Link::BetaPit) {
                const double u = detail::sigmoid_clamped(vi);
                const double x = detail::clamp_val(detail::qbeta(u, phi_k, phi_k),
                                                   detail::EPS_OPEN, 1.0 - detail::EPS_OPEN);
                p = detail::clamp_val(2.0 * x - 1.0, -1.0 + detail::EPS_OPEN, 1.0 - detail::EPS_OPEN);
                ln_d = detail::LN_2 + lb - (phi_k - 1.0) * (std::log(x) + std::log1p(-x))
                     + std::log(u) + std::log(1.0 - u);
            } else {
                p = detail::clamp_val(std::tanh(vi), -1.0 + detail::EPS_OPEN, 1.0 - detail::EPS_OPEN);
                ln_d = std::log(std::max(1.0e-30, 1.0 - p * p));
            }
            const double mult = (target == JacobianTarget::CorrelationR)
                ? 0.5 * static_cast<double>(d - 2 - k) : 0.5 * static_cast<double>(j - 1 - k);
            log_jac += ln_d + mult * std::log(std::max(1.0e-30, 1.0 - p * p));
        }
    }
    return log_jac;
}

inline std::vector<double> cvine_vjp(
    const std::vector<double> &v, std::size_t d, const std::vector<double> &l_bar,
    double eta = 1.0, Link link = Link::BetaPit, MatrixOrder order = MatrixOrder::RowMajor) {
    detail::validate_d_eta(d, eta);
    const std::size_t m = cvine_param_count(d);
    if (v.size() != m || l_bar.size() != d * d) throw std::invalid_argument("invalid VJP dimensions");
    std::vector<double> v_bar(m, 0.0);
    if (d == 1) return v_bar;
    std::vector<double> p_vals(m, 0.0), dp_dv(m, 0.0), s_hist(d * d, 1.0);
    std::vector<std::size_t> edge_idx(d * d, 0);
    std::size_t idx = 0;
    for (std::size_t k = 0; k + 1 < d; ++k) {
        const double phi_k = eta + 0.5 * static_cast<double>(d - k - 2);
        for (std::size_t j = k + 1; j < d; ++j) {
            const auto [p, deriv] = detail::partial_from_v(v[idx], phi_k, link);
            p_vals[idx] = p; dp_dv[idx] = deriv; edge_idx[j * d + k] = idx++;
            s_hist[j * d + k + 1] = s_hist[j * d + k] * std::sqrt(std::max(1.0e-30, 1.0 - p * p));
        }
    }
    for (std::size_t j = 1; j < d; ++j) {
        double s_bar = l_bar[detail::mat_idx(j, j, d, order)];
        for (std::size_t kk = j; kk > 0; --kk) {
            const std::size_t k = kk - 1, e = edge_idx[j * d + k];
            const double p = p_vals[e], c = std::sqrt(std::max(1.0e-30, 1.0 - p * p));
            const double ljk_bar = l_bar[detail::mat_idx(j, k, d, order)];
            const double p_bar = s_hist[j * d + k] * (ljk_bar - s_bar * (p / c));
            s_bar = ljk_bar * p + s_bar * c;
            v_bar[e] = p_bar * dp_dv[e];
        }
    }
    return v_bar;
}

inline std::vector<double> onion_vjp(
    const std::vector<double> &v, std::size_t d, const std::vector<double> &l_bar,
    double eta = 1.0, MatrixOrder order = MatrixOrder::RowMajor) {
    detail::validate_d_eta(d, eta);
    const std::size_t m = onion_param_count(d);
    if (v.size() != m || l_bar.size() != d * d) throw std::invalid_argument("invalid VJP dimensions");
    std::vector<double> v_bar(m, 0.0);
    if (d == 1) return v_bar;
    double beta = eta + 0.5 * static_cast<double>(d - 2);
    const double u0 = detail::sigmoid_clamped(v[0]), x0 = detail::qbeta(u0, beta, beta);
    const double r12 = detail::clamp_val(2.0 * x0 - 1.0, -1.0 + detail::EPS_OPEN, 1.0 - detail::EPS_OPEN);
    const double l11 = std::sqrt(std::max(1.0e-30, 1.0 - r12 * r12));
    double dr_dv0 = 0.0;
    if (u0 > detail::EPS_UNIT && u0 < 1.0 - detail::EPS_UNIT) {
        const double xc = detail::clamp_val(x0, detail::EPS_OPEN, 1.0 - detail::EPS_OPEN);
        const double dx = std::exp(detail::lbeta(beta, beta) - (beta - 1.0) * (std::log(xc) + std::log1p(-xc)));
        dr_dv0 = 2.0 * dx * u0 * (1.0 - u0);
    }
    v_bar[0] = (l_bar[detail::mat_idx(1, 0, d, order)] - l_bar[detail::mat_idx(1, 1, d, order)] * (r12 / l11)) * dr_dv0;
    if (d == 2) return v_bar;
    std::size_t idx = 1;
    std::vector<double> zb, ub;
    for (std::size_t k = 2; k < d; ++k) {
        beta -= 0.5;
        const std::size_t idx_y = idx++;
        const double a = 0.5 * static_cast<double>(k), u_y = detail::sigmoid_clamped(v[idx_y]);
        const double y = detail::clamp_val(detail::qbeta(u_y, a, beta), detail::EPS_OPEN, 1.0 - detail::EPS_OPEN);
        zb.clear(); ub.clear();
        double norm2 = 0.0;
        for (std::size_t i = 0; i < k; ++i) {
            const double uz = detail::sigmoid_clamped(v[idx++]), z = detail::qnorm(uz);
            ub.push_back(uz); zb.push_back(z); norm2 += z * z;
        }
        const double norm = std::sqrt(norm2), sy = std::sqrt(y), s1y = std::sqrt(std::max(1.0e-30, 1.0 - y));
        double dot_uu = 0.0, y_bar = -l_bar[detail::mat_idx(k, k, d, order)] / (2.0 * s1y);
        for (std::size_t j = 0; j < k; ++j) {
            const double uj = (norm < 1.0e-12) ? (j == 0 ? 1.0 : 0.0) : (zb[j] / norm);
            const double lb = l_bar[detail::mat_idx(k, j, d, order)];
            y_bar += lb * uj / (2.0 * sy);
            dot_uu += uj * (sy * lb);
        }
        if (u_y > detail::EPS_UNIT && u_y < 1.0 - detail::EPS_UNIT) {
            const double dy = std::exp(detail::lbeta(a, beta) - (a - 1.0) * std::log(y) - (beta - 1.0) * std::log1p(-y));
            v_bar[idx_y] = y_bar * dy * u_y * (1.0 - u_y);
        }
        if (norm >= 1.0e-12) {
            for (std::size_t j = 0; j < k; ++j) {
                const double uz = ub[j];
                if (uz > detail::EPS_UNIT && uz < 1.0 - detail::EPS_UNIT) {
                    const double uj = zb[j] / norm, ubar_j = sy * l_bar[detail::mat_idx(k, j, d, order)];
                    const double zbar_j = (ubar_j - dot_uu * uj) / norm;
                    const double pdf_z = std::max(1.0e-300, detail::INV_SQRT_2PI * std::exp(-0.5 * zb[j] * zb[j]));
                    v_bar[idx_y + 1 + j] = zbar_j * (uz * (1.0 - uz)) / pdf_z;
                }
            }
        }
    }
    return v_bar;
}

inline std::vector<double> rlkj(
    std::size_t n, std::size_t d, double eta = 1.0, Method method = Method::CVine,
    bool want_corr = true, MatrixOrder order = MatrixOrder::RowMajor, uint64_t seed = 1) {
    if (n == 0) throw std::invalid_argument("n must be >= 1");
    detail::validate_d_eta(d, eta);
    const std::size_t blk = d * d;
    std::vector<double> out(n * blk, 0.0), l_tmp(blk, 0.0), s_rem(d, 1.0), zb(d, 0.0);
    detail::Xoshiro256ss rng(seed ^ 0x517cc1b727220a95ULL);
    for (std::size_t m = 0; m < n; ++m) {
        std::fill(l_tmp.begin(), l_tmp.end(), 0.0);
        if (d == 1) {
            l_tmp[0] = 1.0;
        } else if (method == Method::CVine) {
            std::fill(s_rem.begin(), s_rem.end(), 1.0);
            for (std::size_t k = 0; k + 1 < d; ++k) {
                const double phi_k = eta + 0.5 * static_cast<double>(d - k - 2);
                l_tmp[detail::mat_idx(k, k, d, order)] = std::sqrt(s_rem[k]);
                for (std::size_t j = k + 1; j < d; ++j) {
                    const double pi = detail::clamp_val(2.0 * rng.beta(phi_k, phi_k) - 1.0, -1.0 + 1e-15, 1.0 - 1e-15);
                    l_tmp[detail::mat_idx(j, k, d, order)] = pi * std::sqrt(s_rem[j]);
                    s_rem[j] *= std::max(1.0e-300, 1.0 - pi * pi);
                }
            }
            l_tmp[detail::mat_idx(d - 1, d - 1, d, order)] = std::sqrt(s_rem[d - 1]);
        } else {
            l_tmp[detail::mat_idx(0, 0, d, order)] = 1.0;
            double beta = eta + 0.5 * static_cast<double>(d - 2);
            const double r12 = detail::clamp_val(2.0 * rng.beta(beta, beta) - 1.0, -1.0 + 1e-15, 1.0 - 1e-15);
            l_tmp[detail::mat_idx(1, 0, d, order)] = r12;
            l_tmp[detail::mat_idx(1, 1, d, order)] = std::sqrt(std::max(1.0e-300, 1.0 - r12 * r12));
            for (std::size_t k = 2; k < d; ++k) {
                beta -= 0.5;
                const double y = rng.beta(0.5 * static_cast<double>(k), beta);
                double n2 = 0.0;
                for (std::size_t j = 0; j < k; ++j) { zb[j] = rng.standard_normal(); n2 += zb[j] * zb[j]; }
                const double sc = std::sqrt(y / std::max(1.0e-300, n2));
                for (std::size_t j = 0; j < k; ++j) l_tmp[detail::mat_idx(k, j, d, order)] = sc * zb[j];
                l_tmp[detail::mat_idx(k, k, d, order)] = std::sqrt(std::max(1.0e-300, 1.0 - y));
            }
        }
        if (want_corr) {
            auto r = chol_to_corr(l_tmp, d, order);
            std::copy(r.begin(), r.end(), out.begin() + static_cast<std::ptrdiff_t>(m * blk));
        } else {
            std::copy(l_tmp.begin(), l_tmp.end(), out.begin() + static_cast<std::ptrdiff_t>(m * blk));
        }
    }
    return out;
}

} // namespace lkj

#endif
