#ifndef LKJ_DETAIL_FACTOR_HPP
#define LKJ_DETAIL_FACTOR_HPP

#include "detail_special.hpp"

namespace lkj {

struct CVineFactor {
    std::size_t m = 0;
    std::size_t k = 0;
    std::vector<std::size_t> perm;
    std::vector<bool> is_pivot;
    std::vector<double> sigma;
    std::vector<double> w_cols;
    std::vector<double> d_rem;

    template <typename CovCallback>
    static CVineFactor build_lazy(
        const std::vector<double> &sigma_in, std::size_t max_rank, double lkj_eta, CovCallback &&cov_col) {
        const std::size_t m = sigma_in.size();
        if (m == 0) throw std::invalid_argument("sigma must be non-empty");
        if (!std::isfinite(lkj_eta) || lkj_eta <= 0.0) throw std::invalid_argument("lkj_eta must be > 0");
        const std::size_t k_cap = std::min(m, std::max<std::size_t>(1, max_rank));
        const double eta_ex = std::max(1.0e-6, lkj_eta - 1.0);
        const double gamma = detail::clamp_val(
            1.0 / (1.0 + 2.0 * eta_ex / static_cast<double>(std::max<std::size_t>(2, m))), 0.5, 0.999999);

        CVineFactor f;
        f.m = m;
        f.sigma = sigma_in;
        f.is_pivot.assign(m, false);
        f.w_cols.assign(m * k_cap, 0.0);
        std::vector<double> rem_var(m, 1.0), cov_buf;

        for (std::size_t l = 0; l < k_cap; ++l) {
            std::size_t best_a = m;
            double best_score = 0.0;
            for (std::size_t a = 0; a < m; ++a) {
                if (!f.is_pivot[a] && f.sigma[a] > 1.0e-12) {
                    const double sc = f.sigma[a] * f.sigma[a] * rem_var[a];
                    if (sc > best_score) { best_score = sc; best_a = a; }
                }
            }
            if (best_a == m || rem_var[best_a] <= 1.0e-12) break;
            f.is_pivot[best_a] = true;
            f.perm.push_back(best_a);
            const double w_pp = std::sqrt(rem_var[best_a]);
            f.w_cols[l * m + best_a] = w_pp;

            std::vector<std::size_t> rem_idx;
            for (std::size_t a = 0; a < m; ++a) {
                if (!f.is_pivot[a] && f.sigma[a] > 1.0e-12) rem_idx.push_back(a);
            }
            if (rem_idx.empty()) continue;
            cov_buf.assign(rem_idx.size(), 0.0);
            cov_col(best_a, rem_idx, cov_buf);
            for (std::size_t t = 0; t < rem_idx.size(); ++t) {
                const std::size_t a = rem_idx[t];
                const double r_pa = cov_buf[t] / (f.sigma[best_a] * f.sigma[a]);
                double dot_prev = 0.0;
                for (std::size_t j = 0; j < l; ++j)
                    dot_prev += f.w_cols[j * m + best_a] * f.w_cols[j * m + a];
                const double w_raw = (r_pa - dot_prev) / w_pp;
                const double ra_s = std::sqrt(rem_var[a]);
                const double pi_t = detail::clamp_val(gamma * (w_raw / ra_s), -0.999999, 0.999999);
                f.w_cols[l * m + a] = pi_t * ra_s;
                rem_var[a] *= std::max(1.0e-12, 1.0 - pi_t * pi_t);
            }
        }
        f.k = f.perm.size();
        f.w_cols.resize(m * f.k);
        f.d_rem.assign(m, 0.0);
        for (std::size_t a = 0; a < m; ++a) {
            if (!f.is_pivot[a]) f.d_rem[a] = std::sqrt(std::max(1.0e-12, rem_var[a]));
        }
        return f;
    }

    static CVineFactor from_cov_matrix(
        const std::vector<double> &cov, std::size_t m, std::size_t max_rank, double lkj_eta,
        MatrixOrder order = MatrixOrder::RowMajor) {
        if (m == 0 || cov.size() != m * m) throw std::invalid_argument("invalid cov matrix");
        std::vector<double> sig(m, 0.0);
        for (std::size_t i = 0; i < m; ++i) {
            const double v = cov[detail::mat_idx(i, i, m, order)];
            if (!std::isfinite(v) || v < 0.0) throw std::runtime_error("matrix not PSD");
            sig[i] = std::sqrt(v);
        }
        return build_lazy(sig, max_rank, lkj_eta, [&](std::size_t piv, const std::vector<std::size_t> &tgts, std::vector<double> &out) {
            for (std::size_t t = 0; t < tgts.size(); ++t) out[t] = cov[detail::mat_idx(piv, tgts[t], m, order)];
        });
    }

    static CVineFactor from_corr_matrix(
        const std::vector<double> &corr, std::size_t m, std::size_t max_rank, double lkj_eta,
        MatrixOrder order = MatrixOrder::RowMajor) {
        if (m == 0 || corr.size() != m * m) throw std::invalid_argument("invalid corr matrix");
        std::vector<double> sig(m, 1.0);
        return build_lazy(sig, max_rank, lkj_eta, [&](std::size_t piv, const std::vector<std::size_t> &tgts, std::vector<double> &out) {
            for (std::size_t t = 0; t < tgts.size(); ++t) out[t] = corr[detail::mat_idx(piv, tgts[t], m, order)];
        });
    }

    std::vector<double> solve_corr(const std::vector<double> &rhs) const {
        if (rhs.size() != m) throw std::invalid_argument("rhs length mismatch");
        std::vector<double> y(m, 0.0), x(m, 0.0), acc(k, 0.0);
        for (std::size_t l = 0; l < k; ++l) {
            const std::size_t p = perm[l];
            double sum = 0.0;
            for (std::size_t j = 0; j < l; ++j) sum += w_cols[j * m + p] * y[perm[j]];
            const double w_pp = w_cols[l * m + p];
            y[p] = (w_pp > 1.0e-15) ? ((rhs[p] - sum) / w_pp) : 0.0;
        }
        for (std::size_t a = 0; a < m; ++a) {
            if (!is_pivot[a]) {
                double sum = 0.0;
                for (std::size_t j = 0; j < k; ++j) sum += w_cols[j * m + a] * y[perm[j]];
                y[a] = (rhs[a] - sum) / d_rem[a];
            }
        }
        for (std::size_t a = 0; a < m; ++a) {
            if (!is_pivot[a]) {
                x[a] = y[a] / d_rem[a];
                for (std::size_t l = 0; l < k; ++l) acc[l] += w_cols[l * m + a] * x[a];
            }
        }
        for (std::size_t ll = k; ll > 0; --ll) {
            const std::size_t l = ll - 1, p = perm[l];
            double sum = acc[l];
            for (std::size_t j = l + 1; j < k; ++j) sum += w_cols[l * m + perm[j]] * x[perm[j]];
            const double w_pp = w_cols[l * m + p];
            x[p] = (w_pp > 1.0e-15) ? ((y[p] - sum) / w_pp) : 0.0;
        }
        return x;
    }

    std::vector<double> matvec_corr(const std::vector<double> &x) const {
        if (x.size() != m) throw std::invalid_argument("x length mismatch");
        std::vector<double> s(k, 0.0), out(m, 0.0);
        for (std::size_t l = 0; l < k; ++l)
            for (std::size_t a = 0; a < m; ++a) s[l] += w_cols[l * m + a] * x[a];
        for (std::size_t a = 0; a < m; ++a) {
            double val = is_pivot[a] ? 0.0 : (d_rem[a] * d_rem[a] * x[a]);
            for (std::size_t l = 0; l < k; ++l) val += w_cols[l * m + a] * s[l];
            out[a] = val;
        }
        return out;
    }

    double log_det_corr() const {
        double ld = 0.0;
        for (std::size_t l = 0; l < k; ++l) ld += 2.0 * std::log(w_cols[l * m + perm[l]]);
        for (std::size_t a = 0; a < m; ++a) if (!is_pivot[a]) ld += 2.0 * std::log(d_rem[a]);
        return ld;
    }

    std::vector<double> to_dense_corr(MatrixOrder order = MatrixOrder::RowMajor) const {
        std::vector<double> r(m * m, 0.0);
        for (std::size_t i = 0; i < m; ++i) {
            for (std::size_t j = 0; j <= i; ++j) {
                double sum = (i == j && !is_pivot[i]) ? (d_rem[i] * d_rem[i]) : 0.0;
                for (std::size_t l = 0; l < k; ++l) sum += w_cols[l * m + i] * w_cols[l * m + j];
                r[detail::mat_idx(i, j, m, order)] = sum;
                r[detail::mat_idx(j, i, m, order)] = sum;
            }
        }
        return r;
    }
};

} // namespace lkj

#endif
