#ifndef LKJ_DETAIL_SPECIAL_HPP
#define LKJ_DETAIL_SPECIAL_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace lkj {

enum class Method { CVine = 0, Onion = 1 };
enum class Link { BetaPit = 0, TanhCpc = 1 };
enum class MatrixOrder { RowMajor = 0, ColMajor = 1 };
enum class JacobianTarget { CorrelationR = 0, CholeskyL = 1 };

namespace detail {

constexpr double EPS_UNIT = 1.0e-12;
constexpr double EPS_OPEN = 1.0e-15;
constexpr double LN_2 = 0.693147180559945309417;
constexpr double TAU = 6.283185307179586476925;
constexpr double FRAC_1_SQRT_2 = 0.707106781186547524401;
constexpr double INV_SQRT_2PI = 0.398942280401432677940;

inline double clamp_val(double x, double lo, double hi) {
    return std::min(std::max(x, lo), hi);
}

inline std::size_t mat_idx(std::size_t row, std::size_t col, std::size_t d, MatrixOrder order) {
    return order == MatrixOrder::RowMajor ? (row * d + col) : (col * d + row);
}

inline void validate_d_eta(std::size_t d, double eta) {
    if (d == 0) throw std::invalid_argument("d must be >= 1");
    if (!std::isfinite(eta) || eta <= 0.0) throw std::invalid_argument("eta must be finite and > 0");
}

inline double sigmoid_clamped(double v) {
    return clamp_val(1.0 / (1.0 + std::exp(-v)), EPS_UNIT, 1.0 - EPS_UNIT);
}

inline double logit_clamped(double u) {
    const double uc = clamp_val(u, EPS_UNIT, 1.0 - EPS_UNIT);
    return std::log(uc / (1.0 - uc));
}

inline double lbeta(double a, double b) {
    return std::lgamma(a) + std::lgamma(b) - std::lgamma(a + b);
}

inline double pnorm(double z) {
    if (std::isnan(z)) return z;
    return z >= 0.0 ? (1.0 - 0.5 * std::erfc(z * FRAC_1_SQRT_2))
                    : (0.5 * std::erfc(-z * FRAC_1_SQRT_2));
}

inline double qnorm(double u) {
    if (std::isnan(u) || u < 0.0 || u > 1.0) return std::numeric_limits<double>::quiet_NaN();
    if (u == 0.0) return -std::numeric_limits<double>::infinity();
    if (u == 1.0) return std::numeric_limits<double>::infinity();
    if (std::abs(u - 0.5) < 1.0e-16) return 0.0;
    static constexpr double A[6] = {
        -3.969683028665376e1, 2.209460984245205e2, -2.759285104469687e2,
        1.38357751867269e2, -3.066479806614716e1, 2.506628277459239
    };
    static constexpr double B[5] = {
        -5.447609879822406e1, 1.615858368580409e2, -1.556989798598866e2,
        6.680131188771972e1, -1.328068155288572e1
    };
    static constexpr double C[6] = {
        -7.784894002430293e-3, -3.223964580411365e-1, -2.400758277161838,
        -2.549732539343734, 4.374664141464968, 2.938163982698783
    };
    static constexpr double D[4] = {
        7.784695709041462e-3, 3.224671290700398e-1, 2.445134137142996, 3.754408661907416
    };
    double z = 0.0;
    if (u < 0.02425) {
        const double q = std::sqrt(-2.0 * std::log(u));
        z = (((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5]) /
            ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0);
    } else if (u <= 0.97575) {
        const double q = u - 0.5;
        const double r = q * q;
        z = (((((A[0] * r + A[1]) * r + A[2]) * r + A[3]) * r + A[4]) * r + A[5]) * q /
            (((((B[0] * r + B[1]) * r + B[2]) * r + B[3]) * r + B[4]) * r + 1.0);
    } else {
        const double q = std::sqrt(-2.0 * std::log(1.0 - u));
        z = -(((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5]) /
            ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0);
    }
    const double err = pnorm(z) - u;
    const double pdf = INV_SQRT_2PI * std::exp(-0.5 * z * z);
    if (pdf > 1.0e-300) {
        const double step = err / pdf;
        z -= step / (1.0 + 0.5 * z * step);
    }
    return z;
}

inline double betacf(double x, double a, double b) {
    constexpr int MAX_IT = 400;
    constexpr double EPS = 3.0e-15;
    constexpr double TINY = 1.0e-30;
    const double qab = a + b, qap = a + 1.0, qam = a - 1.0;
    double c = 1.0, d = 1.0 - qab * x / qap;
    if (std::abs(d) < TINY) d = TINY;
    d = 1.0 / d;
    double h = d;
    for (int m = 1; m <= MAX_IT; ++m) {
        const double mf = static_cast<double>(m), m2 = 2.0 * mf;
        const double aa_e = mf * (b - mf) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa_e * d;
        if (std::abs(d) < TINY) d = TINY;
        c = 1.0 + aa_e / c;
        if (std::abs(c) < TINY) c = TINY;
        d = 1.0 / d;
        h *= d * c;

        const double aa_o = -(a + mf) * (qab + mf) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa_o * d;
        if (std::abs(d) < TINY) d = TINY;
        c = 1.0 + aa_o / c;
        if (std::abs(c) < TINY) c = TINY;
        d = 1.0 / d;
        const double del = d * c;
        h *= del;
        if (std::abs(del - 1.0) <= EPS) break;
    }
    return h;
}

inline double pbeta(double x, double a, double b) {
    if (std::isnan(x) || a <= 0.0 || b <= 0.0) return std::numeric_limits<double>::quiet_NaN();
    if (x <= 0.0) return 0.0;
    if (x >= 1.0) return 1.0;
    if (std::abs(a - 1.0) < 1.0e-15 && std::abs(b - 1.0) < 1.0e-15) return x;
    const double lb = lbeta(a, b);
    const double front = std::exp(a * std::log(x) + b * std::log1p(-x) - lb);
    if (x < (a + 1.0) / (a + b + 2.0)) {
        return clamp_val(front * betacf(x, a, b) / a, 0.0, 1.0);
    }
    return clamp_val(1.0 - front * betacf(1.0 - x, b, a) / b, 0.0, 1.0);
}

inline double qbeta(double u, double a, double b) {
    if (std::isnan(u) || a <= 0.0 || b <= 0.0) return std::numeric_limits<double>::quiet_NaN();
    if (u <= 0.0) return 0.0;
    if (u >= 1.0) return 1.0;
    if (std::abs(a - 1.0) < 1.0e-15 && std::abs(b - 1.0) < 1.0e-15) return u;
    if (std::abs(a - b) < 1.0e-15 && std::abs(u - 0.5) < 1.0e-16) return 0.5;
    if (std::abs(a - 1.0) < 1.0e-15) return -std::expm1(std::log1p(-u) / b);
    if (std::abs(b - 1.0) < 1.0e-15) return std::exp(std::log(u) / a);
    if (u > 0.5) return 1.0 - qbeta(1.0 - u, b, a);

    const double lb = lbeta(a, b);
    double x = 0.5;
    if (a > 1.0 && b > 1.0) {
        const double mu = a / (a + b);
        const double sd = std::sqrt(a * b / ((a + b) * (a + b) * (a + b + 1.0)));
        const double ng = mu + sd * qnorm(u);
        x = (ng > 0.0 && ng < 1.0) ? ng : clamp_val(std::pow(u * a * std::exp(lb), 1.0 / a), 1.0e-12, mu);
    } else {
        x = clamp_val(std::pow(u * a * std::exp(lb), 1.0 / a), 1.0e-300, 0.5);
    }
    double lo = 0.0, hi = 1.0;
    for (int it = 0; it < 96; ++it) {
        const double fx = pbeta(x, a, b) - u;
        if (std::abs(fx) <= 1.0e-15 * std::max(u, 1.0e-300)) break;
        if (fx < 0.0) lo = x; else hi = x;
        const double log_pdf = (a - 1.0) * std::log(x) + (b - 1.0) * std::log1p(-x) - lb;
        double next = 0.0;
        if (log_pdf > -680.0) {
            const double pdf = std::exp(log_pdf);
            const double d1 = fx / pdf;
            const double d2 = (a - 1.0) / x - (b - 1.0) / (1.0 - x);
            const double den = 1.0 - 0.5 * d1 * d2;
            next = (std::abs(den) > 0.1) ? (x - d1 / den) : (x - d1);
        } else if (lo > 0.0 && hi / lo > 100.0) {
            next = std::sqrt(lo * hi);
        } else {
            next = 0.5 * (lo + hi);
        }
        if (next > lo && next < hi) x = next;
        else if (lo > 0.0 && hi / lo > 100.0) x = std::sqrt(lo * hi);
        else if (lo > 0.0) x = 0.5 * (lo + hi);
        else x = std::max(1.0e-300, std::min(0.5 * (lo + hi), 0.1 * hi));
        if ((hi - lo) <= 1.0e-14 * std::max(x, 1.0e-300)) break;
    }
    return x;
}

struct Xoshiro256ss {
    uint64_t s[4]{};
    explicit Xoshiro256ss(uint64_t seed) {
        auto sm = [&]() -> uint64_t {
            seed += 0x9e3779b97f4a7c15ULL;
            uint64_t z = seed;
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            return z ^ (z >> 31);
        };
        for (int i = 0; i < 4; ++i) s[i] = sm();
    }
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    inline uint64_t next_u64() {
        const uint64_t res = rotl(s[1] * 5ULL, 7) * 9ULL;
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return res;
    }
    inline double next_open01() {
        const double u = static_cast<double>(next_u64() >> 11) / static_cast<double>(1ULL << 53);
        return clamp_val(u, 1.0e-15, 1.0 - 1.0e-15);
    }
    inline double standard_normal() {
        return std::sqrt(-2.0 * std::log(next_open01())) * std::cos(TAU * next_open01());
    }
    inline double gamma(double alpha) {
        if (alpha < 1.0) return gamma(alpha + 1.0) * std::pow(next_open01(), 1.0 / alpha);
        const double d = alpha - 1.0 / 3.0, c = 1.0 / std::sqrt(9.0 * d);
        for (;;) {
            const double x = standard_normal(), v = 1.0 + c * x;
            if (v <= 0.0) continue;
            const double v3 = v * v * v, u = next_open01();
            if (u < 1.0 - 0.0331 * x * x * x * x) return d * v3;
            if (std::log(u) < 0.5 * x * x + d * (1.0 - v3 + std::log(v3))) return d * v3;
        }
    }
    inline double beta(double a, double b) {
        const double ga = gamma(a), gb = gamma(b), sum = ga + gb;
        return sum > 0.0 ? clamp_val(ga / sum, 1.0e-15, 1.0 - 1.0e-15) : 0.5;
    }
};

} // namespace detail
} // namespace lkj

#endif
