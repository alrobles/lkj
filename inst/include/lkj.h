#ifndef LKJ_H
#define LKJ_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define LKJ_OK 0
#define LKJ_ERR_NULL_PTR -1
#define LKJ_ERR_INVALID_DIM -2
#define LKJ_ERR_INVALID_ETA -3
#define LKJ_ERR_INVALID_LEN -4
#define LKJ_ERR_NOT_CORR -5
#define LKJ_ERR_NOT_PD -6
#define LKJ_ERR_NUMERICAL -7

int32_t lkj_transform_f64(
    const double *v, size_t v_len, size_t d, double eta,
    int32_t method, int32_t link, int32_t want_corr, int32_t col_major,
    double *out);

int32_t lkj_cvine_cholesky_f64(
    const double *v, size_t v_len, size_t d, double eta,
    int32_t link, int32_t col_major, double *l_out);

int32_t lkj_onion_cholesky_f64(
    const double *v, size_t v_len, size_t d, double eta,
    int32_t col_major, double *l_out);

int32_t lkj_cvine_inverse_f64(
    const double *mat, size_t d, double eta,
    int32_t link, int32_t is_chol, int32_t col_major, double *v_out);

int32_t lkj_onion_inverse_f64(
    const double *mat, size_t d, double eta,
    int32_t is_chol, int32_t col_major, double *v_out);

int32_t lkj_dlkj_f64(
    const double *mat, size_t d, double eta,
    int32_t is_chol, int32_t col_major, int32_t log_density, double *out_val);

int32_t lkj_cvine_log_jacobian_f64(
    const double *v, size_t v_len, size_t d, double eta,
    int32_t link, int32_t target_chol, double *out_val);

int32_t lkj_cvine_vjp_f64(
    const double *v, size_t v_len, size_t d, double eta,
    int32_t link, int32_t col_major, const double *l_bar, double *v_bar);

int32_t lkj_onion_vjp_f64(
    const double *v, size_t v_len, size_t d, double eta,
    int32_t col_major, const double *l_bar, double *v_bar);

int32_t lkj_rlkj_batch_f64(
    size_t n, size_t d, double eta, int32_t method,
    int32_t want_corr, int32_t col_major, uint64_t seed, double *out);

int32_t lkj_cvine_factor_solve_corr_f64(
    const double *corr, size_t m, size_t max_rank, double lkj_eta,
    int32_t col_major, const double *rhs, double *x_out);

#ifdef __cplusplus
}
#endif

#endif /* LKJ_H */
