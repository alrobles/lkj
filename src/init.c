
// clang-format sorts includes unless SortIncludes: Never. However, the ordering
// does matter here. So, we need to disable clang-format for safety.

// clang-format off
#include <stdint.h>
#include <Rinternals.h>
#include <R_ext/Parse.h>
// clang-format on

#include "rust/api.h"

static uintptr_t TAGGED_POINTER_MASK = (uintptr_t)1;

SEXP handle_result(SEXP res_) {
    uintptr_t res = (uintptr_t)res_;

    // An error is indicated by tag.
    if ((res & TAGGED_POINTER_MASK) == 1) {
        // Remove tag
        SEXP res_aligned = (SEXP)(res & ~TAGGED_POINTER_MASK);

        // Currently, there are two types of error cases:
        //
        //   1. Error from Rust code
        //   2. Error from R's C API, which is caught by R_UnwindProtect()
        //
        if (TYPEOF(res_aligned) == CHARSXP) {
            // In case 1, the result is an error message that can be passed to
            // Rf_errorcall() directly.
            Rf_errorcall(R_NilValue, "%s", CHAR(res_aligned));
        } else {
            // In case 2, the result is the token to restart the
            // cleanup process on R's side.
            R_ContinueUnwind(res_aligned);
        }
    }

    return (SEXP)res;
}

SEXP savvy_lkj_cvine_inverse_ffi__impl(SEXP c_arg__mat, SEXP c_arg__d, SEXP c_arg__eta, SEXP c_arg__tanh_link, SEXP c_arg__is_chol) {
    SEXP res = savvy_lkj_cvine_inverse_ffi__ffi(c_arg__mat, c_arg__d, c_arg__eta, c_arg__tanh_link, c_arg__is_chol);
    return handle_result(res);
}

SEXP savvy_lkj_cvine_log_jacobian_ffi__impl(SEXP c_arg__v, SEXP c_arg__d, SEXP c_arg__eta, SEXP c_arg__tanh_link, SEXP c_arg__target_chol) {
    SEXP res = savvy_lkj_cvine_log_jacobian_ffi__ffi(c_arg__v, c_arg__d, c_arg__eta, c_arg__tanh_link, c_arg__target_chol);
    return handle_result(res);
}

SEXP savvy_lkj_cvine_vjp_ffi__impl(SEXP c_arg__v, SEXP c_arg__d, SEXP c_arg__eta, SEXP c_arg__tanh_link, SEXP c_arg__l_bar) {
    SEXP res = savvy_lkj_cvine_vjp_ffi__ffi(c_arg__v, c_arg__d, c_arg__eta, c_arg__tanh_link, c_arg__l_bar);
    return handle_result(res);
}

SEXP savvy_lkj_dlkj_ffi__impl(SEXP c_arg__mat, SEXP c_arg__d, SEXP c_arg__eta, SEXP c_arg__is_chol, SEXP c_arg__log_density) {
    SEXP res = savvy_lkj_dlkj_ffi__ffi(c_arg__mat, c_arg__d, c_arg__eta, c_arg__is_chol, c_arg__log_density);
    return handle_result(res);
}

SEXP savvy_lkj_onion_inverse_ffi__impl(SEXP c_arg__mat, SEXP c_arg__d, SEXP c_arg__eta, SEXP c_arg__is_chol) {
    SEXP res = savvy_lkj_onion_inverse_ffi__ffi(c_arg__mat, c_arg__d, c_arg__eta, c_arg__is_chol);
    return handle_result(res);
}

SEXP savvy_lkj_onion_vjp_ffi__impl(SEXP c_arg__v, SEXP c_arg__d, SEXP c_arg__eta, SEXP c_arg__l_bar) {
    SEXP res = savvy_lkj_onion_vjp_ffi__ffi(c_arg__v, c_arg__d, c_arg__eta, c_arg__l_bar);
    return handle_result(res);
}

SEXP savvy_lkj_rlkj_batch_ffi__impl(SEXP c_arg__n, SEXP c_arg__d, SEXP c_arg__eta, SEXP c_arg__onion, SEXP c_arg__want_corr, SEXP c_arg__seed_hi, SEXP c_arg__seed_lo) {
    SEXP res = savvy_lkj_rlkj_batch_ffi__ffi(c_arg__n, c_arg__d, c_arg__eta, c_arg__onion, c_arg__want_corr, c_arg__seed_hi, c_arg__seed_lo);
    return handle_result(res);
}

SEXP savvy_lkj_transform_ffi__impl(SEXP c_arg__v, SEXP c_arg__d, SEXP c_arg__eta, SEXP c_arg__onion, SEXP c_arg__tanh_link, SEXP c_arg__want_corr) {
    SEXP res = savvy_lkj_transform_ffi__ffi(c_arg__v, c_arg__d, c_arg__eta, c_arg__onion, c_arg__tanh_link, c_arg__want_corr);
    return handle_result(res);
}

SEXP savvy_LkjCVineFactor_build__impl(SEXP c_arg__mat, SEXP c_arg__m, SEXP c_arg__max_rank, SEXP c_arg__lkj_eta, SEXP c_arg__is_cor) {
    SEXP res = savvy_LkjCVineFactor_build__ffi(c_arg__mat, c_arg__m, c_arg__max_rank, c_arg__lkj_eta, c_arg__is_cor);
    return handle_result(res);
}

SEXP savvy_LkjCVineFactor_dense_corr__impl(SEXP self__) {
    SEXP res = savvy_LkjCVineFactor_dense_corr__ffi(self__);
    return handle_result(res);
}

SEXP savvy_LkjCVineFactor_dim__impl(SEXP self__) {
    SEXP res = savvy_LkjCVineFactor_dim__ffi(self__);
    return handle_result(res);
}

SEXP savvy_LkjCVineFactor_log_det__impl(SEXP self__) {
    SEXP res = savvy_LkjCVineFactor_log_det__ffi(self__);
    return handle_result(res);
}

SEXP savvy_LkjCVineFactor_matvec__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_LkjCVineFactor_matvec__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_LkjCVineFactor_rank__impl(SEXP self__) {
    SEXP res = savvy_LkjCVineFactor_rank__ffi(self__);
    return handle_result(res);
}

SEXP savvy_LkjCVineFactor_solve__impl(SEXP self__, SEXP c_arg__rhs) {
    SEXP res = savvy_LkjCVineFactor_solve__ffi(self__, c_arg__rhs);
    return handle_result(res);
}


static const R_CallMethodDef CallEntries[] = {
    {"savvy_lkj_cvine_inverse_ffi__impl", (DL_FUNC) &savvy_lkj_cvine_inverse_ffi__impl, 5},
    {"savvy_lkj_cvine_log_jacobian_ffi__impl", (DL_FUNC) &savvy_lkj_cvine_log_jacobian_ffi__impl, 5},
    {"savvy_lkj_cvine_vjp_ffi__impl", (DL_FUNC) &savvy_lkj_cvine_vjp_ffi__impl, 5},
    {"savvy_lkj_dlkj_ffi__impl", (DL_FUNC) &savvy_lkj_dlkj_ffi__impl, 5},
    {"savvy_lkj_onion_inverse_ffi__impl", (DL_FUNC) &savvy_lkj_onion_inverse_ffi__impl, 4},
    {"savvy_lkj_onion_vjp_ffi__impl", (DL_FUNC) &savvy_lkj_onion_vjp_ffi__impl, 4},
    {"savvy_lkj_rlkj_batch_ffi__impl", (DL_FUNC) &savvy_lkj_rlkj_batch_ffi__impl, 7},
    {"savvy_lkj_transform_ffi__impl", (DL_FUNC) &savvy_lkj_transform_ffi__impl, 6},
    {"savvy_LkjCVineFactor_build__impl", (DL_FUNC) &savvy_LkjCVineFactor_build__impl, 5},
    {"savvy_LkjCVineFactor_dense_corr__impl", (DL_FUNC) &savvy_LkjCVineFactor_dense_corr__impl, 1},
    {"savvy_LkjCVineFactor_dim__impl", (DL_FUNC) &savvy_LkjCVineFactor_dim__impl, 1},
    {"savvy_LkjCVineFactor_log_det__impl", (DL_FUNC) &savvy_LkjCVineFactor_log_det__impl, 1},
    {"savvy_LkjCVineFactor_matvec__impl", (DL_FUNC) &savvy_LkjCVineFactor_matvec__impl, 2},
    {"savvy_LkjCVineFactor_rank__impl", (DL_FUNC) &savvy_LkjCVineFactor_rank__impl, 1},
    {"savvy_LkjCVineFactor_solve__impl", (DL_FUNC) &savvy_LkjCVineFactor_solve__impl, 2},
    {NULL, NULL, 0}
};

void R_init_lkj(DllInfo *dll) {
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);

    // Functions for initialization, if any.

}
