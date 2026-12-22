SEXP savvy_lkj_cvine_inverse_ffi__ffi(SEXP c_arg__mat, SEXP c_arg__d, SEXP c_arg__eta, SEXP c_arg__tanh_link, SEXP c_arg__is_chol);
SEXP savvy_lkj_cvine_log_jacobian_ffi__ffi(SEXP c_arg__v, SEXP c_arg__d, SEXP c_arg__eta, SEXP c_arg__tanh_link, SEXP c_arg__target_chol);
SEXP savvy_lkj_cvine_vjp_ffi__ffi(SEXP c_arg__v, SEXP c_arg__d, SEXP c_arg__eta, SEXP c_arg__tanh_link, SEXP c_arg__l_bar);
SEXP savvy_lkj_dlkj_ffi__ffi(SEXP c_arg__mat, SEXP c_arg__d, SEXP c_arg__eta, SEXP c_arg__is_chol, SEXP c_arg__log_density);
SEXP savvy_lkj_onion_inverse_ffi__ffi(SEXP c_arg__mat, SEXP c_arg__d, SEXP c_arg__eta, SEXP c_arg__is_chol);
SEXP savvy_lkj_onion_vjp_ffi__ffi(SEXP c_arg__v, SEXP c_arg__d, SEXP c_arg__eta, SEXP c_arg__l_bar);
SEXP savvy_lkj_rlkj_batch_ffi__ffi(SEXP c_arg__n, SEXP c_arg__d, SEXP c_arg__eta, SEXP c_arg__onion, SEXP c_arg__want_corr, SEXP c_arg__seed_hi, SEXP c_arg__seed_lo);
SEXP savvy_lkj_transform_ffi__ffi(SEXP c_arg__v, SEXP c_arg__d, SEXP c_arg__eta, SEXP c_arg__onion, SEXP c_arg__tanh_link, SEXP c_arg__want_corr);

// methods and associated functions for LkjCVineFactor
SEXP savvy_LkjCVineFactor_build__ffi(SEXP c_arg__mat, SEXP c_arg__m, SEXP c_arg__max_rank, SEXP c_arg__lkj_eta, SEXP c_arg__is_cor);
SEXP savvy_LkjCVineFactor_dense_corr__ffi(SEXP self__);
SEXP savvy_LkjCVineFactor_dim__ffi(SEXP self__);
SEXP savvy_LkjCVineFactor_log_det__ffi(SEXP self__);
SEXP savvy_LkjCVineFactor_matvec__ffi(SEXP self__, SEXP c_arg__x);
SEXP savvy_LkjCVineFactor_rank__ffi(SEXP self__);
SEXP savvy_LkjCVineFactor_solve__ffi(SEXP self__, SEXP c_arg__rhs);
