# The functions of the program and their proofs

Written by gen_all.py, in the order of the program (`fe_ge.v`). The files of the specifications and of
the lemmas are in the directory above this one.

| C function | Status | Specification | Lemma |
|---|---|---|---|
| `secp256k1_memzero_explicit` | assumed (taken as an external function) | `memzero_explicit_spec` (cl_spec.v) |  |
| `secp256k1_memclear_explicit` | proved | `memclear_explicit_spec` (cl_spec.v) | `body_memclear_explicit` (verif_cl_clear.v) |
| `secp256k1_ctz64_var_debruijn` | proved | `ctz64_var_debruijn_spec` (spec_modinv_inner.v) | `body_ctz64_var_debruijn` (verif_ctz.v) |
| `secp256k1_ctz64_var` | proved | `ctz64_var_spec` (spec_modinv_inner.v) | `body_ctz64_var` (verif_ctz.v) |
| `secp256k1_read_be64` | proved | `read_be64_spec` (spec_scalar.v) | `body_read_be64` (verif_sca_read_be64.v) |
| `secp256k1_write_be64` | proved | `write_be64_spec` (spec_scalar.v) | `body_write_be64` (verif_sca_write_be64.v) |
| `secp256k1_rotr32` | proved | `rotr32_spec` (spec_rotr32.v) | `body_rotr32` (verif_eg_rotr32.v) |
| `secp256k1_umul128` | proved | `umul128_spec` (i128_spec.v) | `body_umul128` (verif_i128.v) |
| `secp256k1_mul128` | proved | `mul128_spec` (spec_modinv_inner.v) | `body_mul128` (verif_mi1_mul128.v) |
| `secp256k1_u128_mul` | proved | `u128_mul_spec` (spec_int128.v) | `body_u128_mul` (verif_i128.v) |
| `secp256k1_u128_accum_mul` | proved | `u128_accum_mul_spec` (spec_int128.v) | `body_u128_accum_mul` (verif_i128.v) |
| `secp256k1_u128_accum_u64` | proved | `u128_accum_u64_spec` (spec_int128.v) | `body_u128_accum_u64` (verif_i128.v) |
| `secp256k1_u128_rshift` | proved | `u128_rshift_spec` (spec_int128.v) | `body_u128_rshift` (verif_i128.v) |
| `secp256k1_u128_to_u64` | proved | `u128_to_u64_spec` (spec_int128.v) | `body_u128_to_u64` (verif_i128.v) |
| `secp256k1_u128_hi_u64` | proved | `u128_hi_u64_spec` (spec_scalar.v) | `body_u128_hi_u64` (verif_sca_i128.v) |
| `secp256k1_u128_from_u64` | proved | `u128_from_u64_spec` (spec_scalar.v) | `body_u128_from_u64` (verif_sca_i128.v) |
| `secp256k1_i128_mul` | proved | `i128_mul_spec` (spec_modinv_inner.v) | `body_i128_mul` (verif_mi1_mul.v) |
| `secp256k1_i128_accum_mul` | proved | `i128_accum_mul_spec` (spec_modinv_inner.v) | `body_i128_accum_mul` (verif_mi1_accum.v) |
| `secp256k1_i128_rshift` | proved | `i128_rshift_spec` (spec_modinv_inner.v) | `body_i128_rshift` (verif_mi1_rshift.v) |
| `secp256k1_i128_to_u64` | proved | `i128_to_u64_spec` (spec_modinv_inner.v) | `body_i128_to_u64` (verif_mi1_to.v) |
| `secp256k1_i128_to_i64` | proved | `i128_to_i64_spec` (spec_modinv_inner.v) | `body_i128_to_i64` (verif_mi1_to.v) |
| `secp256k1_modinv64_divsteps_62_var` | proved | `divsteps_62_var_spec` (spec_modinv_inner.v) | `body_divsteps_62_var` (verif_mi2_divsteps_var.v) |
| `secp256k1_modinv64_521_signed62_copy` | proved | `signed62_copy_spec` (spec_modinv_inner.v) | `body_signed62_copy` (verif_mi1_copy.v) |
| `secp256k1_modinv64_521_normalize_62` | proved | `normalize_62_spec` (spec_modinv_inner.v) | `body_normalize_62` (verif_mi6_normalize.v) |
| `secp256k1_modinv64_521_divsteps_61` | proved | `divsteps_61_spec` (spec_modinv_inner.v) | `body_divsteps_61` (verif_mi3_divsteps_61.v) |
| `secp256k1_modinv64_521_update_de_62` | proved | `update_de_62_spec` (spec_modinv_inner.v) | `body_update_de_62` (verif_mi5_update_de.v) |
| `secp256k1_modinv64_521_update_fg_62` | proved | `update_fg_62_spec` (spec_modinv_inner.v) | `body_update_fg_62` (verif_mi4_update_fg.v) |
| `secp256k1_modinv64_521_update_fg_62_var` | proved | `update_fg_62_var_spec` (spec_modinv_inner.v) | `body_update_fg_62_var` (verif_mi4_update_fg_var.v) |
| `secp256k1_modinv64_521` | proved | `modinv64_521_spec` (spec_modinv.v) | `body_modinv64_521` (verif_mi8_modinv.v) |
| `secp256k1_modinv64_521_var` | proved | `modinv64_521_var_spec` (spec_modinv.v) | `body_modinv64_521_var` (verif_mi7_modinv_var.v) |
| `secp521r1_fe_mul_inner` | proved | `fe_mul_inner_spec` (spec_fe_inner.v) | `body_fe_mul_inner` (verif_fe_mul_inner.v) |
| `secp521r1_fe_sqr_inner` | proved | `fe_sqr_inner_spec` (spec_fe_inner.v) | `body_fe_sqr_inner` (verif_sqr_inner.v) |
| `secp521r1_fe_sqrn_inner` | proved | `fe_sqrn_inner_spec` (spec_fe_inner.v) | `body_fe_sqrn_inner` (verif_sqrn_inner.v) |
| `secp521r1_fe_copy` | proved | `fe_copy_spec` (spec_fe.v) | `body_fe_copy` (verif_ops_copy.v) |
| `secp521r1_fe_impl_get_bounds` | proved | `fe_get_bounds_spec` (cl_spec.v) | `body_fe_get_bounds` (verif_cl_bounds.v) |
| `secp521r1_fe_impl_normalize` | proved | `fe_normalize_spec` (spec_fe.v) | `body_fe_normalize` (verif_norm.v) |
| `secp521r1_fe_impl_normalize_weak` | proved | `fe_normalize_weak_spec` (spec_fe.v) | `body_fe_normalize_weak` (verif_norm_weak.v) |
| `secp521r1_fe_impl_normalize_var` | proved | `fe_normalize_var_spec` (spec_fe.v) | `body_fe_normalize_var` (verif_norm_var.v) |
| `secp521r1_fe_impl_normalizes_to_zero` | proved | `fe_normalizes_to_zero_spec` (spec_fe.v) | `body_fe_normalizes_to_zero` (verif_norm_zero.v) |
| `secp521r1_fe_impl_normalizes_to_zero_var` | proved | `fe_normalizes_to_zero_var_spec` (spec_fe.v) | `body_fe_normalizes_to_zero_var` (verif_norm_zero.v) |
| `secp521r1_fe_impl_set_int_unchecked` | proved | `fe_set_int_spec` (spec_fe.v) | `body_fe_set_int` (verif_ops_set_int.v) |
| `secp521r1_fe_impl_is_zero` | proved | `fe_is_zero_spec` (spec_fe.v) | `body_fe_is_zero` (verif_ops_set_int.v) |
| `secp521r1_fe_impl_is_odd` | proved | `fe_is_odd_spec` (spec_fe.v) | `body_fe_is_odd` (verif_ops_set_int.v) |
| `secp521r1_fe_impl_cmp_var` | proved | `fe_cmp_var_spec` (spec_fe.v) | `body_fe_cmp_var` (verif_ops_cmp.v) |
| `secp521r1_fe_impl_set_b66_mod` | proved | `fe_set_b66_mod_spec` (spec_fe.v) | `body_fe_set_b66_mod` (verif_conv_b66.v) |
| `secp521r1_fe_impl_set_b66_limit` | proved | `fe_set_b66_limit_spec` (spec_fe.v) | `body_fe_set_b66_limit` (verif_conv_b66.v) |
| `secp521r1_fe_impl_get_b66` | proved | `fe_get_b66_spec` (spec_fe.v) | `body_fe_get_b66` (verif_conv_b66.v) |
| `secp521r1_fe_impl_negate_unchecked` | proved | `fe_negate_spec` (spec_fe.v) | `body_fe_negate` (verif_ops_negate.v) |
| `secp521r1_fe_impl_mul_int_unchecked` | proved | `fe_mul_int_spec` (spec_fe.v) | `body_fe_mul_int` (verif_ops_mul_int.v) |
| `secp521r1_fe_impl_add` | proved | `fe_add_spec` (spec_fe.v) | `body_fe_add` (verif_fe_add.v) |
| `secp521r1_fe_impl_mul` | proved | `fe_mul_spec` (spec_fe.v) | `body_fe_mul` (verif_fe_mul.v) |
| `secp521r1_fe_impl_sqr` | proved | `fe_sqr_spec` (spec_fe.v) | `body_fe_sqr` (verif_sqr_wrappers.v) |
| `secp521r1_fe_impl_sqrn` | proved | `fe_sqrn_spec` (spec_fe.v) | `body_fe_sqrn` (verif_sqr_wrappers.v) |
| `secp521r1_fe_impl_cmov` | proved | `fe_cmov_spec` (spec_fe.v) | `body_fe_cmov` (verif_ops_cmov.v) |
| `secp521r1_fe_impl_half` | proved | `fe_half_spec` (spec_fe.v) | `body_fe_half` (verif_ops_half.v) |
| `secp521r1_fe_storage_cmov` | proved | `fe_storage_cmov_spec` (spec_fe.v) | `body_fe_storage_cmov` (verif_conv_storage.v) |
| `secp521r1_fe_impl_to_storage` | proved | `fe_to_storage_spec` (spec_fe.v) | `body_fe_to_storage` (verif_conv_storage.v) |
| `secp521r1_fe_impl_from_storage` | proved | `fe_from_storage_spec` (spec_fe.v) | `body_fe_from_storage` (verif_conv_storage.v) |
| `secp521r1_fe_from_signed62` | proved | `fe_from_signed62_spec` (spec_inv_signed62.v) | `body_fe_from_signed62` (verif_inv_signed62.v) |
| `secp521r1_fe_to_signed62` | proved | `fe_to_signed62_spec` (spec_inv_signed62.v) | `body_fe_to_signed62` (verif_inv_signed62.v) |
| `secp521r1_fe_impl_inv` | proved | `fe_inv_spec` (spec_fe.v) | `body_fe_inv` (verif_inv.v) |
| `secp521r1_fe_impl_inv_var` | proved | `fe_inv_var_spec` (spec_fe.v) | `body_fe_inv_var` (verif_inv.v) |
| `secp521r1_fe_clear` | proved | `fe_clear_spec` (cl_spec.v) | `body_fe_clear` (verif_cl_clear.v) |
| `secp521r1_fe_equal` | proved | `fe_equal_spec` (spec_fe.v) | `body_fe_equal` (verif_ops_equal.v) |
| `secp521r1_fe_sqrt` | proved | `fe_sqrt_spec` (spec_fe.v) | `body_fe_sqrt` (verif_inv_sqrt.v) |
| `secp521r1_fe_verify` | proved | `fe_verify_spec` (spec_fe.v) | `body_fe_verify` (verif_ops_equal.v) |
| `secp521r1_fe_verify_magnitude` | proved | `fe_verify_magnitude_spec` (spec_fe.v) | `body_fe_verify_magnitude` (verif_ops_equal.v) |
| `secp521r1_scalar_copy` | proved | `scalar_copy_spec` (spec_scalar.v) | `body_scalar_copy` (verif_sca_copy.v) |
| `secp521r1_scalar_set_int` | proved | `scalar_set_int_spec` (spec_scalar.v) | `body_scalar_set_int` (verif_sca_basic.v) |
| `secp521r1_scalar_get_bits_limb32` | proved | `scalar_get_bits_limb32_spec` (spec_scalar.v) | `body_scalar_get_bits_limb32` (verif_scb_get_bits_limb32.v) |
| `secp521r1_scalar_get_bits_var` | proved | `scalar_get_bits_var_spec` (spec_scalar.v) | `body_scalar_get_bits_var` (verif_scb_get_bits_var.v) |
| `secp521r1_scalar_check_overflow` | proved | `scalar_check_overflow_spec` (spec_scalar.v) | `body_scalar_check_overflow` (verif_scb_check_overflow.v) |
| `secp521r1_scalar_reduce` | proved | `scalar_reduce_spec` (spec_scalar.v) | `body_scalar_reduce` (verif_scc_reduce.v) |
| `secp521r1_scalar_add` | proved | `scalar_add_spec` (spec_scalar.v) | `body_scalar_add` (verif_scc_add.v) |
| `secp521r1_scalar_set_b66` | proved | `scalar_set_b66_spec` (spec_scalar.v) | `body_scalar_set_b66` (verif_sce_set_b66.v) |
| `secp521r1_scalar_get_b66` | proved | `scalar_get_b66_spec` (spec_scalar.v) | `body_scalar_get_b66` (verif_sce_get_b66.v) |
| `secp521r1_scalar_is_zero` | proved | `scalar_is_zero_spec` (spec_scalar.v) | `body_scalar_is_zero` (verif_scb_is_zero.v) |
| `secp521r1_scalar_negate` | proved | `scalar_negate_spec` (spec_scalar.v) | `body_scalar_negate` (verif_scd_negate.v) |
| `secp521r1_scalar_half` | proved | `scalar_half_spec` (spec_scalar.v) | `body_scalar_half` (verif_scd_half.v) |
| `secp521r1_scalar_fold` | proved | `scalar_fold_spec` (spec_scalar.v) | `body_scalar_fold` (verif_scf_fold.v) |
| `secp521r1_scalar_reduce_512` | proved | `scalar_reduce_512_spec` (spec_scalar.v) | `body_scalar_reduce_512` (verif_scg_reduce_512.v) |
| `secp521r1_scalar_mul_512` | proved | `scalar_mul_512_spec` (spec_scalar.v) | `body_scalar_mul_512` (verif_scg_mul_512.v) |
| `secp521r1_scalar_mul` | proved | `scalar_mul_spec` (spec_scalar.v) | `body_scalar_mul` (verif_scg_mul.v) |
| `secp521r1_scalar_split_261` | proved | `scalar_split_261_spec` (spec_scalar.v) | `body_scalar_split_261` (verif_sch_split_261.v) |
| `secp521r1_scalar_eq` | proved | `scalar_eq_spec` (spec_scalar.v) | `body_scalar_eq` (verif_scb_eq.v) |
| `secp521r1_scalar_cmov` | proved | `scalar_cmov_spec` (spec_scalar.v) | `body_scalar_cmov` (verif_sca_cmov.v) |
| `secp521r1_scalar_clear` | proved | `scalar_clear_spec` (spec_scalar.v) | `body_scalar_clear` (verif_sca_basic.v) |
| `secp521r1_scalar_set_b66_seckey` | proved | `scalar_set_b66_seckey_spec` (spec_scalar.v) | `body_scalar_set_b66_seckey` (verif_sce_set_b66_seckey.v) |
| `secp521r1_scalar_verify` | proved | `scalar_verify_spec` (spec_scalar.v) | `body_scalar_verify` (verif_sca_basic.v) |
| `secp521r1_ge_verify` | proved | `ge_verify_spec` (spec_group.v) | `body_ge_verify` (verif_gs_basic.v) |
| `secp521r1_gej_verify` | proved | `gej_verify_spec` (spec_group.v) | `body_gej_verify` (verif_gs_basic.v) |
| `secp521r1_ge_impl_set_gej_zinv` | proved | `ge_set_gej_zinv_impl_spec` (spec_group.v) | `body_ge_set_gej_zinv_impl` (verif_gs_zinv.v) |
| `secp521r1_ge_set_gej_zinv` | proved | `ge_set_gej_zinv_spec` (spec_group.v) | `body_ge_set_gej_zinv` (verif_gs_zinv.v) |
| `secp521r1_ge_impl_set_xy` | proved | `ge_set_xy_impl_spec` (spec_group.v) | `body_ge_set_xy_impl` (verif_gs_set.v) |
| `secp521r1_ge_set_xy` | proved | `ge_set_xy_spec` (spec_group.v) | `body_ge_set_xy` (verif_gs_set.v) |
| `secp521r1_ge_impl_is_infinity` | proved | `ge_is_infinity_impl_spec` (spec_group.v) | `body_ge_is_infinity_impl` (verif_gs_set.v) |
| `secp521r1_ge_is_infinity` | proved | `ge_is_infinity_spec` (spec_group.v) | `body_ge_is_infinity` (verif_gs_set.v) |
| `secp521r1_ge_impl_neg` | proved | `ge_neg_impl_spec` (spec_group.v) | `body_ge_neg_impl` (verif_gs_neg.v) |
| `secp521r1_ge_neg` | proved | `ge_neg_spec` (spec_group.v) | `body_ge_neg` (verif_gs_neg.v) |
| `secp521r1_ge_impl_set_gej` | proved | `ge_set_gej_impl_spec` (spec_group.v) | `body_ge_set_gej_impl` (verif_gm_set_gej.v) |
| `secp521r1_ge_set_gej` | proved | `ge_set_gej_spec` (spec_group.v) | `body_ge_set_gej` (verif_gm_set_gej.v) |
| `secp521r1_ge_impl_set_gej_var` | proved | `ge_set_gej_var_impl_spec` (spec_group.v) | `body_ge_set_gej_var_impl` (verif_gm_set_gej.v) |
| `secp521r1_ge_set_gej_var` | proved | `ge_set_gej_var_spec` (spec_group.v) | `body_ge_set_gej_var` (verif_gm_set_gej.v) |
| `secp521r1_ge_impl_set_all_gej_var` | proved | `ge_set_all_gej_var_impl_spec` (gb_spec.v) | `body_ge_set_all_gej_var_impl` (verif_gb_set_all.v) |
| `secp521r1_ge_set_all_gej_var` | proved | `ge_set_all_gej_var_spec` (gb_spec.v) | `body_ge_set_all_gej_var` (verif_gb_set_all.v) |
| `secp521r1_gej_set_infinity` | proved | `gej_set_infinity_spec` (spec_group.v) | `body_gej_set_infinity` (verif_gs_basic.v) |
| `secp521r1_ge_set_infinity` | proved | `ge_set_infinity_spec` (spec_group.v) | `body_ge_set_infinity` (verif_gs_basic.v) |
| `secp521r1_gej_clear` | proved | `gej_clear_spec` (verif_gs_clear.v) | `body_gej_clear` (verif_gs_clear.v) |
| `secp521r1_ge_clear` | proved | `ge_clear_spec` (verif_gs_clear.v) | `body_ge_clear` (verif_gs_clear.v) |
| `secp521r1_ge_copy` | proved | `ge_copy_spec` (spec_group.v) | `body_ge_copy` (verif_gs_basic.v) |
| `secp521r1_gej_copy` | proved | `gej_copy_spec` (spec_group.v) | `body_gej_copy` (verif_gs_basic.v) |
| `secp521r1_ge_impl_set_xo_var` | proved | `ge_set_xo_var_impl_spec` (spec_group.v) | `body_ge_set_xo_var_impl` (verif_gm_xo.v) |
| `secp521r1_ge_set_xo_var` | proved | `ge_set_xo_var_spec` (spec_group.v) | `body_ge_set_xo_var` (verif_gm_xo.v) |
| `secp521r1_gej_impl_set_ge` | proved | `gej_set_ge_impl_spec` (spec_group.v) | `body_gej_set_ge_impl` (verif_gs_set.v) |
| `secp521r1_gej_set_ge` | proved | `gej_set_ge_spec` (spec_group.v) | `body_gej_set_ge` (verif_gs_set.v) |
| `secp521r1_gej_impl_eq_var` | proved | `gej_eq_var_impl_spec` (spec_group.v) | `body_gej_eq_var_impl` (verif_gm_gej_eq.v) |
| `secp521r1_gej_eq_var` | proved | `gej_eq_var_spec` (spec_group.v) | `body_gej_eq_var` (verif_gm_gej_eq.v) |
| `secp521r1_gej_impl_eq_ge_var` | proved | `gej_eq_ge_var_impl_spec` (spec_group.v) | `body_gej_eq_ge_var_impl` (verif_gm_gej_eq.v) |
| `secp521r1_gej_eq_ge_var` | proved | `gej_eq_ge_var_spec` (spec_group.v) | `body_gej_eq_ge_var` (verif_gm_gej_eq.v) |
| `secp521r1_ge_impl_eq_var` | proved | `ge_eq_var_impl_spec` (spec_group.v) | `body_ge_eq_var_impl` (verif_gm_eq.v) |
| `secp521r1_ge_eq_var` | proved | `ge_eq_var_spec` (spec_group.v) | `body_ge_eq_var` (verif_gm_eq.v) |
| `secp521r1_gej_impl_neg` | proved | `gej_neg_impl_spec` (spec_group.v) | `body_gej_neg_impl` (verif_gs_neg.v) |
| `secp521r1_gej_neg` | proved | `gej_neg_spec` (spec_group.v) | `body_gej_neg` (verif_gs_neg.v) |
| `secp521r1_gej_impl_is_infinity` | proved | `gej_is_infinity_impl_spec` (spec_group.v) | `body_gej_is_infinity_impl` (verif_gs_set.v) |
| `secp521r1_gej_is_infinity` | proved | `gej_is_infinity_spec` (spec_group.v) | `body_gej_is_infinity` (verif_gs_set.v) |
| `secp521r1_ge_impl_is_valid_var` | proved | `ge_is_valid_var_impl_spec` (spec_group.v) | `body_ge_is_valid_var_impl` (verif_gm_valid.v) |
| `secp521r1_ge_is_valid_var` | proved | `ge_is_valid_var_spec` (spec_group.v) | `body_ge_is_valid_var` (verif_gm_valid.v) |
| `secp521r1_gej_impl_double` | proved | `gej_double_impl_spec` (spec_group.v) | `body_gej_double_impl` (verif_gej_double.v) |
| `secp521r1_gej_double` | proved | `gej_double_spec` (spec_group.v) | `body_gej_double` (verif_gej_double.v) |
| `secp521r1_gej_impl_double_var` | proved | `gej_double_var_impl_spec` (spec_group.v) | `body_gej_double_var_impl` (verif_ga_double_var.v) |
| `secp521r1_gej_double_var` | proved | `gej_double_var_spec` (spec_group.v) | `body_gej_double_var` (verif_ga_double_var.v) |
| `secp521r1_gej_impl_add_var` | proved | `gej_add_var_impl_spec` (spec_group.v) | `body_gej_add_var_impl` (verif_ga_add_var.v) |
| `secp521r1_gej_add_var` | proved | `gej_add_var_spec` (spec_group.v) | `body_gej_add_var` (verif_ga_add_var.v) |
| `secp521r1_gej_impl_add_ge_var` | proved | `gej_add_ge_var_impl_spec` (spec_group.v) | `body_gej_add_ge_var_impl` (verif_ga_add_ge_var.v) |
| `secp521r1_gej_add_ge_var` | proved | `gej_add_ge_var_spec` (spec_group.v) | `body_gej_add_ge_var` (verif_ga_add_ge_var.v) |
| `secp521r1_gej_impl_add_ge` | proved | `gej_add_ge_impl_spec` (spec_group.v) | `body_gej_add_ge_impl` (verif_gc_add_ge.v) |
| `secp521r1_gej_add_ge` | proved | `gej_add_ge_spec` (spec_group.v) | `body_gej_add_ge` (verif_gc_add_ge.v) |
| `secp521r1_gej_impl_rescale` | proved | `gej_rescale_impl_spec` (spec_group.v) | `body_gej_rescale_impl` (verif_gs_zinv.v) |
| `secp521r1_gej_rescale` | proved | `gej_rescale_spec` (spec_group.v) | `body_gej_rescale` (verif_gs_zinv.v) |
| `secp521r1_ge_impl_to_storage` | proved | `ge_to_storage_impl_spec` (spec_group.v) | `body_ge_to_storage_impl` (verif_gs_storage.v) |
| `secp521r1_ge_to_storage` | proved | `ge_to_storage_spec` (spec_group.v) | `body_ge_to_storage` (verif_gs_storage.v) |
| `secp521r1_ge_from_storage` | proved | `ge_from_storage_spec` (spec_group.v) | `body_ge_from_storage` (verif_gs_storage.v) |
| `secp521r1_ge_storage_cmov` | proved | `ge_storage_cmov_spec` (spec_group.v) | `body_ge_storage_cmov` (verif_gs_storage.v) |
| `secp521r1_ge_impl_is_in_correct_subgroup` | proved | `ge_is_in_correct_subgroup_impl_spec` (spec_group.v) | `body_ge_is_in_correct_subgroup_impl` (verif_gs_storage.v) |
| `secp521r1_ge_is_in_correct_subgroup` | proved | `ge_is_in_correct_subgroup_spec` (verif_gs_storage.v) | `body_ge_is_in_correct_subgroup` (verif_gs_storage.v) |
| `secp521r1_ge_impl_to_bytes` | proved | `ge_to_bytes_impl_spec` (by_spec.v) | `body_ge_impl_to_bytes` (verif_by_bytes.v) |
| `secp521r1_ge_to_bytes` | proved | `ge_to_bytes_spec` (by_spec.v) | `body_ge_to_bytes` (verif_by_bytes.v) |
| `secp521r1_ge_impl_from_bytes` | proved | `ge_from_bytes_impl_spec` (by_spec.v) | `body_ge_impl_from_bytes` (verif_by_bytes.v) |
| `secp521r1_ge_from_bytes` | proved | `ge_from_bytes_spec` (by_spec.v) | `body_ge_from_bytes` (verif_by_bytes.v) |
| `secp521r1_ecmult_odd_multiples_table_gej` | proved | `ecmult_odd_multiples_table_gej_spec` (spec_ecmult.v) | `body_ecmult_odd_multiples_table_gej` (verif_ea_odd_multiples.v) |
| `secp521r1_ecmult_table_verify` | proved | `ecmult_table_verify_spec` (spec_ecmult.v) | `body_ecmult_table_verify` (verif_ea_table_get.v) |
| `secp521r1_ecmult_table_get_ge` | proved | `ecmult_table_get_ge_spec` (spec_ecmult.v) | `body_ecmult_table_get_ge` (verif_ea_table_get.v) |
| `secp521r1_ecmult_table_get_ge_storage` | proved | `ecmult_table_get_ge_storage_spec` (spec_ecmult.v) | `body_ecmult_table_get_ge_storage` (verif_ea_table_get.v) |
| `secp521r1_ecmult_wnaf` | proved | `ecmult_wnaf_spec` (spec_ecmult.v) | `body_ecmult_wnaf` (verif_eb_wnaf.v) |
| `secp521r1_ecmult_wnaf_small` | proved | `ecmult_wnaf_small_spec` (spec_ecmult.v) | `body_ecmult_wnaf_small` (verif_eb_wnaf_small.v) |
| `secp521r1_ecmult_strauss_wnaf` | proved | `ecmult_strauss_wnaf_spec` (spec_ecmult.v) | `body_ecmult_strauss_wnaf` (verif_ec_strauss.v) |
| `secp521r1_ecmult` | proved | `ecmult_spec` (spec_ecmult.v) | `body_ecmult` (verif_ec_ecmult.v) |
| `secp521r1_ecmult_gen_context_is_built` | proved | `ecmult_gen_context_is_built_spec` (spec_ecmult_gen.v) | `body_ecmult_gen_context_is_built` (verif_eg_built.v) |
| `secp521r1_ecmult_gen_gej` | proved | `ecmult_gen_gej_spec` (spec_ecmult_gen.v) | `body_ecmult_gen_gej` (verif_eg_gej.v) |
| `secp521r1_ecmult_gen_ge` | proved | `ecmult_gen_ge_spec` (spec_ecmult_gen.v) | `body_ecmult_gen_ge` (verif_eg_ge.v) |

160 functions: 159 proved, 1 assumed.

## What the theorem assumes

The hypotheses of `all_correct` (all_correct.v), in their order:

- `H_memcpy`: the function `memcpy` of the C library satisfies `memcpy_memvals_spec` (by_memvals.v).
- `H_memset`: the function `memset` of the C library satisfies `memset_spec` (mem_bytes.v).
- `H_secp256k1_memzero_explicit`: `secp256k1_memzero_explicit`, which is taken as an external function (it assigns the function memset to a pointer, which has no rule), satisfies `memzero_explicit_spec` (cl_spec.v).
