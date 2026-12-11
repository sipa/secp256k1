(** Part 01 of 7 of the proof of all_correct.v: the functions number 0 to 79 of the
    program, [__compcert_va_int32] to [secp256k1_modinv64_divsteps_62_var].
    Written by gen_all.py; do not edit. *)
Require Import fv521.base.
Require Import VST.floyd.extcall_lemmas.
Require Import fv521.spec_int128.
Require Import fv521.spec_fe_inner.
Require Import fv521.spec_modinv_inner.
Require Import fv521.spec_modinv.
Require Import fv521.spec_fe.
Require Import fv521.spec_group.
Require Import fv521.cl_spec.
Require Import fv521.by_spec.
Require Import fv521.spec_scalar.
Require Import fv521.spec_ecmult.
Require Import fv521.spec_rotr32.
Require Import fv521.spec_ecmult_gen.
Require Import fv521.by_memvals.
Require Import fv521.mem_bytes.
Require fv521.i128_spec.
Require fv521.spec_inv_signed62.
Require fv521.gb_spec.
Require fv521.verif_gs_clear.
Require fv521.verif_gs_storage.
Require Import fv521.generated.all_defs.
Require fv521.verif_cl_clear.
Require fv521.verif_ctz.
Require fv521.verif_sca_read_be64.
Require fv521.verif_sca_write_be64.
Require fv521.verif_eg_rotr32.
Require fv521.verif_i128.
Require fv521.verif_mi1_mul128.
Require fv521.verif_sca_i128.
Require fv521.verif_mi1_mul.
Require fv521.verif_mi1_accum.
Require fv521.verif_mi1_rshift.
Require fv521.verif_mi1_to.
Require fv521.verif_mi2_divsteps_var.

Section Part.

Context {Espec : OracleKind}.

(** The assumptions. *)
Hypothesis H_memcpy :
  external_ok (EF_external "memcpy"
                 (mksignature (AST.Xptr :: AST.Xptr :: AST.Xlong :: nil) AST.Xptr cc_default))
              (snd memcpy_memvals_spec).
Hypothesis H_memset :
  external_ok (EF_external "memset"
                 (mksignature (AST.Xptr :: AST.Xint :: AST.Xlong :: nil) AST.Xptr cc_default))
              (snd mem_bytes.memset_spec).
Hypothesis H_secp256k1_memzero_explicit :
  external_ok (EF_external "secp256k1_memzero_explicit"
                 (mksignature (AST.Xptr :: AST.Xlong :: nil) AST.Xvoid cc_default))
              (snd memzero_explicit_spec).

Lemma part_01 :
  semax_func Vprog Gfull (Genv.globalenv prog_ext) (funs_slice 0 80) (G_slice 0 80).
Proof using Espec H_memcpy H_memset H_secp256k1_memzero_explicit.
  part_start.
  (* __compcert_va_int32 *) part_vacuous_ext.
  (* __compcert_va_int64 *) part_vacuous_ext.
  (* __compcert_va_float64 *) part_vacuous_ext.
  (* __compcert_va_composite *) part_vacuous_ext.
  (* __compcert_i64_dtos *) part_vacuous_ext.
  (* __compcert_i64_dtou *) part_vacuous_ext.
  (* __compcert_i64_stod *) part_vacuous_ext.
  (* __compcert_i64_utod *) part_vacuous_ext.
  (* __compcert_i64_stof *) part_vacuous_ext.
  (* __compcert_i64_utof *) part_vacuous_ext.
  (* __compcert_i64_sdiv *) part_vacuous_ext.
  (* __compcert_i64_udiv *) part_vacuous_ext.
  (* __compcert_i64_smod *) part_vacuous_ext.
  (* __compcert_i64_umod *) part_vacuous_ext.
  (* __compcert_i64_shl *) part_vacuous_ext.
  (* __compcert_i64_shr *) part_vacuous_ext.
  (* __compcert_i64_sar *) part_vacuous_ext.
  (* __compcert_i64_smulh *) part_vacuous_ext.
  (* __compcert_i64_umulh *) part_vacuous_ext.
  (* __builtin_ais_annot *) part_vacuous_ext.
  (* __builtin_bswap64 *) part_vacuous_ext.
  (* __builtin_bswap *) part_vacuous_ext.
  (* __builtin_bswap32 *) part_vacuous_ext.
  (* __builtin_bswap16 *) part_vacuous_ext.
  (* __builtin_clz *) part_vacuous_ext.
  (* __builtin_clzl *) part_vacuous_ext.
  (* __builtin_clzll *) part_vacuous_ext.
  (* __builtin_ctz *) part_vacuous_ext.
  (* __builtin_ctzl *) part_vacuous_ext.
  (* __builtin_ctzll *) part_vacuous_ext.
  (* __builtin_fabs *) part_vacuous_ext.
  (* __builtin_fabsf *) part_vacuous_ext.
  (* __builtin_fsqrt *) part_vacuous_ext.
  (* __builtin_sqrt *) part_vacuous_ext.
  (* __builtin_memcpy_aligned *) part_vacuous_ext.
  (* __builtin_sel *) part_vacuous_ext.
  (* __builtin_annot *) part_vacuous_ext.
  (* __builtin_annot_intval *) part_vacuous_ext.
  (* __builtin_membar *) part_vacuous_ext.
  (* __builtin_va_start *) part_vacuous_ext.
  (* __builtin_va_arg *) part_vacuous_ext.
  (* __builtin_va_copy *) part_vacuous_ext.
  (* __builtin_va_end *) part_vacuous_ext.
  (* __builtin_unreachable *) part_vacuous_ext.
  (* __builtin_expect *) part_vacuous_ext.
  (* __builtin_fmax *) part_vacuous_ext.
  (* __builtin_fmin *) part_vacuous_ext.
  (* __builtin_fmadd *) part_vacuous_ext.
  (* __builtin_fmsub *) part_vacuous_ext.
  (* __builtin_fnmadd *) part_vacuous_ext.
  (* __builtin_fnmsub *) part_vacuous_ext.
  (* __builtin_read16_reversed *) part_vacuous_ext.
  (* __builtin_read32_reversed *) part_vacuous_ext.
  (* __builtin_write16_reversed *) part_vacuous_ext.
  (* __builtin_write32_reversed *) part_vacuous_ext.
  (* __builtin_debug *) part_vacuous_ext.
  (* memcpy *) part_external H_memcpy
    ltac:(apply typecheck_return_value_sep; cbn [fold_right_sepcon]; apply memcpy_memvals_ret_ok).
  (* memset *) part_external H_memset
    ltac:(apply typecheck_return_value_sep; cbn [fold_right_sepcon]; apply memset_ret_ok).
  (* secp256k1_memzero_explicit *) part_assumed H_secp256k1_memzero_explicit.
  (* secp256k1_memclear_explicit *) part_body verif_cl_clear.body_memclear_explicit.
  (* secp256k1_ctz64_var_debruijn *) part_body verif_ctz.body_ctz64_var_debruijn.
  (* secp256k1_ctz64_var *) part_body verif_ctz.body_ctz64_var.
  (* secp256k1_read_be64 *) part_body verif_sca_read_be64.body_read_be64.
  (* secp256k1_write_be64 *) part_body verif_sca_write_be64.body_write_be64.
  (* secp256k1_rotr32 *) part_body verif_eg_rotr32.body_rotr32.
  (* secp256k1_umul128 *) part_body verif_i128.body_umul128.
  (* secp256k1_mul128 *) part_body verif_mi1_mul128.body_mul128.
  (* secp256k1_u128_mul *) part_body verif_i128.body_u128_mul.
  (* secp256k1_u128_accum_mul *) part_body verif_i128.body_u128_accum_mul.
  (* secp256k1_u128_accum_u64 *) part_body verif_i128.body_u128_accum_u64.
  (* secp256k1_u128_rshift *) part_body verif_i128.body_u128_rshift.
  (* secp256k1_u128_to_u64 *) part_body verif_i128.body_u128_to_u64.
  (* secp256k1_u128_hi_u64 *) part_body verif_sca_i128.body_u128_hi_u64.
  (* secp256k1_u128_from_u64 *) part_body verif_sca_i128.body_u128_from_u64.
  (* secp256k1_i128_mul *) part_body verif_mi1_mul.body_i128_mul.
  (* secp256k1_i128_accum_mul *) part_body verif_mi1_accum.body_i128_accum_mul.
  (* secp256k1_i128_rshift *) part_body verif_mi1_rshift.body_i128_rshift.
  (* secp256k1_i128_to_u64 *) part_body verif_mi1_to.body_i128_to_u64.
  (* secp256k1_i128_to_i64 *) part_body verif_mi1_to.body_i128_to_i64.
  (* secp256k1_modinv64_divsteps_62_var *) part_body verif_mi2_divsteps_var.body_divsteps_62_var.
  apply semax_func_nil.
Qed.

End Part.
