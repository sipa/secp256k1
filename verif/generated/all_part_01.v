(** Part 01 of 1 of the proof of all_correct.v: the functions number 0 to 72 of the
    program, [__compcert_va_int32] to [secp256k1_modinv64_521_var].
    Written by gen_all.py; do not edit. *)
Require Import fv521.base.
Require Import VST.floyd.extcall_lemmas.
Require Import fv521.spec_modinv_inner.
Require Import fv521.spec_modinv.
Require Import fv521.generated.all_defs.
Require fv521.verif_ctz.
Require fv521.verif_mi1_mul128.
Require fv521.verif_mi1_mul.
Require fv521.verif_mi1_accum.
Require fv521.verif_mi1_rshift.
Require fv521.verif_mi1_to.
Require fv521.verif_mi2_divsteps_var.
Require fv521.verif_mi1_copy.
Require fv521.verif_mi6_normalize.
Require fv521.verif_mi3_divsteps_61.
Require fv521.verif_mi5_update_de.
Require fv521.verif_mi4_update_fg.
Require fv521.verif_mi4_update_fg_var.
Require fv521.verif_mi8_modinv.
Require fv521.cv_converge.
Require fv521.verif_mi7_modinv_var.

Section Part.

Context {Espec : OracleKind}.

(** The assumptions. *)

Lemma part_01 :
  semax_func Vprog Gfull (Genv.globalenv prog_ext) (funs_slice 0 73) (G_slice 0 73).
Proof using Espec.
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
  (* secp256k1_ctz64_var_debruijn *) part_body verif_ctz.body_ctz64_var_debruijn.
  (* secp256k1_ctz64_var *) part_body verif_ctz.body_ctz64_var.
  (* secp256k1_mul128 *) part_body verif_mi1_mul128.body_mul128.
  (* secp256k1_i128_mul *) part_body verif_mi1_mul.body_i128_mul.
  (* secp256k1_i128_accum_mul *) part_body verif_mi1_accum.body_i128_accum_mul.
  (* secp256k1_i128_rshift *) part_body verif_mi1_rshift.body_i128_rshift.
  (* secp256k1_i128_to_u64 *) part_body verif_mi1_to.body_i128_to_u64.
  (* secp256k1_i128_to_i64 *) part_body verif_mi1_to.body_i128_to_i64.
  (* secp256k1_modinv64_divsteps_62_var *) part_body verif_mi2_divsteps_var.body_divsteps_62_var.
  (* secp256k1_modinv64_521_signed62_copy *) part_body verif_mi1_copy.body_signed62_copy.
  (* secp256k1_modinv64_521_normalize_62 *) part_body verif_mi6_normalize.body_normalize_62.
  (* secp256k1_modinv64_521_divsteps_61 *) part_body verif_mi3_divsteps_61.body_divsteps_61.
  (* secp256k1_modinv64_521_update_de_62 *) part_body verif_mi5_update_de.body_update_de_62.
  (* secp256k1_modinv64_521_update_fg_62 *) part_body verif_mi4_update_fg.body_update_fg_62.
  (* secp256k1_modinv64_521_update_fg_62_var *) part_body verif_mi4_update_fg_var.body_update_fg_62_var.
  (* secp256k1_modinv64_521 *) part_body (verif_mi8_modinv.body_modinv64_521 cv_converge.hdivsteps_converge_holds).
  (* secp256k1_modinv64_521_var *) part_body verif_mi7_modinv_var.body_modinv64_521_var.
  apply semax_func_nil.
Qed.

End Part.
