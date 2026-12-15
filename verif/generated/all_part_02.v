(** Part 02 of 9 of the proof of all_correct.v: the functions number 79 to 101 of the
    program, [secp256k1_i128_accum_mul] to [secp521r1_fe_impl_normalizes_to_zero_var].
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
Require Import fv521.spec_hash.
Require Import fv521.spec_schnorr.
Require Import fv521.by_memvals.
Require Import fv521.mem_bytes.
Require fv521.i128_spec.
Require fv521.spec_inv_signed62.
Require fv521.gb_spec.
Require fv521.verif_gs_clear.
Require fv521.verif_gs_storage.
Require Import fv521.generated.all_defs.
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
Require fv521.verif_fe_mul_inner.
Require fv521.verif_sqr_inner.
Require fv521.verif_sqrn_inner.
Require fv521.verif_ops_copy.
Require fv521.verif_cl_bounds.
Require fv521.verif_norm.
Require fv521.verif_norm_weak.
Require fv521.verif_norm_var.
Require fv521.verif_norm_zero.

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

Lemma part_02 :
  semax_func Vprog Gfull (Genv.globalenv prog_ext) (funs_slice 79 23) (G_slice 79 23).
Proof using Espec H_memcpy H_memset H_secp256k1_memzero_explicit.
  part_start.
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
  (* secp521r1_fe_mul_inner *) part_body verif_fe_mul_inner.body_fe_mul_inner.
  (* secp521r1_fe_sqr_inner *) part_body verif_sqr_inner.body_fe_sqr_inner.
  (* secp521r1_fe_sqrn_inner *) part_body verif_sqrn_inner.body_fe_sqrn_inner.
  (* secp521r1_fe_copy *) part_body verif_ops_copy.body_fe_copy.
  (* secp521r1_fe_impl_get_bounds *) part_body verif_cl_bounds.body_fe_get_bounds.
  (* secp521r1_fe_impl_normalize *) part_body verif_norm.body_fe_normalize.
  (* secp521r1_fe_impl_normalize_weak *) part_body verif_norm_weak.body_fe_normalize_weak.
  (* secp521r1_fe_impl_normalize_var *) part_body verif_norm_var.body_fe_normalize_var.
  (* secp521r1_fe_impl_normalizes_to_zero *) part_body verif_norm_zero.body_fe_normalizes_to_zero.
  (* secp521r1_fe_impl_normalizes_to_zero_var *) part_body verif_norm_zero.body_fe_normalizes_to_zero_var.
  apply semax_func_nil.
Qed.

End Part.
