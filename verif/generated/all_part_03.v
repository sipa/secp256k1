(** Part 03 of 7 of the proof of all_correct.v: the functions number 104 to 127 of the
    program, [secp521r1_fe_impl_get_b66] to [secp521r1_scalar_get_bits_limb32].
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
Require fv521.verif_conv_b66.
Require fv521.verif_ops_negate.
Require fv521.verif_ops_mul_int.
Require fv521.verif_fe_add.
Require fv521.verif_fe_mul.
Require fv521.verif_sqr_wrappers.
Require fv521.verif_ops_cmov.
Require fv521.verif_ops_half.
Require fv521.verif_conv_storage.
Require fv521.verif_inv_signed62.
Require fv521.verif_inv.
Require fv521.verif_cl_clear.
Require fv521.verif_ops_equal.
Require fv521.verif_inv_sqrt.
Require fv521.verif_sca_copy.
Require fv521.verif_sca_basic.
Require fv521.verif_scb_get_bits_limb32.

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

Lemma part_03 :
  semax_func Vprog Gfull (Genv.globalenv prog_ext) (funs_slice 104 24) (G_slice 104 24).
Proof using Espec H_memcpy H_memset H_secp256k1_memzero_explicit.
  part_start.
  (* secp521r1_fe_impl_get_b66 *) part_body verif_conv_b66.body_fe_get_b66.
  (* secp521r1_fe_impl_negate_unchecked *) part_body verif_ops_negate.body_fe_negate.
  (* secp521r1_fe_impl_mul_int_unchecked *) part_body verif_ops_mul_int.body_fe_mul_int.
  (* secp521r1_fe_impl_add *) part_body verif_fe_add.body_fe_add.
  (* secp521r1_fe_impl_mul *) part_body verif_fe_mul.body_fe_mul.
  (* secp521r1_fe_impl_sqr *) part_body verif_sqr_wrappers.body_fe_sqr.
  (* secp521r1_fe_impl_sqrn *) part_body verif_sqr_wrappers.body_fe_sqrn.
  (* secp521r1_fe_impl_cmov *) part_body verif_ops_cmov.body_fe_cmov.
  (* secp521r1_fe_impl_half *) part_body verif_ops_half.body_fe_half.
  (* secp521r1_fe_storage_cmov *) part_body verif_conv_storage.body_fe_storage_cmov.
  (* secp521r1_fe_impl_to_storage *) part_body verif_conv_storage.body_fe_to_storage.
  (* secp521r1_fe_impl_from_storage *) part_body verif_conv_storage.body_fe_from_storage.
  (* secp521r1_fe_from_signed62 *) part_body verif_inv_signed62.body_fe_from_signed62.
  (* secp521r1_fe_to_signed62 *) part_body verif_inv_signed62.body_fe_to_signed62.
  (* secp521r1_fe_impl_inv *) part_body verif_inv.body_fe_inv.
  (* secp521r1_fe_impl_inv_var *) part_body verif_inv.body_fe_inv_var.
  (* secp521r1_fe_clear *) part_body verif_cl_clear.body_fe_clear.
  (* secp521r1_fe_equal *) part_body verif_ops_equal.body_fe_equal.
  (* secp521r1_fe_sqrt *) part_body verif_inv_sqrt.body_fe_sqrt.
  (* secp521r1_fe_verify *) part_body verif_ops_equal.body_fe_verify.
  (* secp521r1_fe_verify_magnitude *) part_body verif_ops_equal.body_fe_verify_magnitude.
  (* secp521r1_scalar_copy *) part_body verif_sca_copy.body_scalar_copy.
  (* secp521r1_scalar_set_int *) part_body verif_sca_basic.body_scalar_set_int.
  (* secp521r1_scalar_get_bits_limb32 *) part_body verif_scb_get_bits_limb32.body_scalar_get_bits_limb32.
  apply semax_func_nil.
Qed.

End Part.
