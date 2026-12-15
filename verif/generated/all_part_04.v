(** Part 04 of 9 of the proof of all_correct.v: the functions number 125 to 147 of the
    program, [secp521r1_fe_equal] to [secp521r1_scalar_cmov].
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
Require fv521.verif_ops_equal.
Require fv521.verif_inv_sqrt.
Require fv521.verif_sca_copy.
Require fv521.verif_sca_basic.
Require fv521.verif_scb_get_bits_limb32.
Require fv521.verif_scb_get_bits_var.
Require fv521.verif_scb_check_overflow.
Require fv521.verif_scc_reduce.
Require fv521.verif_scc_add.
Require fv521.verif_sce_set_b66.
Require fv521.verif_sce_get_b66.
Require fv521.verif_scb_is_zero.
Require fv521.verif_scd_negate.
Require fv521.verif_scd_half.
Require fv521.verif_scf_fold.
Require fv521.verif_scg_reduce_512.
Require fv521.verif_scg_mul_512.
Require fv521.verif_scg_mul.
Require fv521.verif_sch_split_261.
Require fv521.verif_scb_eq.
Require fv521.verif_sca_cmov.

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

Lemma part_04 :
  semax_func Vprog Gfull (Genv.globalenv prog_ext) (funs_slice 125 23) (G_slice 125 23).
Proof using Espec H_memcpy H_memset H_secp256k1_memzero_explicit.
  part_start.
  (* secp521r1_fe_equal *) part_body verif_ops_equal.body_fe_equal.
  (* secp521r1_fe_sqrt *) part_body verif_inv_sqrt.body_fe_sqrt.
  (* secp521r1_fe_verify *) part_body verif_ops_equal.body_fe_verify.
  (* secp521r1_fe_verify_magnitude *) part_body verif_ops_equal.body_fe_verify_magnitude.
  (* secp521r1_scalar_copy *) part_body verif_sca_copy.body_scalar_copy.
  (* secp521r1_scalar_set_int *) part_body verif_sca_basic.body_scalar_set_int.
  (* secp521r1_scalar_get_bits_limb32 *) part_body verif_scb_get_bits_limb32.body_scalar_get_bits_limb32.
  (* secp521r1_scalar_get_bits_var *) part_body verif_scb_get_bits_var.body_scalar_get_bits_var.
  (* secp521r1_scalar_check_overflow *) part_body verif_scb_check_overflow.body_scalar_check_overflow.
  (* secp521r1_scalar_reduce *) part_body verif_scc_reduce.body_scalar_reduce.
  (* secp521r1_scalar_add *) part_body verif_scc_add.body_scalar_add.
  (* secp521r1_scalar_set_b66 *) part_body verif_sce_set_b66.body_scalar_set_b66.
  (* secp521r1_scalar_get_b66 *) part_body verif_sce_get_b66.body_scalar_get_b66.
  (* secp521r1_scalar_is_zero *) part_body verif_scb_is_zero.body_scalar_is_zero.
  (* secp521r1_scalar_negate *) part_body verif_scd_negate.body_scalar_negate.
  (* secp521r1_scalar_half *) part_body verif_scd_half.body_scalar_half.
  (* secp521r1_scalar_fold *) part_body verif_scf_fold.body_scalar_fold.
  (* secp521r1_scalar_reduce_512 *) part_body verif_scg_reduce_512.body_scalar_reduce_512.
  (* secp521r1_scalar_mul_512 *) part_body verif_scg_mul_512.body_scalar_mul_512.
  (* secp521r1_scalar_mul *) part_body verif_scg_mul.body_scalar_mul.
  (* secp521r1_scalar_split_261 *) part_body verif_sch_split_261.body_scalar_split_261.
  (* secp521r1_scalar_eq *) part_body verif_scb_eq.body_scalar_eq.
  (* secp521r1_scalar_cmov *) part_body verif_sca_cmov.body_scalar_cmov.
  apply semax_func_nil.
Qed.

End Part.
