(** Part 05 of 9 of the proof of all_correct.v: the functions number 148 to 170 of the
    program, [secp521r1_scalar_clear] to [secp521r1_ge_clear].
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
Require fv521.verif_sca_basic.
Require fv521.verif_sce_set_b66_seckey.
Require fv521.verif_gs_basic.
Require fv521.verif_gs_zinv.
Require fv521.verif_gs_set.
Require fv521.verif_gs_neg.
Require fv521.verif_gm_set_gej.
Require fv521.verif_gb_set_all.
Require fv521.verif_gs_clear.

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

Lemma part_05 :
  semax_func Vprog Gfull (Genv.globalenv prog_ext) (funs_slice 148 23) (G_slice 148 23).
Proof using Espec H_memcpy H_memset H_secp256k1_memzero_explicit.
  part_start.
  (* secp521r1_scalar_clear *) part_body verif_sca_basic.body_scalar_clear.
  (* secp521r1_scalar_set_b66_seckey *) part_body verif_sce_set_b66_seckey.body_scalar_set_b66_seckey.
  (* secp521r1_scalar_verify *) part_body verif_sca_basic.body_scalar_verify.
  (* secp521r1_ge_verify *) part_body verif_gs_basic.body_ge_verify.
  (* secp521r1_gej_verify *) part_body verif_gs_basic.body_gej_verify.
  (* secp521r1_ge_impl_set_gej_zinv *) part_body verif_gs_zinv.body_ge_set_gej_zinv_impl.
  (* secp521r1_ge_set_gej_zinv *) part_body verif_gs_zinv.body_ge_set_gej_zinv.
  (* secp521r1_ge_impl_set_xy *) part_body verif_gs_set.body_ge_set_xy_impl.
  (* secp521r1_ge_set_xy *) part_body verif_gs_set.body_ge_set_xy.
  (* secp521r1_ge_impl_is_infinity *) part_body verif_gs_set.body_ge_is_infinity_impl.
  (* secp521r1_ge_is_infinity *) part_body verif_gs_set.body_ge_is_infinity.
  (* secp521r1_ge_impl_neg *) part_body verif_gs_neg.body_ge_neg_impl.
  (* secp521r1_ge_neg *) part_body verif_gs_neg.body_ge_neg.
  (* secp521r1_ge_impl_set_gej *) part_body verif_gm_set_gej.body_ge_set_gej_impl.
  (* secp521r1_ge_set_gej *) part_body verif_gm_set_gej.body_ge_set_gej.
  (* secp521r1_ge_impl_set_gej_var *) part_body verif_gm_set_gej.body_ge_set_gej_var_impl.
  (* secp521r1_ge_set_gej_var *) part_body verif_gm_set_gej.body_ge_set_gej_var.
  (* secp521r1_ge_impl_set_all_gej_var *) part_body verif_gb_set_all.body_ge_set_all_gej_var_impl.
  (* secp521r1_ge_set_all_gej_var *) part_body verif_gb_set_all.body_ge_set_all_gej_var.
  (* secp521r1_gej_set_infinity *) part_body verif_gs_basic.body_gej_set_infinity.
  (* secp521r1_ge_set_infinity *) part_body verif_gs_basic.body_ge_set_infinity.
  (* secp521r1_gej_clear *) part_body verif_gs_clear.body_gej_clear.
  (* secp521r1_ge_clear *) part_body verif_gs_clear.body_ge_clear.
  apply semax_func_nil.
Qed.

End Part.
