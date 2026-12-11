(** Part 06 of 7 of the proof of all_correct.v: the functions number 176 to 199 of the
    program, [secp521r1_gej_eq_ge_var] to [secp521r1_ge_from_storage].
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
Require fv521.verif_gm_gej_eq.
Require fv521.verif_gm_eq.
Require fv521.verif_gs_neg.
Require fv521.verif_gs_set.
Require fv521.verif_gm_valid.
Require fv521.verif_gej_double.
Require fv521.verif_ga_double_var.
Require fv521.verif_ga_add_var.
Require fv521.verif_ga_add_ge_var.
Require fv521.verif_gc_add_ge.
Require fv521.verif_gs_zinv.
Require fv521.verif_gs_storage.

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

Lemma part_06 :
  semax_func Vprog Gfull (Genv.globalenv prog_ext) (funs_slice 176 24) (G_slice 176 24).
Proof using Espec H_memcpy H_memset H_secp256k1_memzero_explicit.
  part_start.
  (* secp521r1_gej_eq_ge_var *) part_body verif_gm_gej_eq.body_gej_eq_ge_var.
  (* secp521r1_ge_impl_eq_var *) part_body verif_gm_eq.body_ge_eq_var_impl.
  (* secp521r1_ge_eq_var *) part_body verif_gm_eq.body_ge_eq_var.
  (* secp521r1_gej_impl_neg *) part_body verif_gs_neg.body_gej_neg_impl.
  (* secp521r1_gej_neg *) part_body verif_gs_neg.body_gej_neg.
  (* secp521r1_gej_impl_is_infinity *) part_body verif_gs_set.body_gej_is_infinity_impl.
  (* secp521r1_gej_is_infinity *) part_body verif_gs_set.body_gej_is_infinity.
  (* secp521r1_ge_impl_is_valid_var *) part_body verif_gm_valid.body_ge_is_valid_var_impl.
  (* secp521r1_ge_is_valid_var *) part_body verif_gm_valid.body_ge_is_valid_var.
  (* secp521r1_gej_impl_double *) part_body verif_gej_double.body_gej_double_impl.
  (* secp521r1_gej_double *) part_body verif_gej_double.body_gej_double.
  (* secp521r1_gej_impl_double_var *) part_body verif_ga_double_var.body_gej_double_var_impl.
  (* secp521r1_gej_double_var *) part_body verif_ga_double_var.body_gej_double_var.
  (* secp521r1_gej_impl_add_var *) part_body verif_ga_add_var.body_gej_add_var_impl.
  (* secp521r1_gej_add_var *) part_body verif_ga_add_var.body_gej_add_var.
  (* secp521r1_gej_impl_add_ge_var *) part_body verif_ga_add_ge_var.body_gej_add_ge_var_impl.
  (* secp521r1_gej_add_ge_var *) part_body verif_ga_add_ge_var.body_gej_add_ge_var.
  (* secp521r1_gej_impl_add_ge *) part_body verif_gc_add_ge.body_gej_add_ge_impl.
  (* secp521r1_gej_add_ge *) part_body verif_gc_add_ge.body_gej_add_ge.
  (* secp521r1_gej_impl_rescale *) part_body verif_gs_zinv.body_gej_rescale_impl.
  (* secp521r1_gej_rescale *) part_body verif_gs_zinv.body_gej_rescale.
  (* secp521r1_ge_impl_to_storage *) part_body verif_gs_storage.body_ge_to_storage_impl.
  (* secp521r1_ge_to_storage *) part_body verif_gs_storage.body_ge_to_storage.
  (* secp521r1_ge_from_storage *) part_body verif_gs_storage.body_ge_from_storage.
  apply semax_func_nil.
Qed.

End Part.
