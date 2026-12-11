(** Part 07 of 7 of the proof of all_correct.v: the functions number 189 to 205 of the
    program, [secp521r1_gej_add_var] to [secp521r1_ge_from_bytes].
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
Require Import fv521.by_memvals.
Require fv521.i128_spec.
Require fv521.spec_inv_signed62.
Require fv521.gb_spec.
Require fv521.verif_gs_clear.
Require fv521.verif_gs_storage.
Require Import fv521.generated.all_defs.
Require fv521.verif_ga_add_var.
Require fv521.verif_ga_add_ge_var.
Require fv521.verif_gc_add_ge.
Require fv521.verif_gs_zinv.
Require fv521.verif_gs_storage.
Require fv521.verif_by_bytes.

Section Part.

Context {Espec : OracleKind}.

(** The assumptions. *)
Hypothesis H_memcpy :
  external_ok (EF_external "memcpy"
                 (mksignature (AST.Xptr :: AST.Xptr :: AST.Xlong :: nil) AST.Xptr cc_default))
              (snd memcpy_memvals_spec).
Hypothesis H_secp256k1_memzero_explicit :
  external_ok (EF_external "secp256k1_memzero_explicit"
                 (mksignature (AST.Xptr :: AST.Xlong :: nil) AST.Xvoid cc_default))
              (snd memzero_explicit_spec).

Lemma part_07 :
  semax_func Vprog Gfull (Genv.globalenv prog_ext) (funs_slice 189 17) (G_slice 189 17).
Proof using Espec H_memcpy H_secp256k1_memzero_explicit.
  part_start.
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
  (* secp521r1_ge_storage_cmov *) part_body verif_gs_storage.body_ge_storage_cmov.
  (* secp521r1_ge_impl_is_in_correct_subgroup *) part_body verif_gs_storage.body_ge_is_in_correct_subgroup_impl.
  (* secp521r1_ge_is_in_correct_subgroup *) part_body verif_gs_storage.body_ge_is_in_correct_subgroup.
  (* secp521r1_ge_impl_to_bytes *) part_body verif_by_bytes.body_ge_impl_to_bytes.
  (* secp521r1_ge_to_bytes *) part_body verif_by_bytes.body_ge_to_bytes.
  (* secp521r1_ge_impl_from_bytes *) part_body verif_by_bytes.body_ge_impl_from_bytes.
  (* secp521r1_ge_from_bytes *) part_body verif_by_bytes.body_ge_from_bytes.
  apply semax_func_nil.
Qed.

End Part.
