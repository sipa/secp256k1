(** Part 07 of 9 of the proof of all_correct.v: the functions number 194 to 216 of the
    program, [secp521r1_gej_add_var] to [secp521r1_ecmult_wnaf_small].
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
Require fv521.verif_ga_add_var.
Require fv521.verif_ga_add_ge_var.
Require fv521.verif_gc_add_ge.
Require fv521.verif_gs_zinv.
Require fv521.verif_gs_storage.
Require fv521.verif_by_bytes.
Require fv521.verif_ea_odd_multiples.
Require fv521.verif_ea_table_get.
Require fv521.verif_eb_wnaf.
Require fv521.verif_eb_wnaf_small.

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

Lemma part_07 :
  semax_func Vprog Gfull (Genv.globalenv prog_ext) (funs_slice 194 23) (G_slice 194 23).
Proof using Espec H_memcpy H_memset H_secp256k1_memzero_explicit.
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
  (* secp521r1_ecmult_odd_multiples_table_gej *) part_body verif_ea_odd_multiples.body_ecmult_odd_multiples_table_gej.
  (* secp521r1_ecmult_table_verify *) part_body verif_ea_table_get.body_ecmult_table_verify.
  (* secp521r1_ecmult_table_get_ge *) part_body verif_ea_table_get.body_ecmult_table_get_ge.
  (* secp521r1_ecmult_table_get_ge_storage *) part_body verif_ea_table_get.body_ecmult_table_get_ge_storage.
  (* secp521r1_ecmult_wnaf *) part_body verif_eb_wnaf.body_ecmult_wnaf.
  (* secp521r1_ecmult_wnaf_small *) part_body verif_eb_wnaf_small.body_ecmult_wnaf_small.
  apply semax_func_nil.
Qed.

End Part.
