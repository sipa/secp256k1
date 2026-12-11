(** Part 07 of 7 of the proof of all_correct.v: the functions number 200 to 217 of the
    program, [secp521r1_ge_storage_cmov] to [secp521r1_ecmult_gen_ge].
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
Require fv521.verif_gs_storage.
Require fv521.verif_by_bytes.
Require fv521.verif_ea_odd_multiples.
Require fv521.verif_ea_table_get.
Require fv521.verif_eb_wnaf.
Require fv521.verif_eb_wnaf_small.
Require fv521.verif_ec_strauss.
Require fv521.verif_ec_ecmult.
Require fv521.verif_eg_built.
Require fv521.verif_eg_gej.
Require fv521.verif_eg_ge.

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
  semax_func Vprog Gfull (Genv.globalenv prog_ext) (funs_slice 200 18) (G_slice 200 18).
Proof using Espec H_memcpy H_memset H_secp256k1_memzero_explicit.
  part_start.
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
  (* secp521r1_ecmult_strauss_wnaf *) part_body verif_ec_strauss.body_ecmult_strauss_wnaf.
  (* secp521r1_ecmult *) part_body verif_ec_ecmult.body_ecmult.
  (* secp521r1_ecmult_gen_context_is_built *) part_body verif_eg_built.body_ecmult_gen_context_is_built.
  (* secp521r1_ecmult_gen_gej *) part_body verif_eg_gej.body_ecmult_gen_gej.
  (* secp521r1_ecmult_gen_ge *) part_body verif_eg_ge.body_ecmult_gen_ge.
  apply semax_func_nil.
Qed.

End Part.
