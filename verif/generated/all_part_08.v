(** Part 08 of 9 of the proof of all_correct.v: the functions number 217 to 239 of the
    program, [secp521r1_ecmult_strauss_wnaf] to [secp521r1_schnorrsig_sha256_tagged].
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
Require fv521.verif_ec_strauss.
Require fv521.verif_ec_ecmult.
Require fv521.verif_sha_init.
Require fv521.verif_sha_midstate.
Require fv521.verif_sha_transform_impl.
Require fv521.verif_sha_transform.
Require fv521.verif_sha_write.
Require fv521.verif_sha_finalize.
Require fv521.verif_sha_tagged.
Require fv521.verif_eg_built.
Require fv521.verif_eg_gej.
Require fv521.verif_eg_ge.
Require fv521.verif_sb_declassify.
Require fv521.verif_sb_pubkey.
Require fv521.verif_sb_seckey.
Require fv521.verif_sk_seckey_verify.
Require fv521.verif_sk_pubkey_create_helper.
Require fv521.verif_sn_midstate.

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

Lemma part_08 :
  semax_func Vprog Gfull (Genv.globalenv prog_ext) (funs_slice 217 23) (G_slice 217 23).
Proof using Espec H_memcpy H_memset H_secp256k1_memzero_explicit.
  part_start.
  (* secp521r1_ecmult_strauss_wnaf *) part_body verif_ec_strauss.body_ecmult_strauss_wnaf.
  (* secp521r1_ecmult *) part_body verif_ec_ecmult.body_ecmult.
  (* secp256k1_sha256_initialize *) part_body verif_sha_init.body_sha256_initialize.
  (* secp256k1_sha256_initialize_midstate *) part_body verif_sha_midstate.body_sha256_initialize_midstate.
  (* secp256k1_sha256_transform_impl *) part_body verif_sha_transform_impl.body_sha256_transform_impl.
  (* secp256k1_sha256_transform *) part_body verif_sha_transform.body_sha256_transform.
  (* secp256k1_sha256_write *) part_body verif_sha_write.body_sha256_write.
  (* secp256k1_sha256_finalize *) part_body verif_sha_finalize.body_sha256_finalize.
  (* secp256k1_sha256_initialize_tagged *) part_body verif_sha_tagged.body_sha256_initialize_tagged.
  (* secp256k1_sha256_clear *) part_body verif_sha_init.body_sha256_clear.
  (* secp521r1_ecmult_gen_context_is_built *) part_body verif_eg_built.body_ecmult_gen_context_is_built.
  (* secp521r1_ecmult_gen_gej *) part_body verif_eg_gej.body_ecmult_gen_gej.
  (* secp521r1_ecmult_gen_ge *) part_body verif_eg_ge.body_ecmult_gen_ge.
  (* secp256k1_declassify *) part_body verif_sb_declassify.body_declassify.
  (* secp521r1_pubkey_load *) part_body verif_sb_pubkey.body_pubkey_load.
  (* secp521r1_pubkey_save *) part_body verif_sb_pubkey.body_pubkey_save.
  (* secp521r1_seckey_parse *) part_body verif_sb_seckey.body_seckey_parse.
  (* secp521r1_seckey_serialize *) part_body verif_sb_seckey.body_seckey_serialize.
  (* secp521r1_ec_seckey_verify *) part_body verif_sk_seckey_verify.body_ec_seckey_verify.
  (* secp521r1_ec_pubkey_create_helper *) part_body verif_sk_pubkey_create_helper.body_ec_pubkey_create_helper.
  (* secp521r1_nonce_sha256_tagged_aux *) part_body verif_sn_midstate.body_nonce_sha256_tagged_aux.
  (* secp521r1_nonce_sha256_tagged *) part_body verif_sn_midstate.body_nonce_sha256_tagged.
  (* secp521r1_schnorrsig_sha256_tagged *) part_body verif_sn_midstate.body_schnorrsig_sha256_tagged.
  apply semax_func_nil.
Qed.

End Part.
