(** Part 09 of 9 of the proof of all_correct.v: the functions number 240 to 259 of the
    program, [secp521r1_sha256_copy] to [secp521r1_schnorrsig_verify].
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
Require fv521.verif_sn_copy.
Require fv521.verif_sn_xsha256.
Require fv521.verif_sn_nonce.
Require fv521.verif_sb_scalar_set_b32.
Require fv521.verif_sb_point.
Require fv521.verif_sk_pubkey_parse.
Require fv521.verif_sk_pubkey_serialize.
Require fv521.verif_sk_keypair_save.
Require fv521.verif_sk_keypair_seckey_load.
Require fv521.verif_sk_keypair_load.
Require fv521.verif_sk_keypair_create.
Require fv521.verif_sk_keypair_sec.
Require fv521.verif_sk_keypair_pub.
Require fv521.verif_sn_challenge.
Require fv521.verif_sb_sig.
Require fv521.verif_ss_sign_inner.
Require fv521.verif_ss_sign.
Require fv521.verif_ss_verify.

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

Lemma part_09 :
  semax_func Vprog Gfull (Genv.globalenv prog_ext) (funs_slice 240 20) (G_slice 240 20).
Proof using Espec H_memcpy H_memset H_secp256k1_memzero_explicit.
  part_start.
  (* secp521r1_sha256_copy *) part_body verif_sn_copy.body_sha256_copy.
  (* secp521r1_xsha256_finalize *) part_body verif_sn_xsha256.body_xsha256_finalize.
  (* secp521r1_nonce_derive *) part_body verif_sn_nonce.body_nonce_derive.
  (* secp521r1_scalar_set_b32 *) part_body verif_sb_scalar_set_b32.body_scalar_set_b32.
  (* secp521r1_point_serialize *) part_body verif_sb_point.body_point_serialize.
  (* secp521r1_point_parse_x *) part_body verif_sb_point.body_point_parse_x.
  (* secp521r1_ec_pubkey_parse *) part_body verif_sk_pubkey_parse.body_ec_pubkey_parse.
  (* secp521r1_ec_pubkey_serialize *) part_body verif_sk_pubkey_serialize.body_ec_pubkey_serialize.
  (* secp521r1_keypair_save *) part_body verif_sk_keypair_save.body_keypair_save.
  (* secp521r1_keypair_seckey_load *) part_body verif_sk_keypair_seckey_load.body_keypair_seckey_load.
  (* secp521r1_keypair_load *) part_body verif_sk_keypair_load.body_keypair_load.
  (* secp521r1_keypair_create *) part_body verif_sk_keypair_create.body_keypair_create.
  (* secp521r1_keypair_sec *) part_body verif_sk_keypair_sec.body_keypair_sec.
  (* secp521r1_keypair_pub *) part_body verif_sk_keypair_pub.body_keypair_pub.
  (* secp521r1_schnorrsig_challenge *) part_body verif_sn_challenge.body_schnorrsig_challenge.
  (* secp521r1_schnorrsig_serialize *) part_body verif_sb_sig.body_schnorrsig_serialize.
  (* secp521r1_schnorrsig_parse *) part_body verif_sb_sig.body_schnorrsig_parse.
  (* secp521r1_schnorrsig_sign_inner *) part_body verif_ss_sign_inner.body_schnorrsig_sign_inner.
  (* secp521r1_schnorrsig_sign *) part_body verif_ss_sign.body_schnorrsig_sign.
  (* secp521r1_schnorrsig_verify *) part_body verif_ss_verify.body_schnorrsig_verify.
  apply semax_func_nil.
Qed.

End Part.
