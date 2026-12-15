(** secp256k1_sha256_initialize and secp256k1_sha256_clear satisfy their specifications. *)
Require Import fv521.base fv521.spec_fe fv521.Sha256 fv521.spec_hash.
Require Import fv521.conv_base fv521.cl_spec fv521.sha_base.

Definition Gprog : funspecs := [memclear_explicit_spec].

(** A secp256k1_sha256 that is not initialized, as its fields. *)
Lemma sha256_uninit : forall sh p,
  data_at_ sh t_sha256 p =
  data_at sh t_sha256
    ([Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef],
     (Zrepeat Vundef 64, Vundef)) p.
Proof. reflexivity. Qed.

Lemma body_sha256_initialize :
  semax_body Vprog Gprog f_secp256k1_sha256_initialize sha256_initialize_spec.
Proof.
  start_function.
  rewrite sha256_uninit.
  do 8 (forward; simpl_upd).
  forward.
  unfold sha256_at. Exists (Zrepeat Vundef 64).
  change (sha256_blocks sha256_H0 []) with sha256_H0.
  change (sha256_buffered []) with (@nil Z).
  change (Zlength (@nil Z)) with 0.
  unfold u32s, sha256_H0. cbn [map app].
  rewrite Int.signed_repr by rep_lia.
  entailer!.
  apply Forall_nil.
Qed.

Lemma body_sha256_clear : semax_body Vprog Gprog f_secp256k1_sha256_clear sha256_clear_spec.
Proof.
  start_function.
  assert_PROP (field_compatible t_sha256 [] hash) as FC by entailer!.
  rewrite data_at__memory_block. Intros.
  forward_call (hash, sizeof t_sha256, shh).
  rewrite data_at__memory_block. entailer!.
Qed.
