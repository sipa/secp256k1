(** secp521r1_nonce_sha256_tagged_aux, secp521r1_nonce_sha256_tagged and
    secp521r1_schnorrsig_sha256_tagged satisfy their specifications: the object is afterwards in
    the state for the 64 bytes SHA256(tag) || SHA256(tag) of the tag. What the functions pass
    to secp256k1_sha256_initialize_midstate is a constant, and that it is the SHA256 state
    after these 64 bytes is [midstate_aux_eq], [midstate_nonce_eq] and
    [midstate_challenge_eq] of spec_schnorr.v. *)
Require Import fv521.base fv521.spec_fe fv521.Sha256 fv521.spec_hash fv521.spec_schnorr.

Definition Gprog : funspecs := [sha256_initialize_midstate_spec].

(** SHA256 stays folded: the tactics of Verifiable C would compute the digests of the tags. *)
#[local] Opaque sha256.

(** The 64 bytes of a tag. *)
Lemma tag_block : forall tag, let data := sha256 tag ++ sha256 tag in
  is_bytes data /\ Zlength data = 64.
Proof.
  intros tag data. subst data. split.
  - apply Forall_app. split; apply sha256_bytes.
  - rewrite Zlength_app, sha256_length. reflexivity.
Qed.

Lemma body_nonce_sha256_tagged_aux :
  semax_body Vprog Gprog f_secp521r1_nonce_sha256_tagged_aux nonce_sha256_tagged_aux_spec.
Proof.
  start_function.
  rename H into Hdata.
  destruct (tag_block tag_aux) as [Bd Ld]. rewrite <- Hdata in Bd, Ld.
  unfold midstate_aux_at. rewrite <- midstate_aux_eq, <- Hdata.
  forward_call (sha, gv _midstate_aux, sh, Ers, data).
  { rewrite Ld. entailer!. }
  { rewrite Ld. reflexivity. }
  entailer!.
Qed.

Lemma body_nonce_sha256_tagged :
  semax_body Vprog Gprog f_secp521r1_nonce_sha256_tagged nonce_sha256_tagged_spec.
Proof.
  start_function.
  rename H into Hdata.
  destruct (tag_block tag_nonce) as [Bd Ld]. rewrite <- Hdata in Bd, Ld.
  unfold midstate_nonce_at. rewrite <- midstate_nonce_eq, <- Hdata.
  forward_call (sha, gv _midstate_nonce, sh, Ers, data).
  { rewrite Ld. entailer!. }
  { rewrite Ld. reflexivity. }
  entailer!.
Qed.

Lemma body_schnorrsig_sha256_tagged :
  semax_body Vprog Gprog f_secp521r1_schnorrsig_sha256_tagged schnorrsig_sha256_tagged_spec.
Proof.
  start_function.
  rename H into Hdata.
  destruct (tag_block tag_challenge) as [Bd Ld]. rewrite <- Hdata in Bd, Ld.
  unfold midstate_challenge_at. rewrite <- midstate_challenge_eq, <- Hdata.
  forward_call (sha, gv _midstate_challenge, sh, Ers, data).
  { rewrite Ld. entailer!. }
  { rewrite Ld. reflexivity. }
  entailer!.
Qed.
