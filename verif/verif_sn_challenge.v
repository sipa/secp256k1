(** secp521r1_schnorrsig_challenge satisfies its specification. *)
Require Import fv521.base fv521.spec_fe fv521.spec_scalar fv521.spec_hash fv521.mem_bytes.
Require Import fv521.spec_schnorr.
Require fv521.Sha256 fv521.Schnorr.
Require Import fv521.sn_lemmas.

Definition Gprog : funspecs :=
  [sha256_initialize_tagged_spec; sha256_write_spec; sha256_finalize_spec; sha256_clear_spec;
   scalar_set_b32_spec].

(** SHA256 stays folded: [simpl] on a digest of variables does not end in practice. In the
    proof below the tag and every digest are variables with a name ([name_val] of
    sn_lemmas.v). *)
#[local] Opaque Sha256.sha256.

(** The tag of the challenge is 27 bytes. *)
Lemma tag_challenge_length : Zlength tag_challenge = 27.
Proof. reflexivity. Qed.

Lemma tag_challenge_bytes : is_bytes tag_challenge.
Proof. apply utf8_bytes. Qed.

(** The challenge is the integer of the digest of what the C code writes to the hash object:
    the two digests of the tag, r66, pk66 and the message, one after the other. *)
Lemma challenge_eq : forall r66 pk66 m,
  Schnorr.challenge Sha256.sha256 r66 pk66 m =
  Schnorr.int (Sha256.sha256 ((((Sha256.sha256 tag_challenge ++ Sha256.sha256 tag_challenge)
                                  ++ r66) ++ pk66) ++ m)).
Proof.
  intros. rewrite challenge_sha256, <- !app_assoc. cbv delta [tag_challenge]. apply eq_refl.
Qed.

Lemma body_schnorrsig_challenge :
  semax_body Vprog Gprog f_secp521r1_schnorrsig_challenge schnorrsig_challenge_spec.
Proof.
  start_function.
  rename H into Lr, H0 into Br, H1 into Bm, H2 into Lm, H3 into Lpk, H4 into Bpk.
  pose proof (challenge_eq r66 pk66 m) as Ee.
  pose proof tag_challenge_length as Ltag. pose proof tag_challenge_bytes as Btag.
  unfold tag_challenge_at.
  name_val tag_challenge tag Etag.
  rewrite <- (bytes_at0_eq Ers tag _ ltac:(lia)).
  rewrite <- (bytes_at0_eq shr r66 r ltac:(lia)), <- (bytes_at0_eq shp pk66 pk ltac:(lia)).
  forward_call (hash_ctx, v_sha, gv _secp521r1_schnorrsig_tag_challenge, shc, Tsh, Ers, tag, gv).
  { rewrite Ltag. entailer!. }
  pose proof (Sha256.sha256_length tag) as Lh.
  name_val (Sha256.sha256 tag) h Eh.
  forward_call (hash_ctx, v_sha, r, shc, Tsh, shr, h ++ h, r66).
  { rewrite Lr. entailer!. }
  { rewrite Zlength_app. rep_lia. }
  forward_call (hash_ctx, v_sha, pk, shc, Tsh, shp, (h ++ h) ++ r66, pk66).
  { rewrite Lpk. entailer!. }
  { rewrite !Zlength_app. rep_lia. }
  forward_call (hash_ctx, v_sha, msg, shc, Tsh, shm, ((h ++ h) ++ r66) ++ pk66, m).
  { rewrite !Zlength_app. rep_lia. }
  forward_call (hash_ctx, v_sha, v_buf, shc, Tsh, Tsh, (((h ++ h) ++ r66) ++ pk66) ++ m, gv).
  { rewrite !Zlength_app. rep_lia. }
  pose proof (Sha256.sha256_length ((((h ++ h) ++ r66) ++ pk66) ++ m)) as Ld.
  pose proof (Sha256.sha256_bytes ((((h ++ h) ++ r66) ++ pk66) ++ m)) as Bd.
  name_val (Sha256.sha256 ((((h ++ h) ++ r66) ++ pk66) ++ m)) d Ed.
  forward_call (e, v_buf, she, Tsh, d, gv).
  forward_call (v_sha, Tsh).
  rewrite Ee.
  sep_apply (bytes_at_data_at_ Tsh d v_buf). rewrite Ld.
  rewrite (bytes_at0_eq Ers tag _ ltac:(lia)).
  rewrite (bytes_at0_eq shr r66 r ltac:(lia)), (bytes_at0_eq shp pk66 pk ltac:(lia)).
  unfold tag_challenge_at. rewrite <- (val_is_eq _ _ Etag).
  entailer!.
Qed.
