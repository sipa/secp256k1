(** secp256k1_read_be32 and secp256k1_write_be32 satisfy their specifications. *)
Require Import fv521.base fv521.spec_fe fv521.Sha256 fv521.spec_hash.
Require Import fv521.conv_base fv521.conv_b66_lemmas fv521.sha_be32 fv521.sha_base.

Definition Gprog : funspecs := [].

(** Replaces a list of known length 4 by its 4 elements. *)
Ltac destruct_list4 l :=
  let H := fresh in
  assert (H : Zlength l = 4) by assumption;
  do 4 (destruct l as [|? l];
        [exfalso; revert H; clear; intro H; autorewrite with sublist in H; lia|]);
  destruct l; [|exfalso; revert H; clear; intro H; autorewrite with sublist in H; rep_lia];
  clear H.

Lemma body_read_be32 : semax_body Vprog Gprog f_secp256k1_read_be32 read_be32_spec.
Proof.
  start_function.
  rename H into Lbs, H0 into Hbs.
  unfold bytes_at. rewrite Lbs.
  destruct_list4 bs. clear Lbs.
  unfold is_bytes in Hbs. split_Forall.
  simpl map.
  do 4 (fwd_byte; norm_znth).
  forward.
  rewrite read_be32_val by assumption.
  apply prop_right. reflexivity.
Qed.

(** With [Z.shiftr] transparent, [forward] on [p[j] = x >> k] unfolds the shift. *)
#[local] Opaque Z.shiftr.

Lemma body_write_be32 : semax_body Vprog Gprog f_secp256k1_write_be32 write_be32_spec.
Proof.
  start_function.
  rename H into Hx. unfold is_word32 in Hx.
  change (data_at_ sh (tarray tuchar 4) p) with
    (data_at sh (tarray tuchar 4) [Vundef; Vundef; Vundef; Vundef] p).
  do 3 (forward; simpl_upd).
  forward.
  simpl_upd.
  rewrite !write_be32_byte by first [assumption | lia].
  rewrite write_be32_byte0.
  unfold bytes_at. rewrite Zlength_be_bytes, be_bytes_4.
  entailer!.
Qed.
