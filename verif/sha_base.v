(** Lemmas and tactics for the Verifiable C proofs of the SHA256 functions, in addition to those
    of base.v. *)
Require Import fv521.base fv521.spec_fe fv521.Sha256 fv521.spec_hash.
Require Import fv521.conv_b66_lemmas fv521.sce_bytes fv521.sha_model.

(** ** The statement do { body } while(0)

    A macro of this form is the loop [Sloop body Sbreak] in Clight. When the body has no break
    and no continue of its own, the loop is the body followed by a break: [semax_do_while0]
    turns the loop that is followed by other statements into two goals, one for the body and
    the break and one for the other statements, and [semax_break_do_while0] ends the first one.
    The assertion [Q] between the two can be left open until then. *)

Definition do_while0_ret_assert (Q : environ -> mpred) (R : ret_assert) : ret_assert :=
  {| RA_normal := FF; RA_break := Q; RA_continue := FF; RA_return := RA_return R |}.

Lemma semax_do_while0 : forall {CS : compspecs} {Espec : OracleKind} Delta P Q body rest R,
  semax Delta P (Ssequence body Sbreak) (do_while0_ret_assert Q R) ->
  semax Delta Q rest R ->
  semax Delta P (Ssequence (Sloop body Sbreak) rest) R.
Proof.
  intros CS Espec Delta P Q body rest R H1 H2.
  apply semax_seq with Q; [|exact H2].
  apply semax_loop_nocontinue.
  eapply semax_post; [ | | | | exact H1];
    unfold do_while0_ret_assert, loop_nocontinue_ret_assert, overridePost;
    destruct R; simpl; intros; apply andp_left2;
    first [apply FF_left | apply derives_refl].
Qed.

Lemma semax_break_do_while0 : forall {CS : compspecs} {Espec : OracleKind} Delta P R,
  semax Delta P Sbreak (do_while0_ret_assert P R).
Proof. intros. apply (semax_break Delta (do_while0_ret_assert P R)). Qed.

(** ** Lists *)

(** Replaces a list of known length 8 by its 8 elements. *)
Ltac sha_destruct8 l :=
  let H := fresh in
  assert (H : Zlength l = 8) by assumption;
  do 8 (destruct l as [|? l];
        [exfalso; revert H; clear; intro H; autorewrite with sublist in H; lia|]);
  destruct l; [|exfalso; revert H; clear; intro H; autorewrite with sublist in H; rep_lia];
  clear H.

(** Evaluates [Znth i l] for lists that are written out. *)
Ltac norm_znth :=
  repeat match goal with
  | |- context [@Znth ?A ?d ?i (?x :: ?l)] =>
      let v := nth_of i (x :: l) in change (@Znth A d i (x :: l)) with v
  end.

(** ** A part of an array of bytes *)

(** Bytes as the bytes from byte [lo] to byte [hi], and the bytes before and after them. *)
Lemma bytes_at_split3 : forall sh bs p lo hi,
  field_compatible (tarray tuchar (Zlength bs)) [] p -> 0 <= lo -> lo <= hi ->
  hi <= Zlength bs ->
  bytes_at sh bs p =
  (bytes_at sh (sublist 0 lo bs) p * bytes_at sh (sublist lo hi bs) (offset_val lo p) *
   bytes_at sh (sublist hi (Zlength bs) bs) (offset_val hi p))%logic.
Proof.
  intros sh bs p lo hi FC H1 H2 H3. unfold bytes_at.
  rewrite !Zlength_sublist by lia.
  replace (lo - 0) with lo by lia.
  replace (offset_val hi p) with (offset_val (lo + (hi - lo)) p) by (f_equal; lia).
  replace (Zlength bs - hi) with (Zlength bs - lo - (hi - lo)) by lia.
  rewrite <- (data_at_bytes_app3 sh (Zlength bs) lo (hi - lo)) by
    (auto; rewrite !Zlength_map, Zlength_sublist by lia; lia).
  f_equal.
  rewrite <- !map_app. rewrite !sublist_rejoin by lia. rewrite sublist_same by lia. reflexivity.
Qed.

Lemma bytes_at_join3 : forall sh bs p lo hi,
  field_compatible (tarray tuchar (Zlength bs)) [] p -> 0 <= lo -> lo <= hi ->
  hi <= Zlength bs ->
  bytes_at sh (sublist 0 lo bs) p * bytes_at sh (sublist lo hi bs) (offset_val lo p) *
  bytes_at sh (sublist hi (Zlength bs) bs) (offset_val hi p)
  |-- bytes_at sh bs p.
Proof. intros. rewrite <- bytes_at_split3 by assumption. apply derives_refl. Qed.

(** The value of four bytes of an array of bytes is a 32-bit word. *)
Lemma be_val_4_word : forall bs lo hi, is_bytes bs -> 0 <= lo -> hi = lo + 4 ->
  hi <= Zlength bs -> 0 <= be_val (sublist lo hi bs) < 2 ^ 32.
Proof. intros; subst hi. apply be_val_4_range; assumption. Qed.
