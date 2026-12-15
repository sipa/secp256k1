(** Mathematics for the proofs of the public key and keypair functions of
    src/modules/secp521r1/main_impl.h (verif_sk_*.v): what the C code computes, in the terms
    of the functions of Schnorr.v.

    - A secret key for which PubKey succeeds: the number that secp521r1_seckey_parse reads
      from it is scalar_from_bytes_checked(sk), in the range 1..n-1.
    - scalar_to_bytes(d) for the secret key d of a keypair: PubKey succeeds for it, and the number
      read from it is d.
    - A group element with the coordinates of a point, and the point.
    - point_from_bytes(x), from the results of secp521r1_point_parse_x and secp521r1_ge_set_xo_var.

    This file does not import the specifications (spec_schnorr.v needs Verifiable C), so
    four terms of spec_schnorr.v are written out in the statements here:

    - [is_some o] is [match o with Some _ => true | None => false end];
    - [seckey_val sk] is [2 ^ 520 * ((Znth 0 sk / 4) mod 2) + int (sublist 1 66 sk)];
    - [seckey_d sk] is [match scalar_from_bytes_checked sk with Some d => d | None => 0 end];
    - [px_ok x] is [(8 <=? Znth 0 x) && (Znth 0 x <=? 11) && (enc_x x <? p521)].

    sk_mem.v states the lemmas with these names. *)
From Stdlib Require Import ZArith List Lia Bool Setoid Morphisms.
Require Import VST.zlist.sublist.
Require Import fv521.Fe fv521.fe_field fv521.Sc fv521.curve fv521.cg_group fv521.Ecm.
Require Import fv521.conv_b66_lemmas fv521.Schnorr.
Require Import fv521.sp_bytes fv521.sp_group fv521.sp_point fv521.sp_enc fv521.sp_verify.
Require Import fv521.Schnorr_props.
Import ListNotations.
Local Open Scope Z_scope.

(** [fsqrt] is a power with the exponent 2^519, and [n521] and [p521] are large: nothing
    below may unfold them. *)
Local Opaque fsqrt.

(** * Secret keys *)

(** Bit 2 of the header byte h of a scalar, as secp521r1_seckey_parse reads it, which is the
    "(h >> 2) & 1" of scalar_from_bytes_checked, is (h - 16) / 4. *)
Lemma scalar_header_bit : forall h, h = 16 \/ h = 20 -> (h / 4) mod 2 = (h - 16) / 4.
Proof. intros h [-> | ->]; reflexivity. Qed.

(** If PubKey(sk) succeeds, then scalar_from_bytes_checked(sk) is a number d in the range 1..n-1,
    and the number that secp521r1_seckey_parse reads from sk is d. *)
Lemma PubKey_some_d : forall sk, Zlength sk = 66 -> bytes_ok sk ->
  match PubKey sk with Some _ => true | None => false end = true ->
  exists d, scalar_from_bytes_checked sk = Some d /\ 0 < d < n521 /\
            2 ^ 520 * ((Znth 0 sk / 4) mod 2) + int (sublist 1 66 sk) = d.
Proof.
  intros sk Hl Hb H. destruct (PubKey sk) as [pk|] eqn:E; [|discriminate].
  destruct (PubKey_inv sk pk E) as (d & Hd & H0 & _).
  destruct (scalar_from_bytes_checked_inv sk d Hl Hb Hd) as (Hh & Ed & Hr).
  exists d. split; [exact Hd|]. split; [lia|].
  rewrite (scalar_header_bit _ Hh). symmetry. exact Ed.
Qed.

(** The scalar of a secret key for which PubKey succeeds is scalar_from_bytes_checked(sk): the
    number that secp521r1_seckey_parse reads is not reduced. It is in the range 1..n-1. *)
Lemma seckey_valid_mod : forall sk, Zlength sk = 66 -> bytes_ok sk ->
  match PubKey sk with Some _ => true | None => false end = true ->
  (2 ^ 520 * ((Znth 0 sk / 4) mod 2) + int (sublist 1 66 sk)) mod n521 =
  match scalar_from_bytes_checked sk with Some d => d | None => 0 end.
Proof.
  intros sk Hl Hb H. destruct (PubKey_some_d sk Hl Hb H) as (d & Hd & Hr & Ev).
  rewrite Hd, Ev. apply Z.mod_small. lia.
Qed.

Lemma seckey_valid_range : forall sk, Zlength sk = 66 -> bytes_ok sk ->
  match PubKey sk with Some _ => true | None => false end = true ->
  0 < match scalar_from_bytes_checked sk with Some d => d | None => 0 end < n521.
Proof.
  intros sk Hl Hb H. destruct (PubKey_some_d sk Hl Hb H) as (d & Hd & Hr & _).
  rewrite Hd. exact Hr.
Qed.

(** scalar_to_bytes(d) for d in the range 1..n-1, which is what a keypair holds, is a secret key
    for which PubKey succeeds, and its scalar is d. *)
Lemma PubKey_scalar_to_bytes : forall d, 0 < d < n521 ->
  match PubKey (scalar_to_bytes d) with Some _ => true | None => false end = true.
Proof.
  intros d Hd. rewrite (proj1 (PubKey_some d Hd)). reflexivity.
Qed.

Lemma seckey_val_scalar_to_bytes : forall d, 0 < d < n521 ->
  (2 ^ 520 * ((Znth 0 (scalar_to_bytes d) / 4) mod 2) + int (sublist 1 66 (scalar_to_bytes d)))
  mod n521
  = d.
Proof.
  intros d Hd.
  rewrite (seckey_valid_mod (scalar_to_bytes d) (Zlength_scalar_to_bytes d)
             (scalar_to_bytes_range d) (PubKey_scalar_to_bytes d Hd)).
  rewrite scalar_from_bytes_checked_scalar_to_bytes by lia. reflexivity.
Qed.

(** * Group elements and points *)

(** A group element that is not infinity has the coordinates of its point. *)
Lemma ge_pt_Aff : forall P x y, ge_pt P x y false -> pt_eq P (Aff x y).
Proof.
  intros [|px py] x y H; cbn [ge_pt] in H; [discriminate|].
  destruct H as (_ & Hx & Hy). cbn [pt_eq]. split; symmetry; assumption.
Qed.

(** point_to_bytes(P), from the coordinates of a group element of P. *)
Lemma ge_pt_point_to_bytes : forall P x y, ge_pt P x y false ->
  point_to_bytes (Aff x y) = point_to_bytes P.
Proof. intros P x y H. apply point_to_bytes_Proper. symmetry. apply ge_pt_Aff. exact H. Qed.

(** The coordinates of a point are those of a group element of it. *)
Lemma pt_eq_Aff_ge_pt : forall P x y, pt_eq P (Aff x y) -> ge_pt P x y false.
Proof.
  intros [|px py] x y H; cbn [pt_eq] in H; [contradiction|].
  destruct H as [Hx Hy]. cbn [ge_pt]. split; [reflexivity|]. split; symmetry; assumption.
Qed.

(** A multiple of G is a point of the curve. *)
Lemma pt_mul_G521_on_curve : forall d, on_curve (pt_mul d G521).
Proof. intro d. apply pt_mul_on_curve, G521_on_curve. Qed.

(** * point_from_bytes(x) *)

(** The parity that the header byte of a point encodes, as a truth value and as the number
    0 or 1. *)
Lemma enc_par_bool : forall x, enc_par x = if enc_par x =? 1 then 1 else 0.
Proof.
  intro x. pose proof (enc_par_range x). destruct (Z.eqb_spec (enc_par x) 1); lia.
Qed.

(** What secp521r1_point_parse_x checks, as inequalities. *)
Lemma parse_ok_range : forall x,
  (8 <=? Znth 0 x) && (Znth 0 x <=? 11) && (enc_x x <? p521) = true ->
  8 <= Znth 0 x <= 11 /\ enc_x x < p521.
Proof.
  intros x H. apply andb_true_iff in H. destruct H as [H Hx].
  apply andb_true_iff in H. destruct H as [H8 H11].
  apply Z.leb_le in H8, H11. apply Z.ltb_lt in Hx. lia.
Qed.

(** point_from_bytes(x) fails if secp521r1_point_parse_x returns 0: the header byte is not in the
    range 8..11, or the X coordinate is not below p. *)
Lemma point_from_bytes_parse_fail : forall x, Zlength x = 66 -> bytes_ok x ->
  (8 <=? Znth 0 x) && (Znth 0 x <=? 11) && (enc_x x <? p521) = false -> point_from_bytes x = None.
Proof.
  intros x Hl Hb H. apply (point_from_bytes_none_iff x Hl Hb).
  destruct (Z.leb_spec 8 (Znth 0 x)) as [H8 | H8]; [|left; exact H8].
  destruct (Z.leb_spec (Znth 0 x) 11) as [H11 | H11]; [|right; left; exact H11].
  destruct (Z.ltb_spec (enc_x x) p521) as [Hx | Hx]; [discriminate|].
  right. right. left. exact Hx.
Qed.

(** point_from_bytes(x) fails if secp521r1_ge_set_xo_var returns 0: the cubic of the X coordinate
    is not a square. *)
Lemma point_from_bytes_sqrt_fail : forall x, Zlength x = 66 -> bytes_ok x ->
  feqb (fsqrt (enc_x x ^ 3 - 3 * enc_x x + b521) ^ 2) (enc_x x ^ 3 - 3 * enc_x x + b521)
  = false ->
  point_from_bytes x = None.
Proof.
  intros x Hl Hb H. apply (point_from_bytes_none_iff x Hl Hb). right. right. right. exact H.
Qed.

(** point_from_bytes(x) is the point that secp521r1_ge_set_xo_var makes of the X coordinate and the
    parity that secp521r1_point_parse_x reads, when both functions return 1: the coordinates
    (u, y), where u is that X coordinate and y is a square root of the cubic of u with that
    parity. That point is on the curve. *)
Lemma point_from_bytes_parsed : forall x y, Zlength x = 66 -> bytes_ok x ->
  (8 <=? Znth 0 x) && (Znth 0 x <=? 11) && (enc_x x <? p521) = true ->
  feqb (fsqrt (enc_x x ^ 3 - 3 * enc_x x + b521) ^ 2) (enc_x x ^ 3 - 3 * enc_x x + b521)
  = true ->
  feq (y ^ 2) (fsqrt (enc_x x ^ 3 - 3 * enc_x x + b521) ^ 2) ->
  (~ feq y 0 -> Z.odd (y mod p521) = (enc_par x =? 1)) ->
  exists P, point_from_bytes x = Some P /\ pt_eq P (Aff (enc_x x) y) /\ on_curve P.
Proof.
  intros x y Hl Hb Hok Hc Hy Hodd.
  destruct (parse_ok_range x Hok) as [Hh Hx].
  destruct (point_from_bytes_xo x y Hl Hb Hh Hx Hc Hy) as (P & HP & HE).
  - intro Hn. specialize (Hodd Hn).
    rewrite Zmod_odd, Hodd. symmetry. apply enc_par_bool.
  - exists P. split; [exact HP|]. split; [exact HE|].
    exact (proj1 (point_from_bytes_on_curve x P HP)).
Qed.
