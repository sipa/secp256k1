(** Mathematics for secp521r1_schnorrsig_challenge, secp521r1_sha256_copy,
    secp521r1_xsha256_finalize and secp521r1_nonce_derive: the encoding of a name, the byte-wise
    xor of two byte arrays, arrays that are filled from the front, the 66 bytes that are taken
    of three digests, the 66 bytes of a nonce, the bytes that the C code stores, and the range
    of the challenge. Nothing here is about memory. *)
From Stdlib Require Import ZArith List Lia String Ascii.
From compcert Require Import lib.Integers.
Require Import VST.zlist.sublist.
Require Import fv521.Fe fv521.Sc fv521.conv_b66_lemmas fv521.Schnorr fv521.sp_bytes.
Require fv521.Sha256.
Import ListNotations.
Local Open Scope Z_scope.

(** * Values with a name *)

(** [x] is the value [v]. The proofs of the C functions keep a digest as a variable [x] that
    is known by such a statement: the tactics of Verifiable C do not substitute it as they
    would with an equation, and so they never get to reduce SHA256 of variables, which does
    not end in practice. *)
Definition val_is {A : Type} (x v : A) : Prop := x = v.

Lemma val_is_eq : forall {A : Type} (x v : A), val_is x v -> x = v.
Proof. intros A x v H. exact H. Qed.

(** Replaces the term [v] in the goal and in the hypotheses by a new variable [x], with
    [H : val_is x v]. *)
Ltac name_val v x H :=
  let E := fresh in
  remember v as x eqn:E;
  assert (H : val_is x v) by exact E;
  clear E.

(** * Names *)

(** The encoding of a name is bytes. *)
Lemma utf8_bytes : forall name, bytes_ok (utf8 name).
Proof.
  intro name. unfold utf8. apply Forall_forall. intros b Hb.
  apply in_map_iff in Hb. destruct Hb as (c & <- & _).
  pose proof (nat_ascii_bounded c). lia.
Qed.

(** * The byte-wise xor *)

(** The xor of two bytes is a byte. *)
Lemma lxor_byte : forall x y, 0 <= x < 256 -> 0 <= y < 256 -> 0 <= Z.lxor x y < 256.
Proof.
  intros x y Hx Hy.
  assert (H0 : 0 <= Z.lxor x y) by (apply Z.lxor_nonneg; lia).
  split; [exact H0|].
  destruct (Z.eq_dec (Z.lxor x y) 0) as [->|Hn]; [reflexivity|].
  change 256 with (2 ^ 8). apply Z.log2_lt_pow2; [lia|].
  eapply Z.le_lt_trans; [apply Z.log2_lxor; lia|].
  apply Z.max_lub_lt.
  - destruct (Z.eq_dec x 0) as [->|]; [reflexivity|]. apply Z.log2_lt_pow2; lia.
  - destruct (Z.eq_dec y 0) as [->|]; [reflexivity|]. apply Z.log2_lt_pow2; lia.
Qed.

Lemma xor_bytes_cons : forall x a y b,
  xor_bytes (x :: a) (y :: b) = Z.lxor x y :: xor_bytes a b.
Proof. reflexivity. Qed.

(** The xor of two arrays of the same length has that length. *)
Lemma xor_bytes_length : forall a b, Zlength a = Zlength b ->
  Zlength (xor_bytes a b) = Zlength a.
Proof.
  induction a as [|x a IH]; intros b H; [reflexivity|].
  destruct b as [|y b];
    [rewrite Zlength_cons, Zlength_nil in H; pose proof (Zlength_nonneg a); lia|].
  rewrite xor_bytes_cons, !Zlength_cons. rewrite !Zlength_cons in H. rewrite IH by lia.
  reflexivity.
Qed.

(** Its byte [i] is the xor of the bytes [i] of the two arrays. *)
Lemma xor_bytes_Znth : forall a b i, Zlength a = Zlength b -> 0 <= i < Zlength a ->
  Znth i (xor_bytes a b) = Z.lxor (Znth i a) (Znth i b).
Proof.
  induction a as [|x a IH]; intros b i H Hi; [rewrite Zlength_nil in Hi; lia|].
  destruct b as [|y b];
    [rewrite Zlength_cons, Zlength_nil in H; pose proof (Zlength_nonneg a); lia|].
  rewrite xor_bytes_cons. rewrite !Zlength_cons in H. rewrite Zlength_cons in Hi.
  destruct (Z.eq_dec i 0) as [->|Hn].
  - rewrite !Znth_0_cons. reflexivity.
  - rewrite !Znth_pos_cons by lia. apply IH; lia.
Qed.

Lemma xor_bytes_bytes : forall a b, bytes_ok a -> bytes_ok b -> bytes_ok (xor_bytes a b).
Proof.
  induction a as [|x a IH]; intros b Ha Hb; [apply Forall_nil|].
  destruct b as [|y b]; [apply Forall_nil|].
  rewrite xor_bytes_cons. inversion Ha; subst. inversion Hb; subst.
  apply Forall_cons; [apply lxor_byte; assumption | apply IH; assumption].
Qed.

(** * Arrays that are written from the front *)

(** An array that holds the first [i] bytes of [res] and then the bytes of [bs] from [i] on,
    after byte [i] of [res] is written to its place. *)
Lemma upd_Znth_next : forall (res bs : list Z) i len,
  Zlength res = len -> Zlength bs = len -> 0 <= i < len ->
  upd_Znth i (sublist 0 i res ++ sublist i len bs) (Znth i res) =
  sublist 0 (i + 1) res ++ sublist (i + 1) len bs.
Proof.
  intros res bs i len Hr Hb Hi.
  rewrite (sublist_split i (i + 1) len bs), (sublist_len_1 i bs) by lia.
  rewrite (sublist_split 0 i (i + 1) res), (sublist_len_1 i res) by lia.
  rewrite <- app_assoc. cbn [app].
  rewrite upd_Znth_char by (rewrite Zlength_sublist by lia; lia).
  reflexivity.
Qed.

(** An array of [n] elements that holds the first [i] elements of [l] and then [n - i] times
    [d], after element [i] of [l] is written to its place. *)
Lemma upd_Znth_fill : forall {A : Type} {I : Inhabitant A} (l : list A) (d : A) i n,
  Zlength l = n -> 0 <= i < n ->
  upd_Znth i (sublist 0 i l ++ Zrepeat d (n - i)) (Znth i l) =
  sublist 0 (i + 1) l ++ Zrepeat d (n - (i + 1)).
Proof.
  intros A I l d i n Hl Hi.
  replace (n - i) with (1 + (n - (i + 1))) by lia.
  rewrite <- (Zrepeat_app 1 (n - (i + 1)) d) by lia.
  rewrite (sublist_split 0 i (i + 1) l), (sublist_len_1 i l) by lia.
  rewrite <- app_assoc. change (Zrepeat d 1) with [d]. cbn [app].
  rewrite upd_Znth_char by (rewrite Zlength_sublist by lia; lia).
  reflexivity.
Qed.

(** An array after its first element is replaced. *)
Lemma upd_Znth_first : forall (l : list Z) x, 0 < Zlength l ->
  upd_Znth 0 l x = x :: sublist 1 (Zlength l) l.
Proof.
  intros l x Hl. destruct l as [|y l]; [rewrite Zlength_nil in Hl; lia|].
  rewrite upd_Znth0. rewrite Zlength_cons.
  rewrite (sublist_1_cons l y (Z.succ (Zlength l))).
  replace (Z.succ (Zlength l) - 1) with (Zlength l) by lia.
  rewrite sublist_same by reflexivity. reflexivity.
Qed.

(** * The 66 bytes of three digests *)

(** The first 66 bytes of three arrays of 32 bytes, one after the other: the first two, and
    two bytes of the third. *)
Lemma sublist66_digests : forall a b c : list Z,
  Zlength a = 32 -> Zlength b = 32 -> Zlength c = 32 ->
  sublist 0 66 (a ++ b ++ c) = a ++ b ++ sublist 0 2 c.
Proof.
  intros a b c La Lb Lc.
  rewrite app_assoc.
  rewrite (sublist0_app2 66 (a ++ b) c) by (rewrite Zlength_app; lia).
  rewrite Zlength_app, La, Lb, <- app_assoc. reflexivity.
Qed.

Lemma digests66_length : forall a b c : list Z,
  Zlength a = 32 -> Zlength b = 32 -> Zlength c = 32 ->
  Zlength (sublist 0 66 (a ++ b ++ c)) = 66.
Proof.
  intros a b c La Lb Lc. rewrite Zlength_sublist; rewrite ?Zlength_app; lia.
Qed.

Lemma digests66_bytes : forall a b c : list Z,
  bytes_ok a -> bytes_ok b -> bytes_ok c -> bytes_ok (sublist 0 66 (a ++ b ++ c)).
Proof.
  intros a b c Ha Hb Hc. apply Forall_sublist. apply Forall_app. split; [exact Ha|].
  apply Forall_app. split; assumption.
Qed.

(** * The 66 bytes of a nonce *)

(** bytes(66, int(r) mod 2^521) for 66 bytes r: the lowest bit of the first byte of r, and
    the other 65 bytes of r. *)
Lemma bytes66_mod_521 : forall r, Zlength r = 66 -> bytes_ok r ->
  bytes 66 (int r mod 2 ^ 521) = Znth 0 r mod 2 :: sublist 1 66 r.
Proof.
  intros r Hl Hb. rewrite (int66_mod_521 r Hl Hb).
  apply bytes_int.
  - rewrite Zlength_cons, Zlength_sublist by lia. reflexivity.
  - apply Forall_cons.
    + pose proof (Z.mod_pos_bound (Znth 0 r) 2 ltac:(lia)). lia.
    + apply Forall_sublist. exact Hb.
Qed.

(** They are the 66 bytes r after the first byte is replaced by its lowest bit, which is what
    the C code does. *)
Lemma bytes66_mod_521_upd : forall r, Zlength r = 66 -> bytes_ok r ->
  upd_Znth 0 r (Znth 0 r mod 2) = bytes 66 (int r mod 2 ^ 521).
Proof.
  intros r Hl Hb. rewrite (bytes66_mod_521 r Hl Hb), upd_Znth_first by lia.
  rewrite Hl. reflexivity.
Qed.

(** * The bytes that the C code stores *)

(** A byte that is stored to an unsigned char is not changed. *)
Lemma zero_ext8_byte : forall b, 0 <= b < 256 -> Int.zero_ext 8 (Int.repr b) = Int.repr b.
Proof.
  intros b Hb. rewrite <- (Int.repr_unsigned (Int.zero_ext 8 (Int.repr b))).
  rewrite Int.zero_ext_mod by (change Int.zwordsize with 32; lia).
  rewrite Int.unsigned_repr by (change Int.max_unsigned with 4294967295; lia).
  change (two_p 8) with 256. rewrite Z.mod_small by lia. reflexivity.
Qed.

(** [b & 1], stored to an unsigned char, is the lowest bit of the byte [b]. *)
Lemma and1_byte : forall b, 0 <= b < 256 ->
  Int.zero_ext 8 (Int.and (Int.repr b) (Int.repr 1)) = Int.repr (b mod 2).
Proof.
  intros b Hb. unfold Int.and.
  rewrite !Int.unsigned_repr by (change Int.max_unsigned with 4294967295; lia).
  change 1 with (Z.ones 1) at 1. rewrite Z.land_ones by lia. change (2 ^ 1) with 2.
  apply zero_ext8_byte. pose proof (Z.mod_pos_bound b 2 ltac:(lia)). lia.
Qed.

(** [x ^ y], stored to an unsigned char, is the xor of the bytes [x] and [y]. *)
Lemma xor_byte : forall x y, 0 <= x < 256 -> 0 <= y < 256 ->
  Int.zero_ext 8 (Int.xor (Int.repr x) (Int.repr y)) = Int.repr (Z.lxor x y).
Proof.
  intros x y Hx Hy. unfold Int.xor.
  rewrite !Int.unsigned_repr by (change Int.max_unsigned with 4294967295; lia).
  apply zero_ext8_byte. apply lxor_byte; assumption.
Qed.

(** Byte [i] of a list of bytes is a byte. *)
Lemma bytes_Znth : forall bs i, bytes_ok bs -> 0 <= i < Zlength bs -> 0 <= Znth i bs < 256.
Proof. intros bs i H Hi. rewrite Forall_forall in H. apply H, Znth_In, Hi. Qed.

(** * The challenge *)

(** The integer of a SHA256 digest is below 2^256. *)
Lemma int_sha256_range : forall x, 0 <= int (Sha256.sha256 x) < 2 ^ 256.
Proof.
  intro x. pose proof (int_range (Sha256.sha256 x) (Sha256.sha256_bytes x)) as H.
  rewrite Sha256.sha256_length in H. exact H.
Qed.

(** The challenge is the integer of a digest: the tagged hash, written out. *)
Lemma challenge_sha256 : forall r66 pk66 m,
  challenge Sha256.sha256 r66 pk66 m =
  int (Sha256.sha256 (Sha256.sha256 (utf8 "secp521r1-schnorr/challenge") ++
                      Sha256.sha256 (utf8 "secp521r1-schnorr/challenge") ++ r66 ++ pk66 ++ m)).
Proof. intros. cbv beta delta [challenge hash]. apply eq_refl. Qed.

(** It is below 2^256, and so below n: a scalar. *)
Lemma challenge_range : forall r66 pk66 m,
  0 <= challenge Sha256.sha256 r66 pk66 m < 2 ^ 256.
Proof. intros. rewrite challenge_sha256. apply int_sha256_range. Qed.

Lemma challenge_lt_n : forall r66 pk66 m,
  0 <= challenge Sha256.sha256 r66 pk66 m < n521.
Proof.
  intros. pose proof (challenge_range r66 pk66 m) as H. pose proof n521_range as Hn.
  assert (2 ^ 256 < 2 ^ 520) by reflexivity. lia.
Qed.
