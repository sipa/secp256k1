(** Byte arrays and integers: the functions bytes(l, x) and int(x) of the signature scheme
    (Schnorr.v) are inverse to each other, and what the first byte of an encoding of 66 bytes
    holds. Nothing here is about points or about the hash function. *)
From Stdlib Require Import ZArith List Lia.
Require Import VST.zlist.sublist.
Require Import fv521.Fe fv521.conv_b66_lemmas fv521.Schnorr.
Import ListNotations.
Local Open Scope Z_scope.

(** A list of bytes: the same condition as [is_bytes] of spec_fe.v. *)
Abbreviation bytes_ok l := (Forall (fun b : Z => 0 <= b < 256) l).

Lemma pow256 : forall n, 0 <= n -> 256 ^ n = 2 ^ (8 * n).
Proof. intros n Hn. change 256 with (2 ^ 8). rewrite <- Z.pow_mul_r by lia. reflexivity. Qed.

(** ** [be_bytes] and [be_val] *)

Lemma be_val_nil : be_val [] = 0.
Proof. reflexivity. Qed.

Lemma be_val_snoc : forall l b, be_val (l ++ [b]) = be_val l * 256 + b.
Proof.
  intros l b. unfold be_val. rewrite fold_left_app. reflexivity.
Qed.

(** The bytes of the value of a list of bytes are that list. *)
Lemma be_bytes_be_val : forall l, bytes_ok l -> be_bytes (length l) (be_val l) = l.
Proof.
  induction l as [|b l IH] using rev_ind; intro H.
  - reflexivity.
  - apply Forall_app in H. destruct H as [Hl Hb]. inversion Hb as [|? ? Hb0 _]; subst.
    rewrite length_app, Nat.add_comm. cbn [length Nat.add be_bytes].
    rewrite be_val_snoc.
    replace ((be_val l * 256 + b) / 256) with (be_val l)
      by (apply Z.div_unique with b; lia).
    replace ((be_val l * 256 + b) mod 256) with b
      by (apply Z.mod_unique with (be_val l); lia).
    rewrite IH by exact Hl. reflexivity.
Qed.

(** Lists of bytes of the same length with the same value are equal. *)
Lemma be_val_inj : forall a b, length a = length b -> bytes_ok a -> bytes_ok b ->
  be_val a = be_val b -> a = b.
Proof.
  intros a b Hl Ha Hb H.
  rewrite <- (be_bytes_be_val a Ha), <- (be_bytes_be_val b Hb), Hl, H. reflexivity.
Qed.

(** The first of [n + 1] bytes, and the other [n]. *)
Lemma be_bytes_cons : forall n x,
  be_bytes (S n) x = (x / 256 ^ Z.of_nat n) mod 256 :: be_bytes n x.
Proof.
  induction n as [|n IH]; intro x.
  - cbn [be_bytes app]. change (Z.of_nat 0) with 0. rewrite Z.pow_0_r, Z.div_1_r. reflexivity.
  - change (be_bytes (S (S n)) x) with (be_bytes (S n) (x / 256) ++ [x mod 256]).
    rewrite IH. cbn [be_bytes app].
    rewrite Nat2Z.inj_succ, Z.pow_succ_r by lia.
    rewrite Z.div_div by (try apply Z.pow_pos_nonneg; lia). reflexivity.
Qed.

(** The [n] bytes depend only on the value modulo 256^n. *)
Lemma be_bytes_mod : forall n x, be_bytes n (x mod 256 ^ Z.of_nat n) = be_bytes n x.
Proof.
  intros n x. rewrite <- be_val_be_bytes.
  pose proof (be_bytes_be_val (be_bytes n x) (be_bytes_range n x)) as H.
  assert (E : length (be_bytes n x) = n).
  { apply Nat2Z.inj. rewrite <- Zlength_correct. apply Zlength_be_bytes. }
  rewrite E in H. exact H.
Qed.

(** ** bytes(l, x) and int(x) *)

Lemma bytes_eq : forall l x, bytes l x = be_bytes (Z.to_nat l) x.
Proof. reflexivity. Qed.

Lemma Zlength_bytes : forall l x, 0 <= l -> Zlength (bytes l x) = l.
Proof. intros l x Hl. unfold bytes. rewrite Zlength_be_bytes. apply Z2Nat.id. exact Hl. Qed.

Lemma bytes_range : forall l x, bytes_ok (bytes l x).
Proof. intros. apply be_bytes_range. Qed.

Lemma int_bytes_mod : forall l x, 0 <= l -> int (bytes l x) = x mod 2 ^ (8 * l).
Proof.
  intros l x Hl. unfold int, bytes. rewrite be_val_be_bytes, Z2Nat.id by exact Hl.
  rewrite pow256 by exact Hl. reflexivity.
Qed.

(** "int(bytes(l, x)) = x" for the integers that bytes(l, x) is defined for. *)
Lemma int_bytes : forall l x, 0 <= l -> 0 <= x < 2 ^ (8 * l) -> int (bytes l x) = x.
Proof. intros l x Hl Hx. rewrite int_bytes_mod by exact Hl. apply Z.mod_small. exact Hx. Qed.

Lemma int_range : forall x, bytes_ok x -> 0 <= int x < 2 ^ (8 * Zlength x).
Proof.
  intros x H. rewrite <- pow256 by apply Zlength_nonneg. apply be_val_range. exact H.
Qed.

Lemma int_nonneg : forall x, bytes_ok x -> 0 <= int x.
Proof. intros x H. apply int_range. exact H. Qed.

(** "bytes(l, int(x)) = x" for the arrays of l bytes. *)
Lemma bytes_int : forall l x, Zlength x = l -> bytes_ok x -> bytes l (int x) = x.
Proof.
  intros l x <- H. unfold bytes, int. rewrite Zlength_correct, Nat2Z.id.
  apply be_bytes_be_val. exact H.
Qed.

(** Byte arrays of the same length that encode the same integer are equal. *)
Lemma int_inj : forall a b, Zlength a = Zlength b -> bytes_ok a -> bytes_ok b ->
  int a = int b -> a = b.
Proof.
  intros a b Hl Ha Hb H. apply be_val_inj; try assumption.
  apply Nat2Z.inj. rewrite <- !Zlength_correct. exact Hl.
Qed.

Lemma bytes_mod : forall l x, 0 <= l -> bytes l (x mod 2 ^ (8 * l)) = bytes l x.
Proof.
  intros l x Hl. rewrite <- (int_bytes_mod l x) by exact Hl.
  apply bytes_int; [apply Zlength_bytes; exact Hl | apply bytes_range].
Qed.

Lemma int_cons : forall b l, int (b :: l) = b * 2 ^ (8 * Zlength l) + int l.
Proof.
  intros b l. unfold int. rewrite be_val_cons, pow256 by apply Zlength_nonneg. reflexivity.
Qed.

Lemma int_app : forall l1 l2, int (l1 ++ l2) = int l1 * 2 ^ (8 * Zlength l2) + int l2.
Proof.
  intros l1 l2. unfold int. rewrite be_val_app, pow256 by apply Zlength_nonneg. reflexivity.
Qed.

(** The first of l bytes, and the other l - 1. *)
Lemma bytes_cons : forall l x, 0 < l ->
  bytes l x = (x / 2 ^ (8 * (l - 1))) mod 256 :: bytes (l - 1) x.
Proof.
  intros l x Hl. unfold bytes. replace (Z.to_nat l) with (S (Z.to_nat (l - 1))) by lia.
  rewrite be_bytes_cons, Z2Nat.id by lia. rewrite pow256 by lia. reflexivity.
Qed.

(** ** Arrays of 66 bytes *)

(** The encoding in 66 bytes of an integer below 2^528: the first byte has the bits from
    bit 520 on, and the other 65 bytes are the encoding of the 520 bits below. *)
Lemma bytes66_cons : forall x, 0 <= x < 2 ^ 528 ->
  bytes 66 x = x / 2 ^ 520 :: be_bytes 65 (x mod 2 ^ 520).
Proof.
  intros x Hx. rewrite (bytes_cons 66 x) by lia. change (8 * (66 - 1)) with 520.
  f_equal.
  - apply Z.mod_small. split; [apply Z.div_pos; lia | apply Z.div_lt_upper_bound; lia].
  - change (bytes (66 - 1) x = be_bytes 65 (x mod 256 ^ Z.of_nat 65)).
    rewrite be_bytes_mod. reflexivity.
Qed.

(** An array of 66 bytes is its first byte and the 65 bytes after it, which encode an
    integer below 2^520. *)
Lemma bytes66_split : forall l : list Z, Zlength l = 66 -> l = Znth 0 l :: sublist 1 66 l.
Proof.
  intros l Hl. rewrite <- (sublist_next 0 66 l) by lia. symmetry. apply sublist_same; lia.
Qed.

Lemma int66_parts : forall l, Zlength l = 66 -> bytes_ok l ->
  int l = Znth 0 l * 2 ^ 520 + int (sublist 1 66 l) /\
  0 <= Znth 0 l < 256 /\ 0 <= int (sublist 1 66 l) < 2 ^ 520.
Proof.
  intros l Hl Hb.
  assert (Hz : Zlength (sublist 1 66 l) = 65) by (rewrite Zlength_sublist; lia).
  split; [|split].
  - rewrite (bytes66_split l Hl) at 1. rewrite int_cons, Hz. reflexivity.
  - exact (@Forall_Znth Z _ _ l 0 ltac:(lia) Hb).
  - pose proof (int_range (sublist 1 66 l) (Forall_sublist _ 1 66 l Hb)) as H.
    rewrite Hz in H. exact H.
Qed.

(** The value of an array of 66 bytes, split at bit [520 + k] for k < 8, in terms of its
    first byte [b]: the upper part is b / 2^k, and the lower part is the value of the array
    with the first byte b mod 2^k. *)
Lemma int66_div : forall l k, Zlength l = 66 -> bytes_ok l -> 0 <= k ->
  int l / (2 ^ k * 2 ^ 520) = Znth 0 l / 2 ^ k.
Proof.
  intros l k Hl Hb Hk. destruct (int66_parts l Hl Hb) as (E & H0 & H1). rewrite E.
  assert (Hp : 0 < 2 ^ k) by (apply Z.pow_pos_nonneg; lia).
  rewrite (Z.mul_comm (2 ^ k)), <- Z.div_div by lia.
  rewrite Z.div_add_l by lia. rewrite (Z.div_small (int (sublist 1 66 l))) by lia.
  rewrite Z.add_0_r. reflexivity.
Qed.

Lemma int66_mod : forall l k, Zlength l = 66 -> bytes_ok l -> 0 <= k ->
  int l mod (2 ^ k * 2 ^ 520) = int (Znth 0 l mod 2 ^ k :: sublist 1 66 l).
Proof.
  intros l k Hl Hb Hk. destruct (int66_parts l Hl Hb) as (E & H0 & H1).
  assert (Hz : Zlength (sublist 1 66 l) = 65) by (rewrite Zlength_sublist; lia).
  rewrite int_cons, Hz. change (8 * 65) with 520.
  assert (Hp : 0 < 2 ^ k) by (apply Z.pow_pos_nonneg; lia).
  pose proof (Z.mod_pos_bound (Znth 0 l) (2 ^ k) Hp) as Hm.
  pose proof (Z.div_mod (Znth 0 l) (2 ^ k)) as Hd.
  symmetry. apply Z.mod_unique with (Znth 0 l / 2 ^ k).
  - left. nia.
  - rewrite E. nia.
Qed.

(** The cases that the scheme uses: bit 521 (a point: the top bit of x, and the parity of
    y above it), bit 522 (a signature: the encoding of R, and the top bit of s above it). *)
Lemma int66_div_521 : forall l, Zlength l = 66 -> bytes_ok l -> int l / 2 ^ 521 = Znth 0 l / 2.
Proof. intros l Hl Hb. exact (int66_div l 1 Hl Hb ltac:(lia)). Qed.

Lemma int66_mod_521 : forall l, Zlength l = 66 -> bytes_ok l ->
  int l mod 2 ^ 521 = int (Znth 0 l mod 2 :: sublist 1 66 l).
Proof. intros l Hl Hb. exact (int66_mod l 1 Hl Hb ltac:(lia)). Qed.

Lemma int66_div_522 : forall l, Zlength l = 66 -> bytes_ok l -> int l / 2 ^ 522 = Znth 0 l / 4.
Proof. intros l Hl Hb. exact (int66_div l 2 Hl Hb ltac:(lia)). Qed.

Lemma int66_mod_522 : forall l, Zlength l = 66 -> bytes_ok l ->
  int l mod 2 ^ 522 = int (Znth 0 l mod 4 :: sublist 1 66 l).
Proof. intros l Hl Hb. exact (int66_mod l 2 Hl Hb ltac:(lia)). Qed.

(** The value is below 2^(520 + k) exactly if the first byte is below 2^k. *)
Lemma int66_lt_iff : forall l k, Zlength l = 66 -> bytes_ok l -> 0 <= k ->
  (int l < 2 ^ k * 2 ^ 520 <-> Znth 0 l < 2 ^ k).
Proof.
  intros l k Hl Hb Hk. destruct (int66_parts l Hl Hb) as (E & H0 & H1). rewrite E.
  assert (Hp : 0 < 2 ^ k) by (apply Z.pow_pos_nonneg; lia). nia.
Qed.

Lemma int66_ge_522 : forall l, Zlength l = 66 -> bytes_ok l ->
  (2 ^ 522 <=? int l) = (3 <? Znth 0 l).
Proof.
  intros l Hl Hb. pose proof (int66_lt_iff l 2 Hl Hb ltac:(lia)) as H.
  change (2 ^ 2 * 2 ^ 520) with (2 ^ 522) in H. change (2 ^ 2) with 4 in H.
  destruct (Z.leb_spec (2 ^ 522) (int l)), (Z.ltb_spec 3 (Znth 0 l)); try reflexivity; lia.
Qed.

Lemma int66_ge_523 : forall l, Zlength l = 66 -> bytes_ok l ->
  (2 ^ 523 <=? int l) = (7 <? Znth 0 l).
Proof.
  intros l Hl Hb. pose proof (int66_lt_iff l 3 Hl Hb ltac:(lia)) as H.
  change (2 ^ 3 * 2 ^ 520) with (2 ^ 523) in H. change (2 ^ 3) with 8 in H.
  destruct (Z.leb_spec (2 ^ 523) (int l)), (Z.ltb_spec 7 (Znth 0 l)); try reflexivity; lia.
Qed.

(** A byte in front of 65 bytes. *)
Lemma int_cons65 : forall b l, Zlength l = 65 -> int (b :: l) = 2 ^ 520 * b + int l.
Proof. intros b l Hl. rewrite int_cons, Hl. change (8 * 65) with 520. ring. Qed.
