(** secp256k1_rotr32 (util.h): the rotation of a 32-bit word to the right. Mathematics only; no
    C code here. *)
From Stdlib Require Import ZArith Lia.
Local Open Scope Z_scope.

(** [x] rotated to the right by [n] bits (modulo 32), for a 32-bit [x]: what the C function
    computes for [by = n], [(x >> (by & 31)) | (x << (-by & 31))] in uint32_t. *)
Definition rotr32 (x n : Z) : Z :=
  Z.lor (Z.shiftr x (n mod 32)) (Z.shiftl x ((- n) mod 32) mod 2^32).

Lemma rotr32_range : forall x n, 0 <= x < 2^32 -> 0 <= rotr32 x n < 2^32.
Proof.
  intros x n Hx. unfold rotr32.
  pose proof (Z.mod_pos_bound n 32 ltac:(lia)) as Hs.
  pose proof (Z.mod_pos_bound (Z.shiftl x ((- n) mod 32)) (2^32) ltac:(lia)) as Hb.
  assert (Ha : 0 <= Z.shiftr x (n mod 32) < 2^32).
  { rewrite Z.shiftr_div_pow2 by lia.
    assert (0 < 2 ^ (n mod 32)) by (apply Z.pow_pos_nonneg; lia).
    split; [apply Z.div_pos; lia|]. apply Z.div_lt_upper_bound; [lia|]. nia. }
  split; [apply Z.lor_nonneg; lia|].
  set (a := Z.shiftr x (n mod 32)) in *. set (b := Z.shiftl x ((- n) mod 32) mod 2^32) in *.
  destruct (Z.eq_dec (Z.lor a b) 0) as [E|E]; [rewrite E; lia|].
  assert (Hpos : 0 < Z.lor a b) by (pose proof (proj2 (Z.lor_nonneg a b) ltac:(lia)); lia).
  apply Z.log2_lt_pow2; [exact Hpos|]. rewrite Z.log2_lor by lia.
  apply Z.max_lub_lt.
  - destruct (Z.eq_dec a 0) as [->|]; [reflexivity|]. apply Z.log2_lt_pow2; lia.
  - destruct (Z.eq_dec b 0) as [->|]; [reflexivity|]. apply Z.log2_lt_pow2; lia.
Qed.

(** It is a rotation: bit [i] of the result is bit [i + n] (modulo 32) of [x]. *)
Theorem rotr32_testbit : forall x n i, 0 <= x < 2^32 -> 0 <= i < 32 ->
  Z.testbit (rotr32 x n) i = Z.testbit x ((i + n) mod 32).
Proof.
  intros x n i Hx Hi. unfold rotr32.
  pose proof (Z.mod_pos_bound n 32 ltac:(lia)) as Hs.
  assert (Hhigh : forall j, 32 <= j -> Z.testbit x j = false).
  { intros j Hj. destruct (Z.eq_dec x 0) as [->|]; [apply Z.testbit_0_l|].
    apply Z.bits_above_log2; [lia|]. apply Z.lt_le_trans with 32; [|exact Hj].
    apply Z.log2_lt_pow2; lia. }
  rewrite Z.lor_spec, Z.shiftr_spec by lia.
  rewrite Z.mod_pow2_bits_low by lia.
  set (s := n mod 32) in *.
  assert (Et : (- n) mod 32 = (32 - s) mod 32).
  { unfold s. rewrite <- (Z.mod_add (- n) 1 32) by lia.
    rewrite Zminus_mod_idemp_r. f_equal. lia. }
  assert (Ei : (i + n) mod 32 = (i + s) mod 32).
  { unfold s. rewrite Zplus_mod_idemp_r. reflexivity. }
  rewrite Et, Ei.
  destruct (Z.eq_dec s 0) as [E0|E0].
  - rewrite E0. change ((32 - 0) mod 32) with 0. rewrite Z.shiftl_0_r, Z.add_0_r.
    rewrite Z.mod_small by lia. apply Bool.orb_diag.
  - rewrite (Z.mod_small (32 - s)) by lia.
    destruct (Z_lt_le_dec (i + s) 32) as [Hlt|Hge].
    + rewrite Z.mod_small by lia.
      rewrite Z.shiftl_spec_low by lia. apply Bool.orb_false_r.
    + rewrite Hhigh by lia. rewrite Z.shiftl_spec by lia.
      replace (i - (32 - s)) with (i + s - 32) by lia.
      replace ((i + s) mod 32) with (i + s - 32); [reflexivity|].
      apply Z.mod_unique_pos with 1; lia.
Qed.

(** The lowest bit of the result is bit [n] of [x]. *)
Corollary rotr32_bit0 : forall x n, 0 <= x < 2^32 -> 0 <= n < 32 ->
  Z.testbit (rotr32 x n) 0 = Z.testbit x n.
Proof.
  intros x n Hx Hb. rewrite rotr32_testbit by lia. rewrite Z.add_0_l, Z.mod_small by lia.
  reflexivity.
Qed.
