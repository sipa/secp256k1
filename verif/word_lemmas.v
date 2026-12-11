(** Basic facts about the operations of Word.v: when they do not wrap around, and the shifts and
    masks in terms of division and remainder. *)
From Stdlib Require Import ZArith Lia Bool.
Require Import fv521.Word.
Local Open Scope Z_scope.

Lemma u64_add_small : forall x y, 0 <= x + y < 2^64 -> u64_add x y = x + y.
Proof. intros. unfold u64_add. apply Z.mod_small. assumption. Qed.

Lemma u64_sub_small : forall x y, 0 <= x - y < 2^64 -> u64_sub x y = x - y.
Proof. intros. unfold u64_sub. apply Z.mod_small. assumption. Qed.

Lemma u64_mul_small : forall x y, 0 <= x * y < 2^64 -> u64_mul x y = x * y.
Proof. intros. unfold u64_mul. apply Z.mod_small. assumption. Qed.

Lemma u64_add_eq : forall x y, u64_add x y = (x + y) mod 2^64.
Proof. reflexivity. Qed.
Lemma u64_sub_eq : forall x y, u64_sub x y = (x - y) mod 2^64.
Proof. reflexivity. Qed.
Lemma u64_mul_eq : forall x y, u64_mul x y = (x * y) mod 2^64.
Proof. reflexivity. Qed.

(** [x & (2^k - 1)] *)
Lemma land_ones : forall x k, 0 <= k -> Z.land x (2^k - 1) = x mod 2^k.
Proof.
  intros x k Hk. replace (2^k - 1) with (Z.ones k) by (rewrite Z.ones_equiv; lia).
  apply Z.land_ones. assumption.
Qed.

(** The two masks of the field code. *)
Lemma land_M58 : forall x, Z.land x 288230376151711743 = x mod 2^58.
Proof. intro. apply (land_ones x 58). lia. Qed.
Lemma land_M57 : forall x, Z.land x 144115188075855871 = x mod 2^57.
Proof. intro. apply (land_ones x 57). lia. Qed.

Lemma shiftr_div : forall x k, 0 <= k -> Z.shiftr x k = x / 2^k.
Proof. intros. apply Z.shiftr_div_pow2. assumption. Qed.

Lemma shiftl_mul : forall x k, 0 <= k -> Z.shiftl x k = x * 2^k.
Proof. intros. apply Z.shiftl_mul_pow2. assumption. Qed.

(** A value below 2^k and a multiple of 2^k: [|] is [+]. *)
Lemma lor_add_disjoint : forall x y k, 0 <= k -> 0 <= x < 2^k -> 0 <= y ->
  Z.lor x (y * 2^k) = x + y * 2^k.
Proof.
  intros x y k Hk Hx Hy. rewrite <- Z.shiftl_mul_pow2 by assumption.
  assert (Hl : Z.land x (Z.shiftl y k) = 0).
  { apply Z.bits_inj'. intros n Hn.
    rewrite Z.land_spec, Z.bits_0. destruct (Z.lt_ge_cases n k).
    - rewrite Z.shiftl_spec_low by assumption. apply andb_false_r.
    - replace (Z.testbit x n) with false; [reflexivity|].
      symmetry. destruct (Z.eq_dec x 0) as [->|]; [apply Z.bits_0|].
      apply Z.bits_above_log2; [lia|]. apply Z.lt_le_trans with k; [|assumption].
      apply Z.log2_lt_pow2; lia. }
  rewrite <- Z.lxor_lor by assumption. symmetry. apply Z.add_nocarry_lxor. assumption.
Qed.
