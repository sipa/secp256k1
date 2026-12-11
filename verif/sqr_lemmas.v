(** Facts about repeated squaring modulo p, for the proofs of secp521r1_fe_sqrn_inner and of
    secp521r1_fe_impl_sqrn. *)
From Stdlib Require Import ZArith List Lia.
Require Import fv521.Fe.
Import ListNotations.
Local Open Scope Z_scope.
Local Open Scope fe_scope.

(** Powers of congruent numbers are congruent. *)
Lemma feq_pow : forall x y n, x == y -> x ^ n == y ^ n.
Proof.
  intros x y n H. destruct (Z.neg_nonneg_cases n) as [Hn|Hn].
  - rewrite !Z.pow_neg_r by assumption. reflexivity.
  - revert n Hn. apply natlike_ind.
    + reflexivity.
    + intros n Hn IH. rewrite !Z.pow_succ_r by assumption. apply feq_mul; assumption.
Qed.

(** The first squaring. *)
Lemma sqr_first : forall x r, r == x * x -> r == x ^ (2 ^ 1).
Proof. intros x r H. change (2 ^ 1) with 2. rewrite Z.pow_2_r. exact H. Qed.

(** One more squaring. *)
Lemma sqr_step : forall x t r j, 0 <= j -> t == x ^ (2 ^ j) -> r == t * t ->
  r == x ^ (2 ^ (j + 1)).
Proof.
  intros x t r j Hj Ht Hr.
  rewrite Z.pow_add_r, Z.pow_1_r by lia.
  replace (2 ^ j * 2) with (2 ^ j + 2 ^ j) by ring.
  assert (0 <= 2 ^ j) by (apply Z.pow_nonneg; lia).
  rewrite Z.pow_add_r by assumption.
  etransitivity; [exact Hr|]. apply feq_mul; assumption.
Qed.

(** The bounds of magnitude 1, as numerals. *)
Lemma fe_mag1_bounds : forall a0 a1 a2 a3 a4 a5 a6 a7 a8,
  fe_mag 1 [a0; a1; a2; a3; a4; a5; a6; a7; a8] ->
  0 <= a0 <= 2305843009213726720 /\ 0 <= a1 <= 2305843009213726720 /\
  0 <= a2 <= 2305843009213726720 /\ 0 <= a3 <= 2305843009213726720 /\
  0 <= a4 <= 2305843009213726720 /\ 0 <= a5 <= 2305843009213726720 /\
  0 <= a6 <= 2305843009213726720 /\ 0 <= a7 <= 2305843009213726720 /\
  0 <= a8 <= 1152921504606879744.
Proof.
  intros a0 a1 a2 a3 a4 a5 a6 a7 a8 (_ & b0 & b1 & b2 & b3 & b4 & b5 & b6 & b7 & b8 & E & H).
  injection E as -> -> -> -> -> -> -> -> ->.
  unfold limb_bound, limb8_bound in H. lia.
Qed.

(** The limbs that the squaring leaves are within the limits of magnitude 1. *)
Lemma fe_mag1_intro : forall r0 r1 r2 r3 r4 r5 r6 r7 r8,
  0 <= r0 <= 2^58 + 2^12 -> 0 <= r1 < 2^58 -> 0 <= r2 < 2^58 -> 0 <= r3 < 2^58 ->
  0 <= r4 < 2^58 -> 0 <= r5 < 2^58 -> 0 <= r6 < 2^58 -> 0 <= r7 < 2^58 -> 0 <= r8 < 2^57 ->
  fe_mag 1 [r0; r1; r2; r3; r4; r5; r6; r7; r8].
Proof.
  intros. split; [lia|]. exists r0, r1, r2, r3, r4, r5, r6, r7, r8. split; [reflexivity|].
  unfold limb_bound, limb8_bound. lia.
Qed.
