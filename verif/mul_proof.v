(** The models of the multiplication and of the squaring (mul_model.v) are correct: for limbs
    within the limits of magnitude 8, no operation wraps around, the result is within the limits
    of magnitude 1, and it is congruent to the product modulo p. *)
From Stdlib Require Import ZArith List Lia.
Require Import fv521.Word fv521.Fe fv521.generated.mul_model.
Import ListNotations.
Local Open Scope Z_scope.
Local Open Scope fe_scope.

(** ** One lemma for each kind of statement

    Each gives the value without wrapping around and a bound for it. The bounds are numerals: the
    tactic below computes them as it goes through the statements. *)

Lemma step_double : forall x X, 0 <= x <= X -> (X * 2 <? 2^64) = true ->
  u64_mul x 2 = 2 * x /\ 0 <= 2 * x <= 2 * X.
Proof.
  intros x X Hx HX. apply Z.ltb_lt in HX. unfold u64_mul. split; [|lia].
  rewrite Z.mod_small by lia. ring.
Qed.

Lemma step_mul : forall a b A B, 0 <= a <= A -> 0 <= b <= B ->
  u128_mul a b = a * b /\ 0 <= a * b <= A * B.
Proof. intros. unfold u128_mul. split; [reflexivity|]. nia. Qed.

Lemma step_accum_mul : forall c a b C A B, 0 <= c <= C -> 0 <= a <= A -> 0 <= b <= B ->
  (C + A * B <? 2^128) = true ->
  u128_accum_mul c a b = c + a * b /\ 0 <= c + a * b <= C + A * B.
Proof.
  intros c a b C A B Hc Ha Hb H. apply Z.ltb_lt in H. unfold u128_accum_mul.
  assert (0 <= a * b <= A * B) by nia. split; [|lia]. apply Z.mod_small. lia.
Qed.

Lemma step_accum_u64 : forall c a C A, 0 <= c <= C -> 0 <= a <= A ->
  (C + A <? 2^128) = true ->
  u128_accum_u64 c a = c + a /\ 0 <= c + a <= C + A.
Proof.
  intros c a C A Hc Ha H. apply Z.ltb_lt in H. unfold u128_accum_u64.
  split; [|lia]. apply Z.mod_small. lia.
Qed.

Lemma land_ones_mod : forall c k, 0 <= k <= 64 ->
  Z.land (c mod 2^64) (2^k - 1) = c mod 2^k.
Proof.
  intros c k Hk. replace (2^k - 1) with (Z.ones k) by (rewrite Z.ones_equiv; lia).
  rewrite Z.land_ones by lia.
  replace 64 with (k + (64 - k)) by lia. rewrite Z.pow_add_r by lia.
  rewrite Z.rem_mul_r by (apply Z.pow_nonzero + apply Z.pow_pos_nonneg; lia).
  rewrite Z.mul_comm, Z.mod_add by (apply Z.pow_nonzero; lia).
  apply Z.mod_mod. apply Z.pow_nonzero; lia.
Qed.

Lemma step_low57 : forall c,
  Z.land (u128_to_u64 c) M57 = c - 2^57 * (c / 2^57) /\
  0 <= c - 2^57 * (c / 2^57) <= 144115188075855871.
Proof.
  intro c. unfold u128_to_u64. change M57 with (2^57 - 1). rewrite land_ones_mod by lia.
  rewrite Z.mod_eq by discriminate. split; [reflexivity|].
  pose proof (Z.mod_pos_bound c (2^57) eq_refl) as H. rewrite Z.mod_eq in H by discriminate. lia.
Qed.

Lemma step_low58 : forall c,
  Z.land (u128_to_u64 c) M58 = c - 2^58 * (c / 2^58) /\
  0 <= c - 2^58 * (c / 2^58) <= 288230376151711743.
Proof.
  intro c. unfold u128_to_u64. change M58 with (2^58 - 1). rewrite land_ones_mod by lia.
  rewrite Z.mod_eq by discriminate. split; [reflexivity|].
  pose proof (Z.mod_pos_bound c (2^58) eq_refl) as H. rewrite Z.mod_eq in H by discriminate. lia.
Qed.

Lemma step_rshift : forall c C k, 0 <= c <= C -> 0 <= k ->
  u128_rshift c k = c / 2^k /\ 0 <= c / 2^k <= C / 2^k.
Proof.
  intros c C k Hc Hk. unfold u128_rshift. split; [reflexivity|].
  assert (0 < 2^k) by (apply Z.pow_pos_nonneg; lia).
  split; [apply Z.div_pos; lia | apply Z.div_le_mono; lia].
Qed.

Lemma step_add_low : forall r c R C, 0 <= r <= R -> 0 <= c <= C -> (R + C <? 2^64) = true ->
  u64_add r (u128_to_u64 c) = r + c /\ 0 <= r + c <= R + C.
Proof.
  intros r c R C Hr Hc H. apply Z.ltb_lt in H. unfold u64_add, u128_to_u64.
  rewrite (Z.mod_small c) by lia. split; [|lia]. apply Z.mod_small. lia.
Qed.

(** ** Going through the statements of a model *)

(** Replaces the bound [e] of hypothesis [H : 0 <= _ <= e] by its value. *)
Ltac eval_bound H :=
  lazymatch type of H with
  | 0 <= ?x <= ?e => let v := eval vm_compute in e in change (0 <= x <= v) in H
  end.

Ltac side := first [eassumption | vm_compute; reflexivity | lia].

(** Finds an operation in the goal whose operands have bounds in the context, replaces it by its
    value without wrapping around, and adds the bound of that value to the context. A shift
    introduces a variable [q] for the quotient; the low bits of the shifted value are handled
    before the shift, so that they are in terms of [q] as well. *)
Ltac model_step :=
  match goal with
  | |- context [u64_mul ?a 2] =>
      let Heq := fresh in let Hb := fresh "Hb" in
      destruct (step_double a _ ltac:(eassumption) ltac:(vm_compute; reflexivity)) as [Heq Hb];
      eval_bound Hb; rewrite Heq; clear Heq
  | |- context [u128_mul ?a ?b] =>
      let Heq := fresh in let Hb := fresh "Hb" in
      destruct (step_mul a b _ _ ltac:(eassumption) ltac:(eassumption)) as [Heq Hb];
      eval_bound Hb; rewrite Heq; clear Heq
  | |- context [u128_accum_mul ?c ?a ?b] =>
      let Heq := fresh in let Hb := fresh "Hb" in
      destruct (step_accum_mul c a b _ _ _ ltac:(eassumption) ltac:(eassumption)
                  ltac:(eassumption) ltac:(vm_compute; reflexivity)) as [Heq Hb];
      eval_bound Hb; rewrite Heq; clear Heq
  | |- context [u128_accum_u64 ?c ?a] =>
      let Heq := fresh in let Hb := fresh "Hb" in
      destruct (step_accum_u64 c a _ _ ltac:(eassumption) ltac:(eassumption)
                  ltac:(vm_compute; reflexivity)) as [Heq Hb];
      eval_bound Hb; rewrite Heq; clear Heq
  | |- context [Z.land (u128_to_u64 ?c) M57] =>
      let Heq := fresh in let Hb := fresh "Hb" in
      match goal with _ : 0 <= c <= _ |- _ => idtac end;
      destruct (step_low57 c) as [Heq Hb];
      rewrite Heq; clear Heq
  | |- context [Z.land (u128_to_u64 ?c) M58] =>
      let Heq := fresh in let Hb := fresh "Hb" in
      match goal with _ : 0 <= c <= _ |- _ => idtac end;
      destruct (step_low58 c) as [Heq Hb];
      rewrite Heq; clear Heq
  | |- context [u64_add ?r (u128_to_u64 ?c)] =>
      let Heq := fresh in let Hb := fresh "Hb" in
      destruct (step_add_low r c _ _ ltac:(eassumption) ltac:(eassumption)
                  ltac:(vm_compute; reflexivity)) as [Heq Hb];
      eval_bound Hb; rewrite Heq; clear Heq
  end.

Ltac shift_step :=
  match goal with
  | |- context [u128_rshift ?c ?k] =>
      let Heq := fresh in let Hb := fresh "Hb" in let q := fresh "q" in
      destruct (step_rshift c _ k ltac:(eassumption) ltac:(lia)) as [Heq Hb];
      eval_bound Hb; rewrite Heq; clear Heq;
      set (q := c / 2^k) in *; clearbody q
  end.

Ltac model_steps := repeat first [model_step | shift_step].

(** Proves a bound of the result from the bound in the context. *)
Ltac result_bound :=
  match goal with
  | H : 0 <= ?e <= ?K |- 0 <= ?e <= ?K' => clear - H; lia
  | H : 0 <= ?e <= ?K |- 0 <= ?e < ?K' => clear - H; lia
  end.

(** ** The multiplication *)

(** The limbs that the tactic arrives at for the multiplication stand for the product, up to a
    multiple of p: [q] is the carry out of column 8, [q0], ..., [q7] are those out of the columns
    0, ..., 7, and [q8] is what the last step adds to limb 0.

    This identity is a lemma of its own, and not a step of the proof of the theorem below,
    because it is checked much faster outside of the context of that proof. *)
Lemma mul_identity : forall a0 a1 a2 a3 a4 a5 a6 a7 a8 b0 b1 b2 b3 b4 b5 b6 b7 b8 q q0 q1 q2 q3 q4 q5 q6 q7 q8 : Z,
  feval [q + a1 * (2 * b8) + a2 * (2 * b7) + a3 * (2 * b6) + a4 * (2 * b5) + a5 * (2 * b4) + a6
  * (2 * b3) + a7 * (2 * b2) + a8 * (2 * b1) + a0 * b0 - 2 ^ 58 * q0 + q8; q0 + a1 * b0 + a2 *
  (2 * b8) + a3 * (2 * b7) + a4 * (2 * b6) + a5 * (2 * b5) + a6 * (2 * b4) + a7 * (2 * b3) + a8
  * (2 * b2) + a0 * b1 - 2 ^ 58 * q1; q1 + a1 * b1 + a2 * b0 + a3 * (2 * b8) + a4 * (2 * b7) +
  a5 * (2 * b6) + a6 * (2 * b5) + a7 * (2 * b4) + a8 * (2 * b3) + a0 * b2 - 2 ^ 58 * q2; q2 + a1
  * b2 + a2 * b1 + a3 * b0 + a4 * (2 * b8) + a5 * (2 * b7) + a6 * (2 * b6) + a7 * (2 * b5) + a8
  * (2 * b4) + a0 * b3 - 2 ^ 58 * q3; q3 + a1 * b3 + a2 * b2 + a3 * b1 + a4 * b0 + a5 * (2 * b8)
  + a6 * (2 * b7) + a7 * (2 * b6) + a8 * (2 * b5) + a0 * b4 - 2 ^ 58 * q4; q4 + a1 * b4 + a2 *
  b3 + a3 * b2 + a4 * b1 + a5 * b0 + a6 * (2 * b8) + a7 * (2 * b7) + a8 * (2 * b6) + a0 * b5 - 2
  ^ 58 * q5; q5 + a1 * b5 + a2 * b4 + a3 * b3 + a4 * b2 + a5 * b1 + a6 * b0 + a7 * (2 * b8) + a8
  * (2 * b7) + a0 * b6 - 2 ^ 58 * q6; q6 + a1 * b6 + a2 * b5 + a3 * b4 + a4 * b3 + a5 * b2 + a6
  * b1 + a7 * b0 + a8 * (2 * b8) + a0 * b7 - 2 ^ 58 * q7; q7 + (a1 * b7 + a2 * b6 + a3 * b5 + a4
  * b4 + a5 * b3 + a6 * b2 + a7 * b1 + a8 * b0 + a0 * b8 - 2 ^ 57 * q) - 2 ^ 57 * q8] = feval
  [a0; a1; a2; a3; a4; a5; a6; a7; a8] * feval [b0; b1; b2; b3; b4; b5; b6; b7; b8] + (- (q +
  q8) - 2 * (a1 * b8 + a2 * b7 + a2 * b8 * 2 ^ 58 + a3 * b6 + a3 * b7 * 2 ^ 58 + a3 * b8 * 2 ^
  116 + a4 * b5 + a4 * b6 * 2 ^ 58 + a4 * b7 * 2 ^ 116 + a4 * b8 * 2 ^ 174 + a5 * b4 + a5 * b5 *
  2 ^ 58 + a5 * b6 * 2 ^ 116 + a5 * b7 * 2 ^ 174 + a5 * b8 * 2 ^ 232 + a6 * b3 + a6 * b4 * 2 ^
  58 + a6 * b5 * 2 ^ 116 + a6 * b6 * 2 ^ 174 + a6 * b7 * 2 ^ 232 + a6 * b8 * 2 ^ 290 + a7 * b2 +
  a7 * b3 * 2 ^ 58 + a7 * b4 * 2 ^ 116 + a7 * b5 * 2 ^ 174 + a7 * b6 * 2 ^ 232 + a7 * b7 * 2 ^
  290 + a7 * b8 * 2 ^ 348 + a8 * b1 + a8 * b2 * 2 ^ 58 + a8 * b3 * 2 ^ 116 + a8 * b4 * 2 ^ 174 +
  a8 * b5 * 2 ^ 232 + a8 * b6 * 2 ^ 290 + a8 * b7 * 2 ^ 348 + a8 * b8 * 2 ^ 406)) * p521.
Proof. intros. unfold feval, p521. ring. Qed.

Theorem mul_model_correct : forall a0 a1 a2 a3 a4 a5 a6 a7 a8 b0 b1 b2 b3 b4 b5 b6 b7 b8,
  0 <= a0 <= 2305843009213726720 ->
  0 <= a1 <= 2305843009213726720 ->
  0 <= a2 <= 2305843009213726720 ->
  0 <= a3 <= 2305843009213726720 ->
  0 <= a4 <= 2305843009213726720 ->
  0 <= a5 <= 2305843009213726720 ->
  0 <= a6 <= 2305843009213726720 ->
  0 <= a7 <= 2305843009213726720 ->
  0 <= a8 <= 1152921504606879744 ->
  0 <= b0 <= 2305843009213726720 ->
  0 <= b1 <= 2305843009213726720 ->
  0 <= b2 <= 2305843009213726720 ->
  0 <= b3 <= 2305843009213726720 ->
  0 <= b4 <= 2305843009213726720 ->
  0 <= b5 <= 2305843009213726720 ->
  0 <= b6 <= 2305843009213726720 ->
  0 <= b7 <= 2305843009213726720 ->
  0 <= b8 <= 1152921504606879744 ->
  exists r0 r1 r2 r3 r4 r5 r6 r7 r8,
    mul_model a0 a1 a2 a3 a4 a5 a6 a7 a8 b0 b1 b2 b3 b4 b5 b6 b7 b8 = [r0; r1; r2; r3; r4; r5; r6; r7; r8] /\
    0 <= r0 <= 2^58 + 2^12 /\ 0 <= r1 < 2^58 /\ 0 <= r2 < 2^58 /\ 0 <= r3 < 2^58 /\
    0 <= r4 < 2^58 /\ 0 <= r5 < 2^58 /\ 0 <= r6 < 2^58 /\ 0 <= r7 < 2^58 /\ 0 <= r8 < 2^57 /\
    feval [r0; r1; r2; r3; r4; r5; r6; r7; r8]
    == feval [a0; a1; a2; a3; a4; a5; a6; a7; a8] * feval [b0; b1; b2; b3; b4; b5; b6; b7; b8].
Proof.
  intros. unfold mul_model. cbv zeta.
  model_steps.
  do 9 eexists. split; [reflexivity|].
  repeat (split; [result_bound|]).
  apply feq_intro with (k := - (q + q8) - 2 * (a1 * b8 + a2 * b7 + a2 * b8 * 2^58 + a3 * b6 + a3 * b7 * 2^58 + a3 * b8 * 2^116 + a4 * b5 + a4 * b6 * 2^58 + a4 * b7 * 2^116 + a4 * b8 * 2^174 + a5 * b4 + a5 * b5 * 2^58 + a5 * b6 * 2^116 + a5 * b7 * 2^174 + a5 * b8 * 2^232 + a6 * b3 + a6 * b4 * 2^58 + a6 * b5 * 2^116 + a6 * b6 * 2^174 + a6 * b7 * 2^232 + a6 * b8 * 2^290 + a7 * b2 + a7 * b3 * 2^58 + a7 * b4 * 2^116 + a7 * b5 * 2^174 + a7 * b6 * 2^232 + a7 * b7 * 2^290 + a7 * b8 * 2^348 + a8 * b1 + a8 * b2 * 2^58 + a8 * b3 * 2^116 + a8 * b4 * 2^174 + a8 * b5 * 2^232 + a8 * b6 * 2^290 + a8 * b7 * 2^348 + a8 * b8 * 2^406)).
  apply mul_identity.
Qed.

(** ** The squaring *)

(** The same for the squaring. *)
Lemma sqr_identity : forall a0 a1 a2 a3 a4 a5 a6 a7 a8 q q0 q1 q2 q3 q4 q5 q6 q7 q8 : Z,
  feval [q + 2 * a4 * (2 * a5) + 2 * a3 * (2 * a6) + 2 * a2 * (2 * a7) + 2 * a1 * (2 * a8) + a0
  * a0 - 2 ^ 58 * q0 + q8; q0 + a5 * (2 * a5) + 2 * a4 * (2 * a6) + 2 * a3 * (2 * a7) + 2 * a2 *
  (2 * a8) + a0 * (2 * a1) - 2 ^ 58 * q1; q1 + 2 * a5 * (2 * a6) + 2 * a4 * (2 * a7) + 2 * a3 *
  (2 * a8) + a1 * a1 + a0 * (2 * a2) - 2 ^ 58 * q2; q2 + a6 * (2 * a6) + 2 * a5 * (2 * a7) + 2 *
  a4 * (2 * a8) + a1 * (2 * a2) + a0 * (2 * a3) - 2 ^ 58 * q3; q3 + 2 * a6 * (2 * a7) + 2 * a5 *
  (2 * a8) + a2 * a2 + a1 * (2 * a3) + a0 * (2 * a4) - 2 ^ 58 * q4; q4 + a7 * (2 * a7) + 2 * a6
  * (2 * a8) + a2 * (2 * a3) + a1 * (2 * a4) + a0 * (2 * a5) - 2 ^ 58 * q5; q5 + 2 * a7 * (2 *
  a8) + a3 * a3 + a2 * (2 * a4) + a1 * (2 * a5) + a0 * (2 * a6) - 2 ^ 58 * q6; q6 + a8 * (2 *
  a8) + a3 * (2 * a4) + a2 * (2 * a5) + a1 * (2 * a6) + a0 * (2 * a7) - 2 ^ 58 * q7; q7 + (a4 *
  a4 + a3 * (2 * a5) + a2 * (2 * a6) + a1 * (2 * a7) + a0 * (2 * a8) - 2 ^ 57 * q) - 2 ^ 57 *
  q8] = feval [a0; a1; a2; a3; a4; a5; a6; a7; a8] * feval [a0; a1; a2; a3; a4; a5; a6; a7; a8]
  + (- (q + q8) - 2 * (a1 * a8 + a2 * a7 + a2 * a8 * 2 ^ 58 + a3 * a6 + a3 * a7 * 2 ^ 58 + a3 *
  a8 * 2 ^ 116 + a4 * a5 + a4 * a6 * 2 ^ 58 + a4 * a7 * 2 ^ 116 + a4 * a8 * 2 ^ 174 + a5 * a4 +
  a5 * a5 * 2 ^ 58 + a5 * a6 * 2 ^ 116 + a5 * a7 * 2 ^ 174 + a5 * a8 * 2 ^ 232 + a6 * a3 + a6 *
  a4 * 2 ^ 58 + a6 * a5 * 2 ^ 116 + a6 * a6 * 2 ^ 174 + a6 * a7 * 2 ^ 232 + a6 * a8 * 2 ^ 290 +
  a7 * a2 + a7 * a3 * 2 ^ 58 + a7 * a4 * 2 ^ 116 + a7 * a5 * 2 ^ 174 + a7 * a6 * 2 ^ 232 + a7 *
  a7 * 2 ^ 290 + a7 * a8 * 2 ^ 348 + a8 * a1 + a8 * a2 * 2 ^ 58 + a8 * a3 * 2 ^ 116 + a8 * a4 *
  2 ^ 174 + a8 * a5 * 2 ^ 232 + a8 * a6 * 2 ^ 290 + a8 * a7 * 2 ^ 348 + a8 * a8 * 2 ^ 406)) *
  p521.
Proof. intros. unfold feval, p521. ring. Qed.

Theorem sqr_model_correct : forall a0 a1 a2 a3 a4 a5 a6 a7 a8,
  0 <= a0 <= 2305843009213726720 ->
  0 <= a1 <= 2305843009213726720 ->
  0 <= a2 <= 2305843009213726720 ->
  0 <= a3 <= 2305843009213726720 ->
  0 <= a4 <= 2305843009213726720 ->
  0 <= a5 <= 2305843009213726720 ->
  0 <= a6 <= 2305843009213726720 ->
  0 <= a7 <= 2305843009213726720 ->
  0 <= a8 <= 1152921504606879744 ->
  exists r0 r1 r2 r3 r4 r5 r6 r7 r8,
    sqr_model a0 a1 a2 a3 a4 a5 a6 a7 a8 = [r0; r1; r2; r3; r4; r5; r6; r7; r8] /\
    0 <= r0 <= 2^58 + 2^12 /\ 0 <= r1 < 2^58 /\ 0 <= r2 < 2^58 /\ 0 <= r3 < 2^58 /\
    0 <= r4 < 2^58 /\ 0 <= r5 < 2^58 /\ 0 <= r6 < 2^58 /\ 0 <= r7 < 2^58 /\ 0 <= r8 < 2^57 /\
    feval [r0; r1; r2; r3; r4; r5; r6; r7; r8]
    == feval [a0; a1; a2; a3; a4; a5; a6; a7; a8] * feval [a0; a1; a2; a3; a4; a5; a6; a7; a8].
Proof.
  intros. unfold sqr_model. cbv zeta.
  model_steps.
  do 9 eexists. split; [reflexivity|].
  repeat (split; [result_bound|]).
  apply feq_intro with (k := - (q + q8) - 2 * (a1 * a8 + a2 * a7 + a2 * a8 * 2^58 + a3 * a6 + a3 * a7 * 2^58 + a3 * a8 * 2^116 + a4 * a5 + a4 * a6 * 2^58 + a4 * a7 * 2^116 + a4 * a8 * 2^174 + a5 * a4 + a5 * a5 * 2^58 + a5 * a6 * 2^116 + a5 * a7 * 2^174 + a5 * a8 * 2^232 + a6 * a3 + a6 * a4 * 2^58 + a6 * a5 * 2^116 + a6 * a6 * 2^174 + a6 * a7 * 2^232 + a6 * a8 * 2^290 + a7 * a2 + a7 * a3 * 2^58 + a7 * a4 * 2^116 + a7 * a5 * 2^174 + a7 * a6 * 2^232 + a7 * a7 * 2^290 + a7 * a8 * 2^348 + a8 * a1 + a8 * a2 * 2^58 + a8 * a3 * 2^116 + a8 * a4 * 2^174 + a8 * a5 * 2^232 + a8 * a6 * 2^290 + a8 * a7 * 2^348 + a8 * a8 * 2^406)).
  apply sqr_identity.
Qed.
