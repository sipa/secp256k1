(** The models of the normalization functions (norm_model.v) are correct: for limbs within the
    limits of a magnitude of at most 32 no addition wraps around, and the results are what the
    specifications of the functions say. *)
From Stdlib Require Import ZArith List Lia Bool.
Require Import fv521.Word fv521.Fe fv521.word_lemmas fv521.norm_model.
Import ListNotations.
Local Open Scope Z_scope.
Local Open Scope fe_scope.

(** ** [fe_mag] and [fe_norm] of 9 given limbs *)

Lemma fe_mag_inv : forall m a0 a1 a2 a3 a4 a5 a6 a7 a8,
  fe_mag m [a0; a1; a2; a3; a4; a5; a6; a7; a8] ->
  0 <= m <= 32 /\
  0 <= a0 <= m * limb_bound /\ 0 <= a1 <= m * limb_bound /\ 0 <= a2 <= m * limb_bound /\
  0 <= a3 <= m * limb_bound /\ 0 <= a4 <= m * limb_bound /\ 0 <= a5 <= m * limb_bound /\
  0 <= a6 <= m * limb_bound /\ 0 <= a7 <= m * limb_bound /\ 0 <= a8 <= m * limb8_bound.
Proof.
  intros m a0 a1 a2 a3 a4 a5 a6 a7 a8
         (Hm & b0 & b1 & b2 & b3 & b4 & b5 & b6 & b7 & b8 & E & H).
  injection E as -> -> -> -> -> -> -> -> ->. tauto.
Qed.

Lemma fe_mag_intro : forall m a0 a1 a2 a3 a4 a5 a6 a7 a8,
  0 <= m <= 32 ->
  0 <= a0 <= m * limb_bound -> 0 <= a1 <= m * limb_bound -> 0 <= a2 <= m * limb_bound ->
  0 <= a3 <= m * limb_bound -> 0 <= a4 <= m * limb_bound -> 0 <= a5 <= m * limb_bound ->
  0 <= a6 <= m * limb_bound -> 0 <= a7 <= m * limb_bound -> 0 <= a8 <= m * limb8_bound ->
  fe_mag m [a0; a1; a2; a3; a4; a5; a6; a7; a8].
Proof.
  intros. split; [assumption|]. exists a0, a1, a2, a3, a4, a5, a6, a7, a8.
  split; [reflexivity|]. tauto.
Qed.

Lemma fe_norm_inv : forall a0 a1 a2 a3 a4 a5 a6 a7 a8,
  fe_norm [a0; a1; a2; a3; a4; a5; a6; a7; a8] ->
  0 <= a0 < 2^58 /\ 0 <= a1 < 2^58 /\ 0 <= a2 < 2^58 /\ 0 <= a3 < 2^58 /\ 0 <= a4 < 2^58 /\
  0 <= a5 < 2^58 /\ 0 <= a6 < 2^58 /\ 0 <= a7 < 2^58 /\ 0 <= a8 < 2^57 /\
  feval [a0; a1; a2; a3; a4; a5; a6; a7; a8] < p521.
Proof.
  intros a0 a1 a2 a3 a4 a5 a6 a7 a8 (b0 & b1 & b2 & b3 & b4 & b5 & b6 & b7 & b8 & E & H).
  injection E as <- <- <- <- <- <- <- <- <-.
  unfold feval, p521 in *. lia.
Qed.

Lemma fe_norm_intro : forall a0 a1 a2 a3 a4 a5 a6 a7 a8,
  0 <= a0 < 2^58 -> 0 <= a1 < 2^58 -> 0 <= a2 < 2^58 -> 0 <= a3 < 2^58 -> 0 <= a4 < 2^58 ->
  0 <= a5 < 2^58 -> 0 <= a6 < 2^58 -> 0 <= a7 < 2^58 -> 0 <= a8 ->
  feval [a0; a1; a2; a3; a4; a5; a6; a7; a8] < p521 ->
  fe_norm [a0; a1; a2; a3; a4; a5; a6; a7; a8].
Proof.
  intros. exists a0, a1, a2, a3, a4, a5, a6, a7, a8. split; [reflexivity|]. tauto.
Qed.

(** ** The carry pass *)

(** One step: nothing wraps around, the carry is at most 32. *)
Lemma carry_step : forall a c, 0 <= a <= 2^63 + 2^17 -> 0 <= c <= 32 ->
  0 <= Z.land (u64_add a c) N58 < 2^58 /\ 0 <= Z.shiftr (u64_add a c) 58 <= 32 /\
  Z.land (u64_add a c) N58 + 2^58 * Z.shiftr (u64_add a c) 58 = a + c.
Proof.
  intros a c Ha Hc. rewrite u64_add_small by lia. unfold N58.
  rewrite land_M58, shiftr_div by lia.
  pose proof (Z.div_mod (a + c) (2^58) ltac:(lia)).
  pose proof (Z.mod_pos_bound (a + c) (2^58) ltac:(lia)). lia.
Qed.

(** A limb below 2^58 with no carry coming in stays as it is and gives no carry. *)
Lemma carry_step_id : forall a, 0 <= a < 2^58 ->
  Z.land (u64_add a 0) N58 = a /\ Z.shiftr (u64_add a 0) 58 = 0.
Proof.
  intros a Ha. rewrite u64_add_small by lia. rewrite Z.add_0_r. unfold N58.
  rewrite land_M58, shiftr_div by lia. split; [apply Z.mod_small | apply Z.div_small]; lia.
Qed.

(** The limbs 0..7 of the result are below 2^58, and the value has grown by [x]. *)
Lemma carry_pass_spec : forall x t0 t1 t2 t3 t4 t5 t6 t7 t8,
  0 <= x <= 32 ->
  0 <= t0 <= 2^63 + 2^17 -> 0 <= t1 <= 2^63 + 2^17 -> 0 <= t2 <= 2^63 + 2^17 ->
  0 <= t3 <= 2^63 + 2^17 -> 0 <= t4 <= 2^63 + 2^17 -> 0 <= t5 <= 2^63 + 2^17 ->
  0 <= t6 <= 2^63 + 2^17 -> 0 <= t7 <= 2^63 + 2^17 -> 0 <= t8 < 2^58 ->
  exists r0 r1 r2 r3 r4 r5 r6 r7 r8,
    carry_pass x t0 t1 t2 t3 t4 t5 t6 t7 t8 = [r0; r1; r2; r3; r4; r5; r6; r7; r8] /\
    0 <= r0 < 2^58 /\ 0 <= r1 < 2^58 /\ 0 <= r2 < 2^58 /\ 0 <= r3 < 2^58 /\ 0 <= r4 < 2^58 /\
    0 <= r5 < 2^58 /\ 0 <= r6 < 2^58 /\ 0 <= r7 < 2^58 /\ t8 <= r8 <= t8 + 32 /\
    feval [r0; r1; r2; r3; r4; r5; r6; r7; r8] =
    feval [t0; t1; t2; t3; t4; t5; t6; t7; t8] + x.
Proof.
  intros x t0 t1 t2 t3 t4 t5 t6 t7 t8 Hx H0 H1 H2 H3 H4 H5 H6 H7 H8.
  unfold carry_pass. cbv zeta.
  destruct (carry_step t0 x H0 Hx) as (R0 & C0 & E0).
  remember (Z.shiftr (u64_add t0 x) 58) as c0 eqn:Ec0.
  remember (Z.land (u64_add t0 x) N58) as r0 eqn:Er0. clear Ec0 Er0.
  destruct (carry_step t1 c0 H1 C0) as (R1 & C1 & E1).
  remember (Z.shiftr (u64_add t1 c0) 58) as c1 eqn:Ec1.
  remember (Z.land (u64_add t1 c0) N58) as r1 eqn:Er1. clear Ec1 Er1.
  destruct (carry_step t2 c1 H2 C1) as (R2 & C2 & E2).
  remember (Z.shiftr (u64_add t2 c1) 58) as c2 eqn:Ec2.
  remember (Z.land (u64_add t2 c1) N58) as r2 eqn:Er2. clear Ec2 Er2.
  destruct (carry_step t3 c2 H3 C2) as (R3 & C3 & E3).
  remember (Z.shiftr (u64_add t3 c2) 58) as c3 eqn:Ec3.
  remember (Z.land (u64_add t3 c2) N58) as r3 eqn:Er3. clear Ec3 Er3.
  destruct (carry_step t4 c3 H4 C3) as (R4 & C4 & E4).
  remember (Z.shiftr (u64_add t4 c3) 58) as c4 eqn:Ec4.
  remember (Z.land (u64_add t4 c3) N58) as r4 eqn:Er4. clear Ec4 Er4.
  destruct (carry_step t5 c4 H5 C4) as (R5 & C5 & E5).
  remember (Z.shiftr (u64_add t5 c4) 58) as c5 eqn:Ec5.
  remember (Z.land (u64_add t5 c4) N58) as r5 eqn:Er5. clear Ec5 Er5.
  destruct (carry_step t6 c5 H6 C5) as (R6 & C6 & E6).
  remember (Z.shiftr (u64_add t6 c5) 58) as c6 eqn:Ec6.
  remember (Z.land (u64_add t6 c5) N58) as r6 eqn:Er6. clear Ec6 Er6.
  destruct (carry_step t7 c6 H7 C6) as (R7 & C7 & E7).
  remember (Z.shiftr (u64_add t7 c6) 58) as c7 eqn:Ec7.
  remember (Z.land (u64_add t7 c6) N58) as r7 eqn:Er7. clear Ec7 Er7.
  rewrite (u64_add_small t8 c7) by lia.
  exists r0, r1, r2, r3, r4, r5, r6, r7, (t8 + c7).
  split; [reflexivity|]. unfold feval. lia.
Qed.

(** Limbs below 2^58 with [x = 0] stay as they are. *)
Lemma carry_pass_id : forall t0 t1 t2 t3 t4 t5 t6 t7 t8,
  0 <= t0 < 2^58 -> 0 <= t1 < 2^58 -> 0 <= t2 < 2^58 -> 0 <= t3 < 2^58 -> 0 <= t4 < 2^58 ->
  0 <= t5 < 2^58 -> 0 <= t6 < 2^58 -> 0 <= t7 < 2^58 -> 0 <= t8 < 2^64 ->
  carry_pass 0 t0 t1 t2 t3 t4 t5 t6 t7 t8 = [t0; t1; t2; t3; t4; t5; t6; t7; t8].
Proof.
  intros t0 t1 t2 t3 t4 t5 t6 t7 t8 H0 H1 H2 H3 H4 H5 H6 H7 H8.
  unfold carry_pass. cbv zeta.
  destruct (carry_step_id t0 H0) as [-> ->]. destruct (carry_step_id t1 H1) as [-> ->].
  destruct (carry_step_id t2 H2) as [-> ->]. destruct (carry_step_id t3 H3) as [-> ->].
  destruct (carry_step_id t4 H4) as [-> ->]. destruct (carry_step_id t5 H5) as [-> ->].
  destruct (carry_step_id t6 H6) as [-> ->]. destruct (carry_step_id t7 H7) as [-> ->].
  rewrite u64_add_small by lia. rewrite Z.add_0_r. reflexivity.
Qed.

(** ** secp521r1_fe_impl_normalize_weak *)

(** The limbs that the first pass leaves: [weak_limbs r0 .. r8]. Their value is below 2p. *)
Definition weak_limbs (r0 r1 r2 r3 r4 r5 r6 r7 r8 : Z) : Prop :=
  0 <= r0 < 2^58 /\ 0 <= r1 < 2^58 /\ 0 <= r2 < 2^58 /\ 0 <= r3 < 2^58 /\ 0 <= r4 < 2^58 /\
  0 <= r5 < 2^58 /\ 0 <= r6 < 2^58 /\ 0 <= r7 < 2^58 /\ 0 <= r8 <= 2^57 + 31.

Lemma weak_limbs_mag : forall r0 r1 r2 r3 r4 r5 r6 r7 r8,
  weak_limbs r0 r1 r2 r3 r4 r5 r6 r7 r8 -> fe_mag 1 [r0; r1; r2; r3; r4; r5; r6; r7; r8].
Proof.
  unfold weak_limbs. intros. apply fe_mag_intro; unfold limb_bound, limb8_bound; lia.
Qed.

Lemma weak_model_spec : forall m a0 a1 a2 a3 a4 a5 a6 a7 a8,
  fe_mag m [a0; a1; a2; a3; a4; a5; a6; a7; a8] ->
  exists r0 r1 r2 r3 r4 r5 r6 r7 r8,
    weak_model a0 a1 a2 a3 a4 a5 a6 a7 a8 = [r0; r1; r2; r3; r4; r5; r6; r7; r8] /\
    weak_limbs r0 r1 r2 r3 r4 r5 r6 r7 r8 /\
    feval [r0; r1; r2; r3; r4; r5; r6; r7; r8] == feval [a0; a1; a2; a3; a4; a5; a6; a7; a8] /\
    (fe_norm [a0; a1; a2; a3; a4; a5; a6; a7; a8] ->
     [r0; r1; r2; r3; r4; r5; r6; r7; r8] = [a0; a1; a2; a3; a4; a5; a6; a7; a8]).
Proof.
  intros m a0 a1 a2 a3 a4 a5 a6 a7 a8 Hmag. apply fe_mag_inv in Hmag.
  unfold limb_bound, limb8_bound in Hmag.
  unfold weak_model, N57. rewrite land_M57, shiftr_div by lia.
  pose proof (Z.div_mod a8 (2^57) ltac:(lia)) as Hdm.
  pose proof (Z.mod_pos_bound a8 (2^57) ltac:(lia)) as Hmod.
  destruct (carry_pass_spec (a8 / 2^57) a0 a1 a2 a3 a4 a5 a6 a7 (a8 mod 2^57))
    as (r0 & r1 & r2 & r3 & r4 & r5 & r6 & r7 & r8 & E & R0 & R1 & R2 & R3 & R4 & R5 & R6 & R7
        & R8 & Hval); try lia.
  exists r0, r1, r2, r3, r4, r5, r6, r7, r8.
  split; [exact E|]. split; [unfold weak_limbs; lia|]. split.
  - apply (feq_intro _ _ (- (a8 / 2^57))). rewrite Hval. unfold feval, p521. lia.
  - intro Hn. apply fe_norm_inv in Hn. rewrite <- E.
    replace (a8 / 2^57) with 0 by (symmetry; apply Z.div_small; lia).
    rewrite (Z.mod_small a8) by lia. apply carry_pass_id; lia.
Qed.

(** What secp521r1_fe_impl_normalize_weak leaves: magnitude 1, the same value modulo p, and
    normalized limbs unchanged. *)
Lemma normalize_weak_correct : forall m (n : bool) x l,
  fe_mag m l -> (n = true -> fe_norm l) -> feval l == x ->
  exists a0 a1 a2 a3 a4 a5 a6 a7 a8 r0 r1 r2 r3 r4 r5 r6 r7 r8,
    l = [a0; a1; a2; a3; a4; a5; a6; a7; a8] /\
    weak_model a0 a1 a2 a3 a4 a5 a6 a7 a8 = [r0; r1; r2; r3; r4; r5; r6; r7; r8] /\
    fe_mag 1 [r0; r1; r2; r3; r4; r5; r6; r7; r8] /\
    (n = true -> fe_norm [r0; r1; r2; r3; r4; r5; r6; r7; r8]) /\
    feval [r0; r1; r2; r3; r4; r5; r6; r7; r8] == x.
Proof.
  intros m n x l Hmag Hn Hx.
  assert (Hl := Hmag). destruct Hl as (_ & a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & -> & _).
  destruct (weak_model_spec _ _ _ _ _ _ _ _ _ _ Hmag)
    as (r0 & r1 & r2 & r3 & r4 & r5 & r6 & r7 & r8 & E & Hr & Hval & Hid).
  exists a0, a1, a2, a3, a4, a5, a6, a7, a8, r0, r1, r2, r3, r4, r5, r6, r7, r8.
  split; [reflexivity|]. split; [exact E|]. split; [apply weak_limbs_mag; assumption|]. split.
  - intro Hn'. specialize (Hn Hn'). rewrite (Hid Hn). assumption.
  - rewrite Hval. assumption.
Qed.

(** ** Bits *)

Lemma testbit_high : forall x k i, 0 <= x < 2^k -> k <= i -> Z.testbit x i = false.
Proof.
  intros x k i Hx Hi. destruct (Z.eq_dec x 0) as [->|]; [apply Z.bits_0|].
  apply Z.bits_above_log2; [lia|]. apply Z.lt_le_trans with k; [|assumption].
  apply Z.log2_lt_pow2; lia.
Qed.

Lemma lt_pow2_of_bits : forall x k, 0 <= k -> 0 <= x ->
  (forall i, k <= i -> Z.testbit x i = false) -> x < 2^k.
Proof.
  intros x k Hk Hx H.
  replace x with (x mod 2^k); [apply Z.mod_pos_bound; apply Z.pow_pos_nonneg; lia|].
  apply Z.bits_inj'. intros i Hi. destruct (Z.lt_ge_cases i k).
  - apply Z.mod_pow2_bits_low; lia.
  - rewrite Z.mod_pow2_bits_high by lia. symmetry; apply H; lia.
Qed.

Lemma land_bound : forall a b k, 0 <= k -> 0 <= a < 2^k -> 0 <= b -> 0 <= Z.land a b < 2^k.
Proof.
  intros a b k Hk Ha Hb. split; [apply Z.land_nonneg; lia|].
  apply lt_pow2_of_bits; [assumption | apply Z.land_nonneg; lia|].
  intros i Hi. rewrite Z.land_spec, (testbit_high a k i) by assumption. reflexivity.
Qed.

Lemma lor_bound : forall a b k, 0 <= k -> 0 <= a < 2^k -> 0 <= b < 2^k -> 0 <= Z.lor a b < 2^k.
Proof.
  intros a b k Hk Ha Hb. split; [apply Z.lor_nonneg; lia|].
  apply lt_pow2_of_bits; [assumption | apply Z.lor_nonneg; lia|].
  intros i Hi. rewrite Z.lor_spec, (testbit_high a k i), (testbit_high b k i) by assumption.
  reflexivity.
Qed.

Lemma lxor_bound : forall a b k, 0 <= k -> 0 <= a < 2^k -> 0 <= b < 2^k ->
  0 <= Z.lxor a b < 2^k.
Proof.
  intros a b k Hk Ha Hb. assert (0 <= Z.lxor a b) by (apply Z.lxor_nonneg; lia).
  split; [assumption|]. apply lt_pow2_of_bits; [assumption..|].
  intros i Hi. rewrite Z.lxor_spec, (testbit_high a k i), (testbit_high b k i) by assumption.
  reflexivity.
Qed.

(** The [k] low bits of [x] are all 1. *)
Definition allones (k x : Z) : Prop := forall i, 0 <= i < k -> Z.testbit x i = true.

Lemma allones_land : forall k a b, allones k (Z.land a b) -> allones k a /\ allones k b.
Proof.
  unfold allones; intros k a b H.
  split; intros i Hi; specialize (H i Hi); rewrite Z.land_spec in H;
    apply andb_true_iff in H; tauto.
Qed.

Lemma allones_eq : forall k x, 0 <= k -> 0 <= x < 2^k -> allones k x -> x = 2^k - 1.
Proof.
  intros k x Hk Hx H. replace (2^k - 1) with (Z.ones k) by (rewrite Z.ones_equiv; lia).
  apply Z.bits_inj'. intros i Hi. destruct (Z.lt_ge_cases i k).
  - rewrite Z.ones_spec_low by lia. apply H; lia.
  - rewrite Z.ones_spec_high by lia. apply testbit_high with k; assumption.
Qed.

Lemma allones_N58 : allones 58 N58.
Proof. intros i Hi. change N58 with (Z.ones 58). apply Z.ones_spec_low; assumption. Qed.

Lemma allones_lxor_B57 : forall x, 0 <= x < 2^58 -> allones 58 (Z.lxor x B57) -> x = N57.
Proof.
  intros x Hx H. change N57 with (Z.ones 57). apply Z.bits_inj'. intros i Hi.
  destruct (Z.lt_ge_cases i 57).
  - rewrite Z.ones_spec_low by lia. specialize (H i ltac:(lia)).
    rewrite Z.lxor_spec in H. change B57 with (2^57) in H.
    rewrite Z.pow2_bits_eqb in H by lia.
    replace (57 =? i) with false in H by (symmetry; apply Z.eqb_neq; lia).
    rewrite xorb_false_r in H. exact H.
  - rewrite Z.ones_spec_high by lia. destruct (Z.eq_dec i 57) as [->|].
    + specialize (H 57 ltac:(lia)). rewrite Z.lxor_spec in H. change B57 with (2^57) in H.
      rewrite Z.pow2_bits_eqb in H by lia. change (57 =? 57) with true in H.
      destruct (Z.testbit x 57); [discriminate | reflexivity].
    + apply testbit_high with 58; lia.
Qed.

(** ** The tests of the limbs that the first pass leaves *)

(** [all] is 0x3FFFFFFFFFFFFFF exactly if the limbs 0..7 are. *)
Lemma all_model_spec : forall t0 t1 t2 t3 t4 t5 t6 t7,
  0 <= t0 < 2^58 -> 0 <= t1 < 2^58 -> 0 <= t2 < 2^58 -> 0 <= t3 < 2^58 -> 0 <= t4 < 2^58 ->
  0 <= t5 < 2^58 -> 0 <= t6 < 2^58 -> 0 <= t7 < 2^58 ->
  0 <= all_model t0 t1 t2 t3 t4 t5 t6 t7 < 2^58 /\
  (all_model t0 t1 t2 t3 t4 t5 t6 t7 = N58 <->
   t0 = N58 /\ t1 = N58 /\ t2 = N58 /\ t3 = N58 /\ t4 = N58 /\ t5 = N58 /\ t6 = N58 /\ t7 = N58).
Proof.
  intros t0 t1 t2 t3 t4 t5 t6 t7 H0 H1 H2 H3 H4 H5 H6 H7. split.
  - unfold all_model. repeat (apply land_bound; [lia| |lia]). unfold N58. lia.
  - split.
    + intro H. assert (A : allones 58 (all_model t0 t1 t2 t3 t4 t5 t6 t7))
        by (rewrite H; apply allones_N58).
      unfold all_model in A.
      apply allones_land in A; destruct A as [A A7]. apply allones_land in A; destruct A as [A A6].
      apply allones_land in A; destruct A as [A A5]. apply allones_land in A; destruct A as [A A4].
      apply allones_land in A; destruct A as [A A3]. apply allones_land in A; destruct A as [A A2].
      apply allones_land in A; destruct A as [A A1]. apply allones_land in A; destruct A as [A A0].
      change N58 with (2^58 - 1).
      repeat split; apply allones_eq; solve [assumption | lia].
    + intros (-> & -> & -> & -> & -> & -> & -> & ->). reflexivity.
Qed.

(** [z0] is 0 exactly if all limbs are. *)
Lemma z0_model_spec : forall t0 t1 t2 t3 t4 t5 t6 t7 t8,
  0 <= t0 < 2^58 -> 0 <= t1 < 2^58 -> 0 <= t2 < 2^58 -> 0 <= t3 < 2^58 -> 0 <= t4 < 2^58 ->
  0 <= t5 < 2^58 -> 0 <= t6 < 2^58 -> 0 <= t7 < 2^58 -> 0 <= t8 < 2^58 ->
  0 <= z0_model t0 t1 t2 t3 t4 t5 t6 t7 t8 < 2^58 /\
  (z0_model t0 t1 t2 t3 t4 t5 t6 t7 t8 = 0 <->
   t0 = 0 /\ t1 = 0 /\ t2 = 0 /\ t3 = 0 /\ t4 = 0 /\ t5 = 0 /\ t6 = 0 /\ t7 = 0 /\ t8 = 0).
Proof.
  intros t0 t1 t2 t3 t4 t5 t6 t7 t8 H0 H1 H2 H3 H4 H5 H6 H7 H8. unfold z0_model. split.
  - repeat (apply lor_bound; [lia| |lia]). lia.
  - rewrite !Z.lor_eq_0_iff. tauto.
Qed.

(** [z1] is 0x3FFFFFFFFFFFFFF exactly if the limbs are those of p. *)
Lemma z1_model_spec : forall t0 t1 t2 t3 t4 t5 t6 t7 t8,
  0 <= t0 < 2^58 -> 0 <= t1 < 2^58 -> 0 <= t2 < 2^58 -> 0 <= t3 < 2^58 -> 0 <= t4 < 2^58 ->
  0 <= t5 < 2^58 -> 0 <= t6 < 2^58 -> 0 <= t7 < 2^58 -> 0 <= t8 < 2^58 ->
  0 <= z1_model t0 t1 t2 t3 t4 t5 t6 t7 t8 < 2^58 /\
  (z1_model t0 t1 t2 t3 t4 t5 t6 t7 t8 = N58 <->
   t0 = N58 /\ t1 = N58 /\ t2 = N58 /\ t3 = N58 /\ t4 = N58 /\ t5 = N58 /\ t6 = N58 /\ t7 = N58
   /\ t8 = N57).
Proof.
  intros t0 t1 t2 t3 t4 t5 t6 t7 t8 H0 H1 H2 H3 H4 H5 H6 H7 H8. split.
  - unfold z1_model.
    assert (0 <= Z.lxor t8 B57) by (apply lxor_bound with (k := 58); unfold B57; lia).
    repeat (apply land_bound; [lia| |lia]). lia.
  - split.
    + intro H. assert (A : allones 58 (z1_model t0 t1 t2 t3 t4 t5 t6 t7 t8))
        by (rewrite H; apply allones_N58).
      unfold z1_model in A.
      apply allones_land in A; destruct A as [A A8]. apply allones_land in A; destruct A as [A A7].
      apply allones_land in A; destruct A as [A A6]. apply allones_land in A; destruct A as [A A5].
      apply allones_land in A; destruct A as [A A4]. apply allones_land in A; destruct A as [A A3].
      apply allones_land in A; destruct A as [A A2]. apply allones_land in A; destruct A as [A0 A1].
      apply allones_lxor_B57 in A8; [|assumption].
      change N58 with (2^58 - 1).
      repeat split; solve [assumption | apply allones_eq; solve [assumption | lia]].
    + intros (-> & -> & -> & -> & -> & -> & -> & -> & ->). reflexivity.
Qed.

(** The value is below 2p, so it is 0 modulo p exactly if the limbs are those of 0 or of p. *)
Lemma weak_limbs_zero : forall r0 r1 r2 r3 r4 r5 r6 r7 r8 x,
  weak_limbs r0 r1 r2 r3 r4 r5 r6 r7 r8 ->
  feval [r0; r1; r2; r3; r4; r5; r6; r7; r8] == x ->
  (x mod p521 = 0 <->
   (r0 = 0 /\ r1 = 0 /\ r2 = 0 /\ r3 = 0 /\ r4 = 0 /\ r5 = 0 /\ r6 = 0 /\ r7 = 0 /\ r8 = 0) \/
   (r0 = N58 /\ r1 = N58 /\ r2 = N58 /\ r3 = N58 /\ r4 = N58 /\ r5 = N58 /\ r6 = N58 /\
    r7 = N58 /\ r8 = N57)).
Proof.
  intros r0 r1 r2 r3 r4 r5 r6 r7 r8 x Hr Hx. unfold weak_limbs in Hr. unfold feq in Hx.
  rewrite <- Hx. clear Hx x. unfold N58, N57.
  remember (feval [r0; r1; r2; r3; r4; r5; r6; r7; r8]) as v eqn:Ev.
  assert (Hv : 0 <= v < 2 * p521) by (subst v; unfold feval, p521; lia).
  assert (Hz : v mod p521 = 0 <-> v = 0 \/ v = p521).
  { split.
    - intro H. pose proof (Z.div_mod v p521 ltac:(unfold p521; lia)) as Hd.
      rewrite H in Hd. unfold p521 in *. lia.
    - intros [->| ->]; [reflexivity | apply Z.mod_same; unfold p521; lia]. }
  rewrite Hz. subst v. unfold feval, p521.
  split; (intros [H | H]; [left | right]); lia.
Qed.

(** ** secp521r1_fe_impl_normalizes_to_zero and secp521r1_fe_impl_normalizes_to_zero_var *)

(** The result is whether the value is 0 modulo p. The last part is for the early return of the
    _var variant: if limb 0 is neither 0 nor 0x3FFFFFFFFFFFFFF, the value is not 0 modulo p. *)
Lemma normalizes_to_zero_correct : forall m x l,
  fe_mag m l -> feval l == x ->
  exists a0 a1 a2 a3 a4 a5 a6 a7 a8 r0 r1 r2 r3 r4 r5 r6 r7 r8,
    l = [a0; a1; a2; a3; a4; a5; a6; a7; a8] /\
    weak_model a0 a1 a2 a3 a4 a5 a6 a7 a8 = [r0; r1; r2; r3; r4; r5; r6; r7; r8] /\
    0 <= z0_model r0 r1 r2 r3 r4 r5 r6 r7 r8 < 2^64 /\
    0 <= z1_model r0 r1 r2 r3 r4 r5 r6 r7 r8 < 2^64 /\
    is_zero_model (z0_model r0 r1 r2 r3 r4 r5 r6 r7 r8) (z1_model r0 r1 r2 r3 r4 r5 r6 r7 r8) =
    (x mod p521 =? 0) /\
    0 <= r0 < 2^64 /\
    (r0 <> 0 -> r0 <> N58 -> (x mod p521 =? 0) = false).
Proof.
  intros m x l Hmag Hx.
  assert (Hl := Hmag). destruct Hl as (_ & a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & -> & _).
  destruct (weak_model_spec _ _ _ _ _ _ _ _ _ _ Hmag)
    as (r0 & r1 & r2 & r3 & r4 & r5 & r6 & r7 & r8 & E & Hr & Hval & _).
  exists a0, a1, a2, a3, a4, a5, a6, a7, a8, r0, r1, r2, r3, r4, r5, r6, r7, r8.
  split; [reflexivity|]. split; [exact E|].
  assert (Hz : feval [r0; r1; r2; r3; r4; r5; r6; r7; r8] == x) by (rewrite Hval; exact Hx).
  assert (Hr' := Hr). unfold weak_limbs in Hr'.
  destruct (z0_model_spec r0 r1 r2 r3 r4 r5 r6 r7 r8) as [B0 Z0]; try lia.
  destruct (z1_model_spec r0 r1 r2 r3 r4 r5 r6 r7 r8) as [B1 Z1]; try lia.
  split; [lia|]. split; [lia|]. split; [|split; [lia|]];
    pose proof (weak_limbs_zero _ _ _ _ _ _ _ _ _ _ Hr Hz) as Hzero.
  - apply eq_iff_eq_true. unfold is_zero_model.
    rewrite orb_true_iff, !Z.eqb_eq. tauto.
  - intros N0 N1. apply Z.eqb_neq. tauto.
Qed.

(** ** The second pass *)

(** [x] is 1 if the value is at least p, and 0 otherwise. *)
Lemma x_model_spec : forall r0 r1 r2 r3 r4 r5 r6 r7 r8,
  weak_limbs r0 r1 r2 r3 r4 r5 r6 r7 r8 ->
  (x_model r0 r1 r2 r3 r4 r5 r6 r7 r8 = 0 /\
   feval [r0; r1; r2; r3; r4; r5; r6; r7; r8] < p521) \/
  (x_model r0 r1 r2 r3 r4 r5 r6 r7 r8 = 1 /\
   p521 <= feval [r0; r1; r2; r3; r4; r5; r6; r7; r8]).
Proof.
  intros r0 r1 r2 r3 r4 r5 r6 r7 r8 Hr. unfold weak_limbs in Hr.
  destruct (all_model_spec r0 r1 r2 r3 r4 r5 r6 r7) as [_ Hall]; try lia.
  unfold x_model, is_p_model. rewrite shiftr_div by lia.
  destruct (Z.lt_ge_cases r8 (2^57)) as [Hlt | Hge].
  - rewrite Z.div_small by lia. rewrite Z.lor_0_l.
    destruct ((r8 =? N57) && (all_model r0 r1 r2 r3 r4 r5 r6 r7 =? N58)) eqn:Hb.
    + right. split; [reflexivity|].
      apply andb_true_iff in Hb. destruct Hb as [H8 Ha]. apply Z.eqb_eq in H8, Ha.
      apply Hall in Ha. unfold N58, N57 in *. unfold feval, p521. lia.
    + left. split; [reflexivity|].
      apply andb_false_iff in Hb. destruct Hb as [H8 | Ha].
      * apply Z.eqb_neq in H8. unfold N57 in H8. unfold feval, p521. lia.
      * apply Z.eqb_neq in Ha. rewrite Hall in Ha. unfold N58 in Ha. unfold feval, p521. lia.
  - replace (r8 / 2^57) with 1
      by (pose proof (Z.div_mod r8 (2^57) ltac:(lia));
          pose proof (Z.mod_pos_bound r8 (2^57) ltac:(lia)); lia).
    replace (r8 =? N57) with false by (symmetry; apply Z.eqb_neq; unfold N57; lia).
    right. split; [reflexivity|]. unfold feval, p521. lia.
Qed.

(** The second pass subtracts p if [x] is 1 and leaves the limbs as they are if [x] is 0; the
    result is normalized. *)
Lemma final_pass_spec : forall x r0 r1 r2 r3 r4 r5 r6 r7 r8,
  weak_limbs r0 r1 r2 r3 r4 r5 r6 r7 r8 ->
  (x = 0 /\ feval [r0; r1; r2; r3; r4; r5; r6; r7; r8] < p521) \/
  (x = 1 /\ p521 <= feval [r0; r1; r2; r3; r4; r5; r6; r7; r8]) ->
  exists s0 s1 s2 s3 s4 s5 s6 s7 s8,
    final_pass x r0 r1 r2 r3 r4 r5 r6 r7 r8 = [s0; s1; s2; s3; s4; s5; s6; s7; s8] /\
    fe_norm [s0; s1; s2; s3; s4; s5; s6; s7; s8] /\
    feval [s0; s1; s2; s3; s4; s5; s6; s7; s8] == feval [r0; r1; r2; r3; r4; r5; r6; r7; r8] /\
    (x = 0 -> [r0; r1; r2; r3; r4; r5; r6; r7; r8] = [s0; s1; s2; s3; s4; s5; s6; s7; s8]).
Proof.
  intros x r0 r1 r2 r3 r4 r5 r6 r7 r8 Hr Hx. unfold weak_limbs in Hr.
  destruct Hx as [[-> Hlt] | [-> Hge]].
  - assert (r8 < 2^57) by (unfold feval, p521 in Hlt; lia).
    exists r0, r1, r2, r3, r4, r5, r6, r7, r8.
    unfold final_pass. rewrite carry_pass_id by lia.
    unfold N57. rewrite land_M57, Z.mod_small by lia.
    split; [reflexivity|]. split; [apply fe_norm_intro; solve [lia | exact Hlt]|].
    split; reflexivity.
  - destruct (carry_pass_spec 1 r0 r1 r2 r3 r4 r5 r6 r7 r8)
      as (s0 & s1 & s2 & s3 & s4 & s5 & s6 & s7 & s8 & E & S0 & S1 & S2 & S3 & S4 & S5 & S6 & S7
          & S8 & Hval); try lia.
    exists s0, s1, s2, s3, s4, s5, s6, s7, (Z.land s8 N57).
    unfold final_pass. rewrite E. split; [reflexivity|].
    unfold N57. rewrite land_M57.
    assert (2^57 <= s8) by (unfold feval, p521 in *; lia).
    replace (s8 mod 2^57) with (s8 - 2^57)
      by (pose proof (Z.div_mod s8 (2^57) ltac:(lia));
          pose proof (Z.mod_pos_bound s8 (2^57) ltac:(lia)); lia).
    split; [|split].
    + apply fe_norm_intro; try lia. unfold feval, p521 in *. lia.
    + apply (feq_intro _ _ (-1)). unfold feval, p521 in *. lia.
    + intro; discriminate.
Qed.

(** ** secp521r1_fe_impl_normalize_var *)

(** The limbs [f0..f8] of the result are those of the first pass if [x] is 0, and those of the
    second pass with [x = 1] otherwise. *)
Lemma normalize_var_correct : forall m x l,
  fe_mag m l -> feval l == x ->
  exists a0 a1 a2 a3 a4 a5 a6 a7 a8 r0 r1 r2 r3 r4 r5 r6 r7 r8 f0 f1 f2 f3 f4 f5 f6 f7 f8,
    l = [a0; a1; a2; a3; a4; a5; a6; a7; a8] /\
    weak_model a0 a1 a2 a3 a4 a5 a6 a7 a8 = [r0; r1; r2; r3; r4; r5; r6; r7; r8] /\
    0 <= r8 < 2^64 /\ 0 <= all_model r0 r1 r2 r3 r4 r5 r6 r7 < 2^64 /\
    0 <= x_model r0 r1 r2 r3 r4 r5 r6 r7 r8 < 2^64 /\
    (x_model r0 r1 r2 r3 r4 r5 r6 r7 r8 = 0 ->
     [r0; r1; r2; r3; r4; r5; r6; r7; r8] = [f0; f1; f2; f3; f4; f5; f6; f7; f8]) /\
    (x_model r0 r1 r2 r3 r4 r5 r6 r7 r8 <> 0 ->
     final_pass 1 r0 r1 r2 r3 r4 r5 r6 r7 r8 = [f0; f1; f2; f3; f4; f5; f6; f7; f8]) /\
    fe_norm [f0; f1; f2; f3; f4; f5; f6; f7; f8] /\
    feval [f0; f1; f2; f3; f4; f5; f6; f7; f8] == x.
Proof.
  intros m x l Hmag Hx.
  assert (Hl := Hmag). destruct Hl as (_ & a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & -> & _).
  destruct (weak_model_spec _ _ _ _ _ _ _ _ _ _ Hmag)
    as (r0 & r1 & r2 & r3 & r4 & r5 & r6 & r7 & r8 & E & Hr & Hval & _).
  pose proof (x_model_spec _ _ _ _ _ _ _ _ _ Hr) as Hxm.
  destruct (final_pass_spec _ _ _ _ _ _ _ _ _ _ Hr Hxm)
    as (f0 & f1 & f2 & f3 & f4 & f5 & f6 & f7 & f8 & Ef & Hnorm & Hfval & Hid).
  exists a0, a1, a2, a3, a4, a5, a6, a7, a8, r0, r1, r2, r3, r4, r5, r6, r7, r8,
         f0, f1, f2, f3, f4, f5, f6, f7, f8.
  unfold weak_limbs in Hr.
  destruct (all_model_spec r0 r1 r2 r3 r4 r5 r6 r7) as [Ball _]; try lia.
  split; [reflexivity|]. split; [exact E|]. split; [lia|]. split; [lia|]. split; [lia|].
  split; [exact Hid|]. split; [|split; [exact Hnorm|]].
  - intro Hnz. replace 1 with (x_model r0 r1 r2 r3 r4 r5 r6 r7 r8) by lia. exact Ef.
  - rewrite Hfval, Hval. exact Hx.
Qed.

(** ** secp521r1_fe_impl_normalize *)

Lemma normalize_correct : forall m x l,
  fe_mag m l -> feval l == x ->
  exists a0 a1 a2 a3 a4 a5 a6 a7 a8 r0 r1 r2 r3 r4 r5 r6 r7 r8 f0 f1 f2 f3 f4 f5 f6 f7 f8,
    l = [a0; a1; a2; a3; a4; a5; a6; a7; a8] /\
    weak_model a0 a1 a2 a3 a4 a5 a6 a7 a8 = [r0; r1; r2; r3; r4; r5; r6; r7; r8] /\
    Forall (fun a => 0 <= a < 2^64) [r0; r1; r2; r3; r4; r5; r6; r7; r8] /\
    0 <= all_model r0 r1 r2 r3 r4 r5 r6 r7 < 2^64 /\
    final_pass (x_model r0 r1 r2 r3 r4 r5 r6 r7 r8) r0 r1 r2 r3 r4 r5 r6 r7 r8 =
    [f0; f1; f2; f3; f4; f5; f6; f7; f8] /\
    fe_norm [f0; f1; f2; f3; f4; f5; f6; f7; f8] /\
    feval [f0; f1; f2; f3; f4; f5; f6; f7; f8] == x.
Proof.
  intros m x l Hmag Hx.
  assert (Hl := Hmag). destruct Hl as (_ & a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & -> & _).
  destruct (weak_model_spec _ _ _ _ _ _ _ _ _ _ Hmag)
    as (r0 & r1 & r2 & r3 & r4 & r5 & r6 & r7 & r8 & E & Hr & Hval & _).
  pose proof (x_model_spec _ _ _ _ _ _ _ _ _ Hr) as Hxm.
  destruct (final_pass_spec _ _ _ _ _ _ _ _ _ _ Hr Hxm)
    as (f0 & f1 & f2 & f3 & f4 & f5 & f6 & f7 & f8 & Ef & Hnorm & Hfval & _).
  exists a0, a1, a2, a3, a4, a5, a6, a7, a8, r0, r1, r2, r3, r4, r5, r6, r7, r8,
         f0, f1, f2, f3, f4, f5, f6, f7, f8.
  unfold weak_limbs in Hr.
  destruct (all_model_spec r0 r1 r2 r3 r4 r5 r6 r7) as [Ball _]; try lia.
  split; [reflexivity|]. split; [exact E|].
  split; [repeat (apply Forall_cons; [lia|]); apply Forall_nil|]. split; [lia|].
  split; [exact Ef|]. split; [exact Hnorm|].
  rewrite Hfval, Hval. exact Hx.
Qed.

(** ** The loops of secp521r1_fe_impl_normalize *)

Lemma loop_step_length : forall i l, length (loop_step i l) = length l.
Proof.
  induction i as [|i IH]; intros [|a [|b l]]; try reflexivity.
  cbn [loop_step length]. rewrite (IH (b :: l)). reflexivity.
Qed.

Lemma loop_step_range : forall i l,
  Forall (fun a => 0 <= a < 2^64) l -> Forall (fun a => 0 <= a < 2^64) (loop_step i l).
Proof.
  induction i as [|i IH]; intros [|a [|b l]] H; try exact H.
  - cbn [loop_step]. inversion H as [|? ? Ha H']; subst. inversion H' as [|? ? Hb H'']; subst.
    constructor; [apply (land_bound a N58 64); unfold N58; lia|].
    constructor; [apply u64_add_range | assumption].
  - cbn [loop_step]. inversion H; subst. constructor; [assumption|]. apply IH; assumption.
Qed.

Lemma loop_state_Zlength : forall n l, Zlength (loop_state n l) = Zlength l.
Proof.
  intros. rewrite !Zlength_correct. f_equal.
  induction n; [reflexivity|]. cbn [loop_state]. rewrite loop_step_length. assumption.
Qed.

Lemma loop_state_range : forall n l,
  Forall (fun a => 0 <= a < 2^64) l -> Forall (fun a => 0 <= a < 2^64) (loop_state n l).
Proof.
  induction n; intros l H; [exact H|]. cbn [loop_state]. apply loop_step_range, IHn, H.
Qed.

Lemma loop_state_succ : forall i l, 0 <= i ->
  loop_state (Z.to_nat (i + 1)) l = loop_step (Z.to_nat i) (loop_state (Z.to_nat i) l).
Proof.
  intros. rewrite Z2Nat.inj_add by lia. change (Z.to_nat 1) with 1%nat. rewrite Nat.add_1_r.
  reflexivity.
Qed.

Lemma loop_all_succ : forall i l, 0 <= i ->
  loop_all (Z.to_nat (i + 1)) l =
  Z.land (loop_all (Z.to_nat i) l)
         (nth (Z.to_nat i) (loop_step (Z.to_nat i) (loop_state (Z.to_nat i) l)) 0).
Proof.
  intros. rewrite Z2Nat.inj_add by lia. change (Z.to_nat 1) with 1%nat. rewrite Nat.add_1_r.
  reflexivity.
Qed.

(** After [t[0] += x], the 8 iterations are the carry pass. *)
Lemma loop_state_carry_pass : forall x t0 t1 t2 t3 t4 t5 t6 t7 t8,
  loop_state 8 [u64_add t0 x; t1; t2; t3; t4; t5; t6; t7; t8] =
  carry_pass x t0 t1 t2 t3 t4 t5 t6 t7 t8.
Proof. reflexivity. Qed.

Lemma loop_all_model : forall x t0 t1 t2 t3 t4 t5 t6 t7 t8 r0 r1 r2 r3 r4 r5 r6 r7 r8,
  carry_pass x t0 t1 t2 t3 t4 t5 t6 t7 t8 = [r0; r1; r2; r3; r4; r5; r6; r7; r8] ->
  loop_all 8 [u64_add t0 x; t1; t2; t3; t4; t5; t6; t7; t8] =
  all_model r0 r1 r2 r3 r4 r5 r6 r7.
Proof.
  intros until r8. unfold carry_pass; cbv zeta. intro H.
  injection H as <- <- <- <- <- <- <- <- <-. reflexivity.
Qed.

(** The second loop leaves the limbs of the second pass, limb 8 before its mask. *)
Lemma loop_state_final_pass : forall x r0 r1 r2 r3 r4 r5 r6 r7 r8 f0 f1 f2 f3 f4 f5 f6 f7 f8,
  final_pass x r0 r1 r2 r3 r4 r5 r6 r7 r8 = [f0; f1; f2; f3; f4; f5; f6; f7; f8] ->
  exists c8,
    loop_state 8 [u64_add r0 x; r1; r2; r3; r4; r5; r6; r7; r8] =
    [f0; f1; f2; f3; f4; f5; f6; f7; c8] /\
    0 <= c8 < 2^64 /\ Z.land c8 N57 = f8.
Proof.
  intros until f8. unfold final_pass, carry_pass; cbv beta iota zeta. intro H.
  injection H as <- <- <- <- <- <- <- <- <-.
  eexists. split; [reflexivity|]. split; [apply u64_add_range | reflexivity].
Qed.
