(** secp521r1_fe_to_storage, secp521r1_fe_from_storage and secp521r1_fe_storage_cmov on limbs and
    words. *)
From Stdlib Require Import ZArith List Lia.
Require Import fv521.Word fv521.Fe fv521.word_lemmas.
Import ListNotations.
Local Open Scope Z_scope.

(** [x | (y << k)], reduced to [n] bits, when [x] has at most [k] bits. *)
Lemma lor_shl_mod : forall x y k n, 0 <= k <= n -> 0 <= x < 2^k -> 0 <= y ->
  (Z.lor x (Z.shiftl y k)) mod 2^n = x + (y mod 2^(n-k)) * 2^k.
Proof.
  intros x y k n Hk Hx Hy.
  rewrite shiftl_mul by lia. rewrite lor_add_disjoint by lia.
  assert (E : 2^n = 2^(n-k) * 2^k) by (rewrite <- Z.pow_add_r by lia; f_equal; lia).
  assert (0 < 2^(n-k)) by (apply Z.pow_pos_nonneg; lia).
  assert (0 < 2^k) by (apply Z.pow_pos_nonneg; lia).
  pose proof (Z.div_mod y (2^(n-k)) ltac:(lia)).
  pose proof (Z.mod_pos_bound y (2^(n-k)) ltac:(lia)).
  rewrite E.
  replace (x + y * 2^k) with (x + (y mod 2^(n-k)) * 2^k + (y / 2^(n-k)) * (2^(n-k) * 2^k)) by nia.
  rewrite Z.mod_add by nia. apply Z.mod_small. nia.
Qed.

(** The same with the constants of the code: [x] below [2^k], [n] and [k] literals. *)
Lemma lor_shl_mod' : forall x y k n m, 0 <= k <= n -> m = n - k -> 0 <= x < 2^k -> 0 <= y ->
  (Z.lor x (Z.shiftl y k)) mod 2^n = x + (y mod 2^m) * 2^k.
Proof. intros; subst m. apply lor_shl_mod; assumption. Qed.

Lemma div_pow2_range : forall x k n, 0 <= k <= n -> 0 <= x < 2^n -> 0 <= x / 2^k < 2^(n-k).
Proof.
  intros x k n Hk Hx.
  assert (E : 2^n = 2^(n-k) * 2^k) by (rewrite <- Z.pow_add_r by lia; f_equal; lia).
  assert (0 < 2^k) by (apply Z.pow_pos_nonneg; lia).
  split; [apply Z.div_pos; lia|]. apply Z.div_lt_upper_bound; lia.
Qed.

(** A normalized element: all limbs but the last are below 2^58, the last one below 2^57. *)
Lemma fe_norm_limbs : forall l, fe_norm l ->
  exists a0 a1 a2 a3 a4 a5 a6 a7 a8, l = [a0; a1; a2; a3; a4; a5; a6; a7; a8] /\
    0 <= a0 < 2^58 /\ 0 <= a1 < 2^58 /\ 0 <= a2 < 2^58 /\ 0 <= a3 < 2^58 /\ 0 <= a4 < 2^58 /\
    0 <= a5 < 2^58 /\ 0 <= a6 < 2^58 /\ 0 <= a7 < 2^58 /\ 0 <= a8 < 2^57.
Proof.
  intros l (a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & -> & H).
  exists a0, a1, a2, a3, a4, a5, a6, a7, a8. split; [reflexivity|].
  unfold feval, p521 in H. lia.
Qed.

(** Quotient and remainder of [a] by [2^k], as fresh variables with their defining equation. *)
Ltac divmod_pow2 a k :=
  let q := fresh "q" in let r := fresh "r" in let Hq := fresh "Hq" in let Hr := fresh "Hr" in
  pose proof (Z.div_mod a (2^k) ltac:(lia)) as Hq;
  pose proof (Z.mod_pos_bound a (2^k) ltac:(lia)) as Hr;
  set (q := a / 2^k) in *; set (r := a mod 2^k) in *;
  clearbody q r.

(** The words that secp521r1_fe_impl_to_storage computes, as the symbolic execution leaves
    them, are below 2^64 after reduction and have the value of the limbs. *)
Lemma to_storage_words : forall l, fe_norm l ->
  exists a0 a1 a2 a3 a4 a5 a6 a7 a8 w0 w1 w2 w3 w4 w5 w6 w7 w8,
    l = [a0; a1; a2; a3; a4; a5; a6; a7; a8] /\
    w0 = (Z.lor a0 (Z.shiftl a1 58)) mod 2^64 /\
    w1 = (Z.lor (Z.shiftr a1 6) (Z.shiftl a2 52)) mod 2^64 /\
    w2 = (Z.lor (Z.shiftr a2 12) (Z.shiftl a3 46)) mod 2^64 /\
    w3 = (Z.lor (Z.shiftr a3 18) (Z.shiftl a4 40)) mod 2^64 /\
    w4 = (Z.lor (Z.shiftr a4 24) (Z.shiftl a5 34)) mod 2^64 /\
    w5 = (Z.lor (Z.shiftr a5 30) (Z.shiftl a6 28)) mod 2^64 /\
    w6 = (Z.lor (Z.shiftr a6 36) (Z.shiftl a7 22)) mod 2^64 /\
    w7 = (Z.lor (Z.shiftr a7 42) (Z.shiftl a8 16)) mod 2^64 /\
    w8 = (Z.shiftr a8 48) mod 2^64 /\
    Forall (fun w => 0 <= w < 2^64) [w0; w1; w2; w3; w4; w5; w6; w7; w8] /\
    storage_val [w0; w1; w2; w3; w4; w5; w6; w7; w8] = feval l.
Proof.
  intros l Hl.
  destruct (fe_norm_limbs l Hl) as (a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & -> & H).
  exists a0, a1, a2, a3, a4, a5, a6, a7, a8. do 9 eexists.
  split; [reflexivity|]. do 9 (split; [reflexivity|]).
  rewrite !shiftr_div by lia.
  pose proof (div_pow2_range a1 6 58 ltac:(lia) ltac:(lia)).
  pose proof (div_pow2_range a2 12 58 ltac:(lia) ltac:(lia)).
  pose proof (div_pow2_range a3 18 58 ltac:(lia) ltac:(lia)).
  pose proof (div_pow2_range a4 24 58 ltac:(lia) ltac:(lia)).
  pose proof (div_pow2_range a5 30 58 ltac:(lia) ltac:(lia)).
  pose proof (div_pow2_range a6 36 58 ltac:(lia) ltac:(lia)).
  pose proof (div_pow2_range a7 42 58 ltac:(lia) ltac:(lia)).
  pose proof (div_pow2_range a8 48 57 ltac:(lia) ltac:(lia)).
  rewrite (lor_shl_mod' a0 a1 58 64 6), (lor_shl_mod' (a1 / 2^6) a2 52 64 12),
    (lor_shl_mod' (a2 / 2^12) a3 46 64 18), (lor_shl_mod' (a3 / 2^18) a4 40 64 24),
    (lor_shl_mod' (a4 / 2^24) a5 34 64 30), (lor_shl_mod' (a5 / 2^30) a6 28 64 36),
    (lor_shl_mod' (a6 / 2^36) a7 22 64 42), (lor_shl_mod' (a7 / 2^42) a8 16 64 48)
    by lia.
  rewrite (Z.mod_small (a8 / 2^48)) by lia.
  divmod_pow2 a1 6. divmod_pow2 a2 12. divmod_pow2 a3 18. divmod_pow2 a4 24.
  divmod_pow2 a5 30. divmod_pow2 a6 36. divmod_pow2 a7 42. divmod_pow2 a8 48.
  split.
  - repeat (apply Forall_cons; [lia|]). apply Forall_nil.
  - unfold storage_val, feval. lia.
Qed.

(** The limbs that secp521r1_fe_impl_from_storage computes, as the symbolic execution leaves
    them, are normalized and have the value of the words, if that is below p. *)
Lemma from_storage_limbs : forall w0 w1 w2 w3 w4 w5 w6 w7 w8,
  Forall (fun w => 0 <= w < 2^64) [w0; w1; w2; w3; w4; w5; w6; w7; w8] ->
  storage_val [w0; w1; w2; w3; w4; w5; w6; w7; w8] < p521 ->
  exists r0 r1 r2 r3 r4 r5 r6 r7 r8,
    r0 = Z.land w0 288230376151711743 /\
    r1 = Z.land (Z.lor (Z.shiftr w0 58) (Z.shiftl w1 6)) 288230376151711743 /\
    r2 = Z.land (Z.lor (Z.shiftr w1 52) (Z.shiftl w2 12)) 288230376151711743 /\
    r3 = Z.land (Z.lor (Z.shiftr w2 46) (Z.shiftl w3 18)) 288230376151711743 /\
    r4 = Z.land (Z.lor (Z.shiftr w3 40) (Z.shiftl w4 24)) 288230376151711743 /\
    r5 = Z.land (Z.lor (Z.shiftr w4 34) (Z.shiftl w5 30)) 288230376151711743 /\
    r6 = Z.land (Z.lor (Z.shiftr w5 28) (Z.shiftl w6 36)) 288230376151711743 /\
    r7 = Z.land (Z.lor (Z.shiftr w6 22) (Z.shiftl w7 42)) 288230376151711743 /\
    r8 = Z.land (Z.lor (Z.shiftr w7 16) (Z.shiftl w8 48)) 144115188075855871 /\
    fe_norm [r0; r1; r2; r3; r4; r5; r6; r7; r8] /\
    feval [r0; r1; r2; r3; r4; r5; r6; r7; r8]
    = storage_val [w0; w1; w2; w3; w4; w5; w6; w7; w8].
Proof.
  intros w0 w1 w2 w3 w4 w5 w6 w7 w8 Hw Hv.
  do 9 eexists. do 9 (split; [reflexivity|]).
  repeat match goal with
  | H : Forall _ (_ :: _) |- _ => apply Forall_cons_iff in H; destruct H as [? H]
  | H : Forall _ [] |- _ => clear H
  end.
  rewrite !land_M58, land_M57. rewrite !shiftr_div by lia.
  pose proof (div_pow2_range w0 58 64 ltac:(lia) ltac:(lia)).
  pose proof (div_pow2_range w1 52 64 ltac:(lia) ltac:(lia)).
  pose proof (div_pow2_range w2 46 64 ltac:(lia) ltac:(lia)).
  pose proof (div_pow2_range w3 40 64 ltac:(lia) ltac:(lia)).
  pose proof (div_pow2_range w4 34 64 ltac:(lia) ltac:(lia)).
  pose proof (div_pow2_range w5 28 64 ltac:(lia) ltac:(lia)).
  pose proof (div_pow2_range w6 22 64 ltac:(lia) ltac:(lia)).
  pose proof (div_pow2_range w7 16 64 ltac:(lia) ltac:(lia)).
  rewrite (lor_shl_mod' (w0 / 2^58) w1 6 58 52), (lor_shl_mod' (w1 / 2^52) w2 12 58 46),
    (lor_shl_mod' (w2 / 2^46) w3 18 58 40), (lor_shl_mod' (w3 / 2^40) w4 24 58 34),
    (lor_shl_mod' (w4 / 2^34) w5 30 58 28), (lor_shl_mod' (w5 / 2^28) w6 36 58 22),
    (lor_shl_mod' (w6 / 2^22) w7 42 58 16), (lor_shl_mod' (w7 / 2^16) w8 48 57 9)
    by lia.
  assert (Hw8 : 0 <= w8 < 2^9) by (unfold storage_val, p521 in Hv; lia).
  rewrite (Z.mod_small w8 (2^9)) by lia.
  divmod_pow2 w0 58. divmod_pow2 w1 52. divmod_pow2 w2 46. divmod_pow2 w3 40.
  divmod_pow2 w4 34. divmod_pow2 w5 28. divmod_pow2 w6 22. divmod_pow2 w7 16.
  assert (E : feval [r; q + r0 * 2^6; q0 + r1 * 2^12; q1 + r2 * 2^18; q2 + r3 * 2^24;
                     q3 + r4 * 2^30; q4 + r5 * 2^36; q5 + r6 * 2^42; q6 + w8 * 2^48]
              = storage_val [w0; w1; w2; w3; w4; w5; w6; w7; w8])
    by (unfold storage_val, feval; lia).
  split; [|exact E].
  do 9 eexists. split; [reflexivity|]. rewrite E. lia.
Qed.

(** The two cases of the conditional move: [(r & mask0) | (a & mask1)] with the masks 0 and
    all ones. *)
Lemma cmov_take : forall r a, Z.lor (Z.land r 0) (Z.land a (-1)) = a.
Proof. intros. rewrite Z.land_0_r, Z.land_m1_r. apply Z.lor_0_l. Qed.
Lemma cmov_keep : forall r a, Z.lor (Z.land r (-1)) (Z.land a 0) = r.
Proof. intros. rewrite Z.land_0_r, Z.land_m1_r. apply Z.lor_0_r. Qed.
