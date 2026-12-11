(** Pure theory for secp256k1_modinv64_divsteps_62_var (src/modinv64_impl.h): why the loop of
    that function, which performs several divsteps per iteration, computes [edivsteps 62].

    An iteration has two parts. The first counts the trailing zero bits of g (at most i, the
    number of divsteps that remain) and performs that many divsteps, which halve g
    ([top_to_mid]). The second, for an odd g, adds a multiple w of f to g that makes the low
    k bits of g zero, after exchanging (f, g) for (g, -f) if eta is negative
    ([mid_to_top_swap], [mid_to_top_noswap]): these are the additions of the next k divsteps
    ([edivsteps_noswap]), whose halvings are left to the first part of the next iteration. *)
From Stdlib Require Import ZArith Lia Bool List.
Require Import fv521.divstep.
Import ListNotations.
Local Open Scope Z_scope.

(** [lia] with the divisions and remainders by constants. *)
Ltac zlia := Z.to_euclidean_division_equations; lia.

(** * Powers of two and congruences *)

Lemma pow2_pos : forall k, 0 <= k -> 0 < 2^k.
Proof. intros. apply Z.pow_pos_nonneg; lia. Qed.

Lemma pow2_split : forall i k, 0 <= k <= i -> 2^i = 2^(i - k) * 2^k.
Proof. intros. rewrite <- Z.pow_add_r by lia. f_equal. lia. Qed.

Lemma mod_eq_diff : forall a b m, 0 < m -> a mod m = b mod m -> exists c, a = b + c * m.
Proof.
  intros a b m Hm H. exists (a / m - b / m).
  pose proof (Z.div_mod a m ltac:(lia)). pose proof (Z.div_mod b m ltac:(lia)). lia.
Qed.

Lemma mod_pow2_le : forall a b i k, 0 <= k <= i ->
  a mod 2^i = b mod 2^i -> a mod 2^k = b mod 2^k.
Proof.
  intros a b i k Hk H. destruct (mod_eq_diff a b (2^i) (pow2_pos i ltac:(lia)) H) as [c ->].
  rewrite (pow2_split i k Hk), Z.mul_assoc. apply Z_mod_plus_full.
Qed.

Lemma mod_pow2_div : forall a b i z, 0 <= z <= i -> a mod 2^i = b mod 2^i ->
  (a / 2^z) mod 2^(i - z) = (b / 2^z) mod 2^(i - z).
Proof.
  intros a b i z Hz H. destruct (mod_eq_diff a b (2^i) (pow2_pos i ltac:(lia)) H) as [c ->].
  rewrite (pow2_split i z Hz), Z.mul_assoc, Z.div_add by (pose proof (pow2_pos z); lia).
  apply Z_mod_plus_full.
Qed.

Lemma mod_pow2_odd : forall a b k, 1 <= k -> a mod 2^k = b mod 2^k -> Z.odd a = Z.odd b.
Proof.
  intros a b k Hk H. apply (mod_pow2_le a b k 1) in H; [|lia]. change (2^1) with 2 in H.
  rewrite !Zmod_odd in H. destruct (Z.odd a), (Z.odd b); (reflexivity || discriminate).
Qed.

Lemma mod_pow2_divide : forall a b i k, 0 <= k <= i ->
  a mod 2^i = b mod 2^i -> (2^k | a) -> (2^k | b).
Proof.
  intros a b i k Hk H Hd. apply (mod_pow2_le a b i k Hk) in H.
  pose proof (pow2_pos k ltac:(lia)).
  apply Z.mod_divide; [lia|]. rewrite <- H. apply Z.mod_divide; [lia|assumption].
Qed.

Lemma mod_lin : forall a b a' b' w m, a mod m = a' mod m -> b mod m = b' mod m ->
  (b + a * w) mod m = (b' + a' * w) mod m.
Proof.
  intros a b a' b' w m Ha Hb.
  rewrite Zplus_mod, (Zmult_mod a), Ha, Hb, <- Zmult_mod, <- Zplus_mod. reflexivity.
Qed.

(** A multiple of 2^k divided by a smaller power of two is even. *)
Lemma pow2_divide_odd : forall x z k, 0 <= z < k -> (2^k | x) -> Z.odd (x / 2^z) = false.
Proof.
  intros x z k Hz [c ->]. rewrite (pow2_split k z) by lia.
  replace (c * (2^(k - z) * 2^z)) with (c * 2^(k - z) * 2^z) by ring.
  rewrite Z.div_mul by (pose proof (pow2_pos z); lia).
  replace (k - z) with (Z.succ (k - z - 1)) by lia. rewrite Z.pow_succ_r by lia.
  replace (c * (2 * 2^(k - z - 1))) with (2 * (c * 2^(k - z - 1))) by ring.
  rewrite Z.odd_mul. reflexivity.
Qed.

Lemma odd_mod2 : forall a, Z.odd a = true <-> a mod 2 = 1.
Proof. intro a. rewrite Zmod_odd. destruct (Z.odd a); split; (reflexivity || discriminate). Qed.

(** A property of all integers below [n] that a computation confirms. *)
Lemma forall_below (P : Z -> bool) (n : nat) :
  forallb P (map Z.of_nat (seq 0 n)) = true -> forall x, 0 <= x < Z.of_nat n -> P x = true.
Proof.
  intros H x Hx. rewrite forallb_forall in H. apply H.
  replace x with (Z.of_nat (Z.to_nat x)) by lia. apply in_map, in_seq. lia.
Qed.

(** * The argument of the count of trailing zeros: [g | (UINT64_MAX << i)] *)

Lemma sentinel_mod : forall cg i, 0 <= i <= 64 -> Z.lor cg (2^64 - 2^i) mod 2^i = cg mod 2^i.
Proof.
  intros cg i Hi. rewrite <- !Z.land_ones by lia. rewrite Z.land_lor_distr_l.
  replace (Z.land (2^64 - 2^i) (Z.ones i)) with 0; [apply Z.lor_0_r|].
  rewrite Z.land_ones by lia. symmetry.
  replace (2^64 - 2^i) with ((2^(64 - i) - 1) * 2^i); [apply Z_mod_mult|].
  rewrite Z.mul_sub_distr_r, <- Z.pow_add_r by lia. replace (64 - i + i) with 64 by lia. lia.
Qed.

Lemma sentinel_odd : forall cg i, 0 <= i < 64 -> Z.odd (Z.lor cg (2^64 - 2^i) / 2^i) = true.
Proof.
  intros cg i Hi. rewrite <- Z.shiftr_div_pow2 by lia.
  rewrite <- Z.bit0_odd, Z.shiftr_spec by lia. rewrite Z.add_0_l, Z.lor_spec.
  replace (2^64 - 2^i) with ((2^(64 - i) - 1) * 2^i)
    by (rewrite Z.mul_sub_distr_r, <- Z.pow_add_r by lia; replace (64 - i + i) with 64 by lia; lia).
  rewrite Z.mul_pow2_bits by lia. rewrite Z.sub_diag, Z.bit0_odd.
  replace (64 - i) with (Z.succ (63 - i)) by lia. rewrite Z.pow_succ_r by lia.
  rewrite Z.odd_sub, Z.odd_mul. apply orb_true_r.
Qed.

Lemma sentinel_range : forall cg i, 0 <= cg < 2^64 -> 0 <= i < 64 ->
  0 < Z.lor cg (2^64 - 2^i) < 2^64.
Proof.
  intros cg i Hcg Hi. pose proof (pow2_pos i ltac:(lia)).
  assert (2^i < 2^64) by (apply Z.pow_lt_mono_r; lia).
  assert (Hn : 0 <= Z.lor cg (2^64 - 2^i)) by (apply Z.lor_nonneg; lia).
  split.
  - destruct (Z.eq_dec (Z.lor cg (2^64 - 2^i)) 0) as [E|]; [|lia].
    pose proof (sentinel_odd cg i Hi) as Ho. rewrite E, Z.div_0_l in Ho by lia. discriminate.
  - assert (E : Z.lor cg (2^64 - 2^i) mod 2^64 = Z.lor cg (2^64 - 2^i)).
    { rewrite <- Z.land_ones by lia. rewrite Z.land_lor_distr_l, !Z.land_ones by lia.
      rewrite !Z.mod_small by lia. reflexivity. }
    rewrite <- E. apply Z.mod_pos_bound. lia.
Qed.

(** What the count [z] of trailing zeros of that argument says about [cg]: it is the number of
    trailing zeros of [cg], limited to [i]. *)
Lemma sentinel_ctz : forall cg i z, 0 <= i < 64 -> 0 <= z ->
  (2^z | Z.lor cg (2^64 - 2^i)) -> Z.odd (Z.lor cg (2^64 - 2^i) / 2^z) = true ->
  z <= i /\ (2^z | cg) /\ (forall j, 0 <= j <= i -> (2^j | cg) -> j <= z) /\
  (z < i -> Z.odd (cg / 2^z) = true).
Proof.
  intros cg i z Hi Hz Hd Ho.
  pose proof (sentinel_mod cg i ltac:(lia)) as Hm.
  pose proof (sentinel_odd cg i Hi) as Hb.
  set (x := Z.lor cg (2^64 - 2^i)) in *.
  assert (Hzi : z <= i).
  { destruct (Z_le_gt_dec z i); [assumption|].
    rewrite (pow2_divide_odd x i z) in Hb by (assumption || lia). discriminate. }
  split; [assumption|]. split; [|split].
  - apply (mod_pow2_divide x cg i z); [lia | assumption | assumption].
  - intros j Hj Hjd. destruct (Z_le_gt_dec j z); [assumption|].
    rewrite (pow2_divide_odd x z j) in Ho; [discriminate|lia|].
    apply (mod_pow2_divide cg x i j); [lia | symmetry; assumption | assumption].
  - intro Hlt. rewrite <- Ho. symmetry. apply (mod_pow2_odd _ _ (i - z)); [lia|].
    apply mod_pow2_div; [lia|assumption].
Qed.

(** * The masks: [(UINT64_MAX >> (64 - limit)) & 63] and [... & 15] *)

Lemma mask63 : forall l, 1 <= l <= 62 ->
  Z.land (Z.shiftr (2^64 - 1) (64 - l)) 63 = 2^(Z.min l 6) - 1.
Proof.
  intros l Hl.
  pose proof (forall_below
    (fun l => implb (1 <=? l) (Z.land (Z.shiftr (2^64 - 1) (64 - l)) 63 =? 2^(Z.min l 6) - 1))
    63 eq_refl l ltac:(lia)) as H.
  cbv beta in H. replace (1 <=? l) with true in H by (symmetry; apply Z.leb_le; lia).
  apply Z.eqb_eq in H. exact H.
Qed.

Lemma mask15 : forall l, 1 <= l <= 62 ->
  Z.land (Z.shiftr (2^64 - 1) (64 - l)) 15 = 2^(Z.min l 4) - 1.
Proof.
  intros l Hl.
  pose proof (forall_below
    (fun l => implb (1 <=? l) (Z.land (Z.shiftr (2^64 - 1) (64 - l)) 15 =? 2^(Z.min l 4) - 1))
    63 eq_refl l ltac:(lia)) as H.
  cbv beta in H. replace (1 <=? l) with true in H by (symmetry; apply Z.leb_le; lia).
  apply Z.eqb_eq in H. exact H.
Qed.

(** * The multiples of f that cancel the low bits of g *)

(** For odd x, x * (x^2 - 2) is -1/x modulo 64: x^2 * (x^2 - 2) + 1 = (x^2 - 1)^2. *)
Lemma sq_m1_sq_mod64 : forall x, Z.odd x = true -> ((x * x - 1) * (x * x - 1)) mod 64 = 0.
Proof.
  intros x H. apply Z.odd_spec in H. destruct H as [a ->].
  destruct (Z.Even_or_Odd a) as [[b ->]|[b ->]].
  - match goal with |- ?A mod 64 = 0 =>
      replace A with ((b * (2 * b + 1)) * (b * (2 * b + 1)) * 64) by ring end.
    apply Z_mod_mult.
  - match goal with |- ?A mod 64 = 0 =>
      replace A with (((2 * b + 1) * (b + 1)) * ((2 * b + 1) * (b + 1)) * 64) by ring end.
    apply Z_mod_mult.
Qed.

(** The w of the branch that swaps: up to 6 bits. *)
Lemma w6_cancel : forall F G w k, Z.odd F = true -> 0 <= k <= 6 ->
  w mod 2^k = (F * G * (F * F - 2)) mod 2^k -> (2^k | G + F * w).
Proof.
  intros F G w k HF Hk Hw.
  destruct (mod_eq_diff _ _ _ (pow2_pos k ltac:(lia)) Hw) as [c ->].
  pose proof (sq_m1_sq_mod64 F HF) as H64. apply Z.mod_divide in H64; [|lia].
  destruct H64 as [d Hd].
  exists (G * d * 2^(6 - k) + F * c).
  rewrite Z.mul_add_distr_r.
  replace (G * d * 2^(6 - k) * 2^k) with (G * (d * (2^(6 - k) * 2^k))) by ring.
  rewrite <- (pow2_split 6 k) by lia. change (2^6) with 64. rewrite <- Hd. ring.
Qed.

Lemma land4_mod8 : forall y, Z.land y 4 = Z.land (y mod 8) 4.
Proof.
  intro y. change 8 with (2^3). rewrite <- Z.land_ones by lia. rewrite <- Z.land_assoc.
  reflexivity.
Qed.

(** For odd x, x + (((x + 1) & 4) << 1) is 1/x modulo 16. *)
Lemma inv16 : forall x, Z.odd x = true -> (x * (x + 2 * Z.land (x + 1) 4)) mod 16 = 1.
Proof.
  intros x H. rewrite land4_mod8.
  assert (Hb : forall c, 0 <= c < 16 -> Z.odd c = true ->
               (c * (c + 2 * Z.land ((c + 1) mod 8) 4)) mod 16 = 1).
  { intros c Hc Ho.
    pose proof (forall_below
      (fun c => implb (Z.odd c) ((c * (c + 2 * Z.land ((c + 1) mod 8) 4)) mod 16 =? 1))
      16 eq_refl c Hc) as Hx.
    cbv beta in Hx. rewrite Ho in Hx. apply Z.eqb_eq in Hx. exact Hx. }
  pose proof (Z.div_mod x 16 ltac:(lia)) as Hx.
  pose proof (Z.mod_pos_bound x 16 ltac:(lia)) as Hc.
  remember (x mod 16) as c eqn:Ec. remember (x / 16) as t eqn:Et. clear Ec Et. subst x.
  assert (Ho : Z.odd c = true).
  { rewrite <- H. rewrite Z.add_comm. replace (16 * t) with (2 * (8 * t)) by ring.
    symmetry. apply Z.odd_add_mul_2. }
  replace (16 * t + c + 1) with (c + 1 + (2 * t) * 8) by ring. rewrite Z_mod_plus_full.
  specialize (Hb c Hc Ho). set (L := Z.land ((c + 1) mod 8) 4) in *.
  replace ((16 * t + c) * (16 * t + c + 2 * L))
    with (c * (c + 2 * L) + (t * (16 * t + 2 * c + 2 * L)) * 16) by ring.
  rewrite Z_mod_plus_full. exact Hb.
Qed.

(** The w of the branch that does not swap: up to 4 bits. *)
Lemma w4_cancel : forall F G w k, Z.odd F = true -> 0 <= k <= 4 ->
  w mod 2^k = (- (F + 2 * Z.land (F + 1) 4) * G) mod 2^k -> (2^k | G + F * w).
Proof.
  intros F G w k HF Hk Hw.
  destruct (mod_eq_diff _ _ _ (pow2_pos k ltac:(lia)) Hw) as [c ->].
  pose proof (inv16 F HF) as H16. set (W := F + 2 * Z.land (F + 1) 4) in *.
  assert (H16' : (F * W) mod 16 = 1 mod 16) by (rewrite H16; reflexivity).
  destruct (mod_eq_diff (F * W) 1 16 ltac:(lia) H16') as [d Hd].
  exists (- G * d * 2^(4 - k) + F * c).
  rewrite Z.mul_add_distr_r.
  replace (- G * d * 2^(4 - k) * 2^k) with (- G * (d * (2^(4 - k) * 2^k))) by ring.
  rewrite <- (pow2_split 4 k) by lia. change (2^4) with 16.
  replace (d * 16) with (F * W - 1) by lia. ring.
Qed.

(** The negation of w as a uint32_t, in a product modulo 2^k. *)
Lemma neg32_mul_mod : forall W cg k, 0 <= k <= 32 ->
  (((- (W mod 2^64)) mod 2^32) * cg) mod 2^k = (- W * cg) mod 2^k.
Proof.
  intros W cg k Hk. rewrite Zmult_mod, (Zmult_mod (- W)). f_equal. f_equal.
  transitivity ((- (W mod 2^64)) mod 2^k).
  - apply (mod_pow2_le _ _ 32 k); [lia|]. apply Z.mod_mod. lia.
  - apply (mod_pow2_le _ _ 64 k); [lia|]. rewrite (Z.mod_eq W (2^64)) by lia.
    replace (- (W - 2^64 * (W / 2^64))) with (- W + (W / 2^64) * 2^64) by ring.
    apply Z_mod_plus_full.
Qed.

(** * Several divsteps at once *)

Lemma edivsteps_S : forall n s, edivsteps (S n) s = edivsteps n (edivstep s).
Proof. intros. unfold edivsteps. apply Nat.iter_succ_r. Qed.

Lemma edivsteps_add : forall n m s, edivsteps (n + m) s = edivsteps m (edivsteps n s).
Proof. intros. unfold edivsteps. rewrite Nat.add_comm. apply Nat.iter_add. Qed.

Lemma edivstep_even : forall e f g, Z.odd g = false -> edivstep (e, f, g) = (e - 1, f, g / 2).
Proof.
  intros e f g H. unfold edivstep. rewrite Zmod_odd, H, andb_false_r.
  replace (g + 0 * f) with g by ring. reflexivity.
Qed.

(** With a g that is divisible by 2^n, the next n divsteps halve g, whatever the sign of
    eta. *)
Lemma edivsteps_even : forall n e f g, (2^(Z.of_nat n) | g) ->
  edivsteps n (e, f, g) = (e - Z.of_nat n, f, g / 2^(Z.of_nat n)).
Proof.
  induction n as [|n IH]; intros e f g H.
  - simpl. rewrite Z.div_1_r, Z.sub_0_r. reflexivity.
  - rewrite edivsteps_S. rewrite Nat2Z.inj_succ, Z.pow_succ_r in * by lia.
    set (m := 2^Z.of_nat n) in *. assert (0 < m) by (apply pow2_pos; lia).
    destruct H as [c Hc]. assert (Hg : g = c * m * 2) by lia.
    rewrite edivstep_even
      by (rewrite Hg, Z.mul_comm, Z.odd_mul; reflexivity).
    rewrite IH by (exists c; rewrite Hg, Z.div_mul by lia; reflexivity).
    f_equal; [f_equal; lia|]. rewrite Z.div_div by lia. reflexivity.
Qed.

(** With eta >= n - 1, the next n divsteps do not swap: they add f to g where g is odd, and
    halve g. The bits of w, from the lowest, are the choices of these steps. *)
Lemma edivsteps_noswap : forall n e f g w,
  Z.odd f = true -> Z.of_nat n - 1 <= e -> 0 <= w < 2^(Z.of_nat n) ->
  (2^(Z.of_nat n) | g + f * w) ->
  edivsteps n (e, f, g) = (e - Z.of_nat n, f, (g + f * w) / 2^(Z.of_nat n)).
Proof.
  induction n as [|n IH]; intros e f g w Hf He Hw Hd.
  - simpl in *. assert (w = 0) by lia. subst w.
    rewrite Z.mul_0_r, Z.add_0_r, Z.div_1_r, Z.sub_0_r. reflexivity.
  - rewrite edivsteps_S. rewrite Nat2Z.inj_succ, Z.pow_succ_r in * by lia.
    set (m := 2^Z.of_nat n) in *. assert (Hm : 0 < m) by (apply pow2_pos; lia).
    destruct Hd as [c Hc].
    assert (Hf2 : exists t, f = 2 * t + 1)
      by (apply odd_mod2 in Hf; exists (f / 2); zlia).
    destruct Hf2 as [t Ht].
    assert (Hgw : (g + w) mod 2 = 0).
    { replace (g + w) with ((c * m - t * w) * 2) by (subst f; lia). apply Z_mod_mult. }
    assert (Hb : g mod 2 = w mod 2) by (clear - Hgw; zlia).
    assert (Hg2 : g + g mod 2 * f = ((g + g mod 2) / 2 + g mod 2 * t) * 2).
    { subst f. assert (E : g + g mod 2 = 2 * ((g + g mod 2) / 2)) by (clear; zlia). lia. }
    unfold edivstep. replace (e <? 0) with false by (symmetry; apply Z.ltb_ge; lia).
    rewrite andb_false_l, Hg2, Z.div_mul by lia.
    set (G2 := (g + g mod 2) / 2 + g mod 2 * t) in *.
    assert (Hc' : G2 + f * (w / 2) = c * m).
    { assert (Ew : w = 2 * (w / 2) + w mod 2) by (clear; zlia).
      assert (E2 : 2 * (G2 + f * (w / 2)) = 2 * (c * m)); [|lia].
      replace (2 * (G2 + f * (w / 2))) with (G2 * 2 + f * (2 * (w / 2))) by ring.
      rewrite <- Hg2. replace (2 * (w / 2)) with (w - w mod 2) by lia.
      rewrite Hb. lia. }
    rewrite (IH (e - 1) f G2 (w / 2)); [|assumption|lia|clear - Hw Hm; zlia|exists c; assumption].
    rewrite Hc', Hc. f_equal; [f_equal; lia|].
    rewrite !Z.div_mul by lia. reflexivity.
Qed.

(** A divstep that swaps is a divstep that does not, on the state that the C code changes
    to. *)
Lemma edivstep_swap : forall e f g, e < 0 -> Z.odd f = true -> Z.odd g = true ->
  edivstep (e, f, g) = edivstep (- e, g, - f).
Proof.
  intros e f g He Hf Hg. unfold edivstep.
  replace (e <? 0) with true by (symmetry; apply Z.ltb_lt; lia).
  replace (- e <? 0) with false by (symmetry; apply Z.ltb_ge; lia).
  rewrite Hg, andb_false_l, andb_true_l.
  assert (Hf2 : (- f) mod 2 = 1) by (apply odd_mod2 in Hf; zlia).
  rewrite Hf2. f_equal. f_equal. lia.
Qed.

(** Each divstep changes eta by at most 1. *)
Lemma edivstep_eta : forall s, Z.abs (dst_e (edivstep s)) <= Z.abs (dst_e s) + 1.
Proof.
  intros [[e f] g]. unfold edivstep, dst_e.
  destruct (e <? 0) eqn:E; [apply Z.ltb_lt in E | apply Z.ltb_ge in E];
    destruct (Z.odd g); simpl; lia.
Qed.

Lemma edivsteps_eta : forall n s, Z.abs (dst_e (edivsteps n s)) <= Z.abs (dst_e s) + Z.of_nat n.
Proof.
  induction n as [|n IH]; intro s.
  - simpl. lia.
  - change (edivsteps (S n) s) with (edivstep (edivsteps n s)).
    pose proof (edivstep_eta (edivsteps n s)). specialize (IH s). lia.
Qed.

(** * The loop of secp256k1_modinv64_divsteps_62_var *)

Section Loop.

(** The arguments of the specification: the initial eta, and f and g in full. *)
Variables eta f g : Z.

(** The state after the shifts by [zeros]: i divsteps remain, and the variables are the state
    after 62 - i divsteps, f and g modulo 2^i (cf, cg are the uint64_t variables; u, v, q, r
    are the integers that the uint64_t variables of these names stand for). *)
Definition mid_inv (i e cf cg u v q r : Z) : Prop :=
  0 <= i <= 62 /\ 0 <= cf < 2^64 /\ 0 <= cg < 2^64 /\
  exists F G,
    edivsteps (Z.to_nat (62 - i)) (eta, f, g) = (e, F, G) /\
    Z.odd F = true /\ (0 < i -> Z.odd G = true) /\
    cf mod 2^i = F mod 2^i /\ cg mod 2^i = G mod 2^i /\
    u * f + v * g = 2^(62 - i) * F /\ q * f + r * g = 2^(62 - i) * G /\
    Z.abs u + Z.abs v <= 2^(62 - i) /\ Z.abs q + Z.abs r <= 2^(62 - i).

(** The state at the top of the loop: j more divsteps have been prepared, in that g is a
    multiple of 2^j (the j divsteps are to halve it), but eta has not been decremented and
    (u, v) has not been doubled. *)
Definition top_inv (i e cf cg u v q r : Z) : Prop :=
  0 <= i <= 62 /\ 0 <= cf < 2^64 /\ 0 <= cg < 2^64 /\
  exists j F G,
    0 <= j <= i /\ (2^j | G) /\
    edivsteps (Z.to_nat (62 - i + j)) (eta, f, g) = (e - j, F, G / 2^j) /\
    Z.odd F = true /\
    cf mod 2^i = F mod 2^i /\ cg mod 2^i = G mod 2^i /\
    u * f + v * g = 2^(62 - i) * F /\ q * f + r * g = 2^(62 - i) * G /\
    Z.abs u + Z.abs v <= 2^(62 - i) /\ Z.abs q + Z.abs r <= 2^(62 - i + j).

Lemma top_inv_init : forall f0 g0,
  Z.odd f = true -> f mod 2^62 = f0 mod 2^62 -> g mod 2^62 = g0 mod 2^62 ->
  top_inv 62 eta (f0 mod 2^64) (g0 mod 2^64) 1 0 0 1.
Proof.
  intros f0 g0 Hf Hf0 Hg0. unfold top_inv.
  split; [lia|]. split; [apply Z.mod_pos_bound; lia|]. split; [apply Z.mod_pos_bound; lia|].
  exists 0, f, g. change (Z.to_nat (62 - 62 + 0)) with 0%nat. change (2^(62 - 62)) with 1.
  change (2^(62 - 62 + 0)) with 1. change (2^0) with 1.
  rewrite Z.div_1_r, Z.sub_0_r.
  split; [lia|]. split; [apply Z.divide_1_l|]. split; [reflexivity|]. split; [assumption|].
  split; [rewrite Hf0; apply (mod_pow2_le _ _ 64 62); [lia | apply Z.mod_mod; lia]|].
  split; [rewrite Hg0; apply (mod_pow2_le _ _ 64 62); [lia | apply Z.mod_mod; lia]|].
  lia.
Qed.

Lemma top_inv_eta : forall i e cf cg u v q r,
  top_inv i e cf cg u v q r -> Z.abs e <= Z.abs eta + 124.
Proof.
  intros i e cf cg u v q r (Hi & _ & _ & j & F & G & Hj & _ & Hst & _).
  pose proof (edivsteps_eta (Z.to_nat (62 - i + j)) (eta, f, g)) as H.
  rewrite Hst in H. unfold dst_e in H. cbn [fst] in H. lia.
Qed.

Lemma mid_inv_eta : forall i e cf cg u v q r,
  mid_inv i e cf cg u v q r -> Z.abs e <= Z.abs eta + 62.
Proof.
  intros i e cf cg u v q r (Hi & _ & _ & F & G & Hst & _).
  pose proof (edivsteps_eta (Z.to_nat (62 - i)) (eta, f, g)) as H.
  rewrite Hst in H. unfold dst_e in H. cbn [fst] in H. lia.
Qed.

(** The first part of an iteration: [z] is the result of the count of trailing zeros. *)
Lemma top_to_mid : forall i e cf cg u v q r z,
  top_inv i e cf cg u v q r ->
  0 <= z -> (2^z | Z.lor cg (2^64 - 2^i)) -> Z.odd (Z.lor cg (2^64 - 2^i) / 2^z) = true ->
  z <= i /\ mid_inv (i - z) (e - z) cf (cg / 2^z) (u * 2^z) (v * 2^z) q r.
Proof.
  intros i e cf cg u v q r z
    (Hi & Hcf & Hcg & j & F & G & Hj & HjG & Hst & HF & HcF & HcG & Huv & Hqr & Buv & Bqr)
    Hz Hdx Hox.
  destruct (sentinel_ctz cg i z ltac:(lia) Hz Hdx Hox) as (Hzi & Hzcg & Hmax & Hodd).
  assert (Hjz : j <= z).
  { apply Hmax; [lia|].
    apply (mod_pow2_divide G cg i j); [lia | symmetry; assumption | assumption]. }
  assert (HzG : (2^z | G)) by (apply (mod_pow2_divide cg G i z); [lia | assumption | assumption]).
  pose proof (pow2_pos z Hz) as Hz2. pose proof (pow2_pos j ltac:(lia)) as Hj2.
  pose proof (pow2_pos (62 - i) ltac:(lia)) as Hn2.
  split; [assumption|]. unfold mid_inv.
  split; [lia|]. split; [assumption|].
  split.
  { split; [apply Z.div_pos; lia|].
    apply Z.le_lt_trans with cg; [|lia]. apply Z.div_le_upper_bound; [lia|]. nia. }
  exists F, (G / 2^z).
  destruct HzG as [c Hc].
  assert (HGz : G / 2^z = c) by (rewrite Hc; apply Z.div_mul; lia).
  split.
  { replace (Z.to_nat (62 - (i - z))) with (Z.to_nat (62 - i + j) + Z.to_nat (z - j))%nat by lia.
    rewrite edivsteps_add, Hst.
    assert (HGj : G / 2^j = c * 2^(z - j)).
    { rewrite Hc, (pow2_split z j) by lia. rewrite Z.mul_assoc. apply Z.div_mul. lia. }
    rewrite edivsteps_even; rewrite Z2Nat.id by lia.
    - f_equal; [f_equal; lia|]. rewrite HGj, HGz. apply Z.div_mul.
      pose proof (pow2_pos (z - j) ltac:(lia)). lia.
    - exists c. assumption. }
  split; [assumption|].
  split.
  { intro Hpos. rewrite <- (Hodd ltac:(lia)). symmetry.
    apply (mod_pow2_odd _ _ (i - z)); [lia|]. apply mod_pow2_div; [lia|assumption]. }
  split; [apply (mod_pow2_le _ _ i); [lia|assumption]|].
  split; [apply mod_pow2_div; [lia|assumption]|].
  replace (62 - (i - z)) with (62 - i + z) by lia. rewrite Z.pow_add_r by lia.
  split; [replace (2^(62 - i) * 2^z * F) with (2^(62 - i) * F * 2^z) by ring;
          rewrite <- Huv; ring|].
  split; [rewrite Hqr, HGz, Hc; ring|].
  split.
  { rewrite !Z.abs_mul, (Z.abs_eq (2^z)) by lia. nia. }
  { apply Z.le_trans with (2^(62 - i + j)); [assumption|].
    rewrite Z.pow_add_r by lia. apply Z.mul_le_mono_nonneg_l; [lia|].
    apply Z.pow_le_mono_r; lia. }
Qed.

(** The exit of the loop. *)
Lemma mid_inv_final : forall e cf cg u v q r,
  mid_inv 0 e cf cg u v q r ->
  e = dst_e (edivsteps 62 (eta, f, g)) /\
  (Z.abs u + Z.abs v <= 2^62 /\ Z.abs q + Z.abs r <= 2^62) /\
  u * f + v * g = 2^62 * dst_f (edivsteps 62 (eta, f, g)) /\
  q * f + r * g = 2^62 * dst_g (edivsteps 62 (eta, f, g)).
Proof.
  intros e cf cg u v q r (_ & _ & _ & F & G & Hst & _ & _ & _ & _ & Huv & Hqr & Buv & Bqr).
  change (Z.to_nat (62 - 0)) with 62%nat in Hst. change (62 - 0) with 62 in *.
  rewrite Hst. unfold dst_e, dst_f, dst_g. simpl fst. simpl snd. auto.
Qed.

(** The second part of an iteration, after the swap if there is one: the state (e1, F1, G1)
    stands for the state after 62 - i divsteps in that its divsteps are the same, and the next
    k divsteps do not swap. *)
Lemma add_multiple : forall i e1 f1 g1 u1 v1 q1 r1 F1 G1 k w,
  0 < i <= 62 -> 0 <= f1 < 2^64 ->
  (forall m, (0 < m)%nat ->
     edivsteps (Z.to_nat (62 - i) + m) (eta, f, g) = edivsteps m (e1, F1, G1)) ->
  Z.odd F1 = true ->
  f1 mod 2^i = F1 mod 2^i -> g1 mod 2^i = G1 mod 2^i ->
  u1 * f + v1 * g = 2^(62 - i) * F1 -> q1 * f + r1 * g = 2^(62 - i) * G1 ->
  Z.abs u1 + Z.abs v1 <= 2^(62 - i) -> Z.abs q1 + Z.abs r1 <= 2^(62 - i) ->
  1 <= k <= i -> k <= e1 + 1 -> 0 <= w < 2^k -> (2^k | g1 + f1 * w) ->
  top_inv i e1 f1 ((g1 + f1 * w) mod 2^64) u1 v1 (q1 + u1 * w) (r1 + v1 * w).
Proof.
  intros i e1 f1 g1 u1 v1 q1 r1 F1 G1 k w Hi Hf1 Hst HF Hcf Hcg Huv Hqr Buv Bqr Hk Hke Hw Hd.
  pose proof (pow2_pos (62 - i) ltac:(lia)) as Hn2. pose proof (pow2_pos k ltac:(lia)) as Hk2.
  assert (Hlin : (g1 + f1 * w) mod 2^i = (G1 + F1 * w) mod 2^i) by (apply mod_lin; assumption).
  assert (HdG : (2^k | G1 + F1 * w))
    by (apply (mod_pow2_divide (g1 + f1 * w) _ i k); [lia | assumption | assumption]).
  unfold top_inv. split; [lia|]. split; [assumption|]. split; [apply Z.mod_pos_bound; lia|].
  exists k, F1, (G1 + F1 * w).
  split; [lia|]. split; [assumption|].
  split.
  { replace (Z.to_nat (62 - i + k)) with (Z.to_nat (62 - i) + Z.to_nat k)%nat by lia.
    rewrite Hst by lia.
    rewrite (edivsteps_noswap (Z.to_nat k) e1 F1 G1 w); rewrite ?Z2Nat.id by lia;
      [reflexivity | assumption | lia | assumption | assumption]. }
  split; [assumption|]. split; [assumption|].
  split.
  { rewrite <- Hlin. apply (mod_pow2_le _ _ 64 i); [lia|]. apply Z.mod_mod. lia. }
  split; [assumption|].
  split; [replace (2^(62 - i) * (G1 + F1 * w)) with (2^(62 - i) * G1 + 2^(62 - i) * F1 * w) by ring;
          rewrite <- Hqr, <- Huv; ring|].
  split; [assumption|].
  rewrite Z.pow_add_r by lia.
  assert (Z.abs (u1 * w) = Z.abs u1 * w) by (rewrite Z.abs_mul, (Z.abs_eq w) by lia; reflexivity).
  assert (Z.abs (v1 * w) = Z.abs v1 * w) by (rewrite Z.abs_mul, (Z.abs_eq w) by lia; reflexivity).
  pose proof (Z.abs_triangle q1 (u1 * w)). pose proof (Z.abs_triangle r1 (v1 * w)).
  assert ((Z.abs u1 + Z.abs v1) * w <= 2^(62 - i) * (2^k - 1))
    by (apply Z.mul_le_mono_nonneg; lia).
  lia.
Qed.

(** The iteration with a swap (eta < 0). *)
Lemma mid_to_top_swap : forall i e cf cg u v q r w,
  mid_inv i e cf cg u v q r -> i <> 0 -> e < 0 ->
  w = (cg * (- cf) * (cg * cg - 2)) mod 2^(Z.min (Z.min (- e + 1) i) 6) ->
  0 <= w < 64 /\
  top_inv i (- e) cg ((- cf + cg * w) mod 2^64) q r (- u + q * w) (- v + r * w).
Proof.
  intros i e cf cg u v q r w
    (Hi & Hcf & Hcg & F & G & Hst & HF & HG & HcF & HcG & Huv & Hqr & Buv & Bqr) Hi0 He Hw.
  set (k := Z.min (Z.min (- e + 1) i) 6) in *.
  assert (Hk : 1 <= k <= 6) by lia.
  pose proof (pow2_pos k ltac:(lia)) as Hk2.
  assert (Hk64 : 2^k <= 64) by (change 64 with (2^6); apply Z.pow_le_mono_r; lia).
  assert (Hwr : 0 <= w < 2^k) by (rewrite Hw; apply Z.mod_pos_bound; lia).
  specialize (HG ltac:(lia)).
  assert (Hcgo : Z.odd cg = true) by (rewrite <- HG; apply (mod_pow2_odd _ _ i); [lia|assumption]).
  split; [lia|].
  apply (add_multiple i (- e) cg (- cf) q r (- u) (- v) G (- F) k w); try assumption; try lia.
  - intros m Hm. rewrite edivsteps_add, Hst. destruct m as [|m]; [lia|].
    rewrite !edivsteps_S. rewrite edivstep_swap by assumption. reflexivity.
  - destruct (mod_eq_diff _ _ _ (pow2_pos i ltac:(lia)) HcF) as [c ->].
    replace (- (F + c * 2^i)) with (- F + (- c) * 2^i) by ring. apply Z_mod_plus_full.
  - apply w6_cancel; [assumption | lia |]. rewrite Hw. apply Z.mod_mod. lia.
Qed.

(** The iteration without a swap (eta >= 0). *)
Lemma mid_to_top_noswap : forall i e cf cg u v q r w,
  mid_inv i e cf cg u v q r -> i <> 0 -> 0 <= e ->
  w = (- (cf + 2 * Z.land (cf + 1) 4) * cg) mod 2^(Z.min (Z.min (e + 1) i) 4) ->
  0 <= w < 64 /\
  top_inv i e cf ((cg + cf * w) mod 2^64) u v (q + u * w) (r + v * w).
Proof.
  intros i e cf cg u v q r w
    (Hi & Hcf & Hcg & F & G & Hst & HF & HG & HcF & HcG & Huv & Hqr & Buv & Bqr) Hi0 He Hw.
  set (k := Z.min (Z.min (e + 1) i) 4) in *.
  assert (Hk : 1 <= k <= 4) by lia.
  pose proof (pow2_pos k ltac:(lia)) as Hk2.
  assert (Hk16 : 2^k <= 16) by (change 16 with (2^4); apply Z.pow_le_mono_r; lia).
  assert (Hwr : 0 <= w < 2^k) by (rewrite Hw; apply Z.mod_pos_bound; lia).
  assert (Hcfo : Z.odd cf = true) by (rewrite <- HF; apply (mod_pow2_odd _ _ i); [lia|assumption]).
  split; [lia|].
  apply (add_multiple i e cf cg u v q r F G k w); try assumption; try lia.
  - intros m Hm. rewrite edivsteps_add, Hst. reflexivity.
  - apply w4_cancel; [assumption | lia |]. rewrite Hw. apply Z.mod_mod. lia.
Qed.

End Loop.
