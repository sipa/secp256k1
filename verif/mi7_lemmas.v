(** The mathematics of secp256k1_modinv64_521_var (src/modinv64_impl.h): what a batch of
    divsteps preserves, the invariant of the loop, and the result. Nothing here depends on C. *)
From Stdlib Require Import ZArith List Lia Bool.
Require Import fv521.divstep.
Import ListNotations.
Local Open Scope Z_scope.

(** ** Arithmetic modulo an odd number *)

Lemma mi7_cong_iff : forall M a b, M <> 0 -> (a mod M = b mod M <-> (M | a - b)).
Proof.
  intros M a b HM; split.
  - intro H. exists (a / M - b / M).
    pose proof (Z.div_mod a M HM). pose proof (Z.div_mod b M HM). nia.
  - intros [k Hk]. replace a with (b + k * M) by lia. apply Z.mod_add; assumption.
Qed.

Lemma mi7_odd_gcd_2 : forall m, Z.odd m = true -> Z.gcd m 2 = 1.
Proof.
  intros m Hm.
  pose proof (Z.gcd_nonneg m 2) as H0.
  pose proof (Z.gcd_divide_l m 2) as [a Ha]. pose proof (Z.gcd_divide_r m 2) as [b Hb].
  assert (Z.gcd m 2 <= 2) by (apply Z.divide_pos_le; [lia | exists b; exact Hb]).
  assert (Z.gcd m 2 = 0 \/ Z.gcd m 2 = 1 \/ Z.gcd m 2 = 2) as [H1 | [H1 | H1]] by lia.
  - rewrite H1 in Hb. lia.
  - exact H1.
  - rewrite H1 in Ha. rewrite Ha in Hm. rewrite Z.mul_comm, Z.odd_mul in Hm. discriminate.
Qed.

Lemma mi7_odd_divide_2 : forall m p, Z.odd m = true -> (m | 2 * p) -> (m | p).
Proof. intros m p Hm H. apply (Z.gauss m 2 p H). apply mi7_odd_gcd_2; assumption. Qed.

Lemma mi7_odd_divide_pow2 : forall m p n, Z.odd m = true -> 0 <= n -> (m | 2^n * p) -> (m | p).
Proof.
  intros m p n Hm Hn. revert p. pattern n. apply natlike_ind; [| |exact Hn].
  - intros p H. rewrite Z.pow_0_r, Z.mul_1_l in H. exact H.
  - intros k Hk IH p H. rewrite Z.pow_succ_r in H by assumption.
    apply IH. apply mi7_odd_divide_2; [assumption|].
    replace (2 * (2^k * p)) with (2 * 2^k * p) by ring. exact H.
Qed.

(** gcd(f, 2k) = gcd(f, k) for an odd f. *)
Lemma mi7_gcd_odd_double : forall f k, Z.odd f = true -> Z.gcd f (2 * k) = Z.gcd f k.
Proof.
  intros f k Hf. apply Z.divide_antisym_nonneg; try apply Z.gcd_nonneg.
  - apply Z.gcd_greatest; [apply Z.gcd_divide_l|].
    apply mi7_odd_divide_2; [|apply Z.gcd_divide_r].
    pose proof (Z.gcd_divide_l f (2 * k)) as [a Ha].
    rewrite Ha, Z.odd_mul in Hf. apply andb_true_iff in Hf. apply Hf.
  - apply Z.gcd_greatest; [apply Z.gcd_divide_l|].
    apply Z.divide_mul_r. apply Z.gcd_divide_r.
Qed.

(** ** Divsteps *)

Lemma mi7_edivsteps_S : forall n s, edivsteps (S n) s = edivstep (edivsteps n s).
Proof. reflexivity. Qed.

(** What the loop needs from a state, for a modulus [M]: f is odd, f and g are bounded by [M],
    and eta is bounded: from above always, and from below as long as g is not 0. *)
Definition mi7_dinv (M : Z) (s : dstate) : Prop :=
  Z.odd (dst_f s) = true /\ Z.abs (dst_f s) <= M /\ Z.abs (dst_g s) <= M /\
  dst_e s <= 520 /\ (-1 <= dst_e s \/ Z.abs (dst_g s) * 2^(- dst_e s - 1) <= M).

Lemma mi7_odd_cases : forall g, Z.odd g = true -> g mod 2 = 1.
Proof. intros g H. rewrite Zmod_odd, H. reflexivity. Qed.

Lemma mi7_even_cases : forall g, Z.odd g = false -> g mod 2 = 0.
Proof. intros g H. rewrite Zmod_odd, H. reflexivity. Qed.

Lemma mi7_dinv_step : forall M s, M < 2^521 -> mi7_dinv M s -> mi7_dinv M (edivstep s).
Proof.
  intros M [[eta f] g] HM (Hodd & Hf & Hg & Hup & Hlow).
  unfold mi7_dinv, dst_e, dst_f, dst_g in *; cbn [fst snd edivstep] in *.
  pose proof (mi7_odd_cases f Hodd) as Hf2.
  destruct (eta <? 0) eqn:Heta; [apply Z.ltb_lt in Heta | apply Z.ltb_ge in Heta];
    (destruct (Z.odd g) eqn:Hgodd;
     [pose proof (mi7_odd_cases g Hgodd) as Hg2 | pose proof (mi7_even_cases g Hgodd) as Hg2]);
    cbn [andb fst snd].
  - (* swap *)
    repeat split.
    + exact Hgodd.
    + exact Hg.
    + Z.div_mod_to_equations. lia.
    + destruct Hlow as [Hlow | Hlow]; [lia|].
      assert (0 <= - eta - 1) by lia.
      assert (2 ^ (- eta - 1) < 2 ^ 521).
      { assert (0 < 2 ^ (- eta - 1)) by (apply Z.pow_pos_nonneg; lia).
        assert (1 <= Z.abs g) by (Z.div_mod_to_equations; lia). nia. }
      apply Z.pow_lt_mono_r_iff in H0; lia.
    + left. lia.
  - (* eta < 0, g even *)
    rewrite Hg2. replace (g + 0 * f) with g by ring.
    repeat split.
    + exact Hodd.
    + exact Hf.
    + Z.div_mod_to_equations. lia.
    + lia.
    + right. replace (- (eta - 1) - 1) with (Z.succ (- eta - 1)) by lia.
      rewrite Z.pow_succ_r by lia.
      assert (g = 2 * (g / 2)) as Hg' by (Z.div_mod_to_equations; lia).
      destruct Hlow as [Hlow | Hlow].
      * replace eta with (-1) in * by lia. change (2 ^ (- -1 - 1)) with 1. lia.
      * rewrite Hg' in Hlow at 1. rewrite Z.abs_mul in Hlow. change (Z.abs 2) with 2 in Hlow. lia.
  - (* 0 <= eta, g odd *)
    rewrite Hg2. replace (g + 1 * f) with (g + f) by ring.
    repeat split.
    + exact Hodd.
    + exact Hf.
    + Z.div_mod_to_equations. lia.
    + lia.
    + left. lia.
  - rewrite Hg2. replace (g + 0 * f) with g by ring.
    repeat split.
    + exact Hodd.
    + exact Hf.
    + Z.div_mod_to_equations. lia.
    + lia.
    + left. lia.
Qed.

Lemma mi7_dinv_steps : forall M n s, M < 2^521 -> mi7_dinv M s -> mi7_dinv M (edivsteps n s).
Proof.
  intros M n s HM H. induction n as [|n IH]; [exact H|].
  rewrite mi7_edivsteps_S. apply mi7_dinv_step; assumption.
Qed.

Lemma mi7_dinv_eta_lower : forall M s, M < 2^521 -> mi7_dinv M s -> dst_g s <> 0 ->
  -521 <= dst_e s.
Proof.
  intros M s HM (_ & _ & _ & _ & [Hlow | Hlow]) Hg; [lia|].
  destruct (Z_lt_le_dec (- dst_e s - 1) 0) as [Hneg | Hpos]; [lia|].
  assert (2 ^ (- dst_e s - 1) < 2 ^ 521).
  { assert (0 < 2 ^ (- dst_e s - 1)) by (apply Z.pow_pos_nonneg; lia). nia. }
  apply Z.pow_lt_mono_r_iff in H; lia.
Qed.

(** The gcd of f and g is preserved. *)
Lemma mi7_edivstep_gcd : forall s, Z.odd (dst_f s) = true ->
  Z.gcd (dst_f (edivstep s)) (dst_g (edivstep s)) = Z.gcd (dst_f s) (dst_g s).
Proof.
  intros [[eta f] g]. unfold dst_f, dst_g; cbn [fst snd edivstep]. intro Hodd.
  pose proof (mi7_odd_cases f Hodd) as Hf2.
  destruct (Z.odd g) eqn:Hgodd;
    [pose proof (mi7_odd_cases g Hgodd) as Hg2 | pose proof (mi7_even_cases g Hgodd) as Hg2].
  - destruct (eta <? 0); cbn [andb fst snd].
    + rewrite <- (mi7_gcd_odd_double g ((g - f) / 2)) by assumption.
      replace (2 * ((g - f) / 2)) with (- f + 1 * g) by (Z.div_mod_to_equations; lia).
      rewrite Z.gcd_add_mult_diag_r, Z.gcd_opp_r. apply Z.gcd_comm.
    + rewrite Hg2. rewrite <- (mi7_gcd_odd_double f ((g + 1 * f) / 2)) by assumption.
      replace (2 * ((g + 1 * f) / 2)) with (g + 1 * f) by (Z.div_mod_to_equations; lia).
      apply Z.gcd_add_mult_diag_r.
  - rewrite andb_false_r; cbn [fst snd]. rewrite Hg2.
    rewrite <- (mi7_gcd_odd_double f ((g + 0 * f) / 2)) by assumption.
    replace (2 * ((g + 0 * f) / 2)) with g by (Z.div_mod_to_equations; lia). reflexivity.
Qed.

Lemma mi7_edivsteps_gcd : forall M n s, M < 2^521 -> mi7_dinv M s ->
  Z.gcd (dst_f (edivsteps n s)) (dst_g (edivsteps n s)) = Z.gcd (dst_f s) (dst_g s).
Proof.
  intros M n s HM H. induction n as [|n IH]; [reflexivity|].
  rewrite mi7_edivsteps_S, mi7_edivstep_gcd; [exact IH|].
  apply (mi7_dinv_steps M n s HM H).
Qed.

(** With g = 0 nothing but eta changes. *)
Lemma mi7_edivsteps_g0 : forall n s, dst_g s = 0 ->
  dst_f (edivsteps n s) = dst_f s /\ dst_g (edivsteps n s) = 0.
Proof.
  intros n s H. induction n as [|n [IHf IHg]]; [split; [reflexivity | exact H]|].
  rewrite mi7_edivsteps_S. destruct (edivsteps n s) as [[eta f] g].
  unfold dst_f, dst_g in *; cbn [fst snd edivstep] in *. subst g.
  rewrite andb_false_r; cbn [fst snd]. split; [exact IHf | reflexivity].
Qed.

(** A half-open range [-B, B) of f and g is preserved. *)
Definition mi7_drange (B : Z) (s : dstate) : Prop :=
  - B <= dst_f s < B /\ - B <= dst_g s < B.

Lemma mi7_drange_step : forall B s, mi7_drange B s -> mi7_drange B (edivstep s).
Proof.
  intros B [[eta f] g]. unfold mi7_drange, dst_f, dst_g; cbn [fst snd edivstep].
  intros [Hf Hg].
  destruct (andb (eta <? 0) (Z.odd g)); cbn [fst snd].
  - split; [exact Hg|]. Z.div_mod_to_equations. lia.
  - split; [exact Hf|].
    assert (g mod 2 = 0 \/ g mod 2 = 1) as [-> | ->] by (Z.div_mod_to_equations; lia);
      Z.div_mod_to_equations; lia.
Qed.

Lemma mi7_drange_steps : forall B n s, mi7_drange B s -> mi7_drange B (edivsteps n s).
Proof.
  intros B n s H. induction n as [|n IH]; [exact H|].
  rewrite mi7_edivsteps_S. apply mi7_drange_step; assumption.
Qed.

(** ** The invariant of the loop *)

(** [X] is the input, [eta], [F], [G], [D], [E] the values of the variables. *)
Definition mi7_inv (M X eta F G D E : Z) : Prop :=
  mi7_dinv M (eta, F, G) /\ Z.gcd F G = Z.gcd M X /\
  (D * X) mod M = F mod M /\ (E * X) mod M = G mod M /\
  (X = 0 -> F = M /\ G = 0 /\ D mod M = 0).

Lemma mi7_inv_init : forall M X, 3 <= M -> Z.odd M = true -> 0 <= X < M ->
  mi7_inv M X (-1) M X 0 1.
Proof.
  intros M X HM Hodd HX. unfold mi7_inv, mi7_dinv, dst_e, dst_f, dst_g; cbn [fst snd].
  repeat split; try lia; try assumption.
  - rewrite Z.mul_0_l, Z.mod_0_l, Z.mod_same by lia. reflexivity.
  - rewrite Z.mul_1_l. reflexivity.
Qed.

(** One iteration: 62 divsteps with the matrix (u v; q r), which is applied to (F, G) exactly
    and to (D, E) modulo M. *)
Lemma mi7_inv_step : forall M X eta F G D E u v q r F' G' D' E',
  3 <= M < 2^521 -> Z.odd M = true ->
  mi7_inv M X eta F G D E ->
  Z.abs u + Z.abs v <= 2^62 ->
  u * F + v * G = 2^62 * dst_f (edivsteps 62 (eta, F, G)) ->
  q * F + r * G = 2^62 * dst_g (edivsteps 62 (eta, F, G)) ->
  2^62 * F' = u * F + v * G ->
  2^62 * G' = q * F + r * G ->
  (2^62 * D') mod M = (u * D + v * E) mod M ->
  (2^62 * E') mod M = (q * D + r * E) mod M ->
  F' = dst_f (edivsteps 62 (eta, F, G)) /\ G' = dst_g (edivsteps 62 (eta, F, G)) /\
  mi7_inv M X (dst_e (edivsteps 62 (eta, F, G))) F' G' D' E'.
Proof.
  intros M X eta F G D E u v q r F' G' D' E' HM Hodd (Hd & Hgcd & HD & HE & H0)
         Huv HF HG HF' HG' HD' HE'.
  assert (M <> 0) as HM0 by lia.
  assert (F' = dst_f (edivsteps 62 (eta, F, G))) as EF by lia.
  assert (G' = dst_g (edivsteps 62 (eta, F, G))) as EG by lia.
  split; [exact EF|]. split; [exact EG|].
  apply mi7_cong_iff in HD, HE, HD', HE'; try assumption.
  destruct HD as [kd HD], HE as [ke HE], HD' as [kd' HD'], HE' as [ke' HE'].
  unfold mi7_inv. refine (conj _ (conj _ (conj _ (conj _ _)))); [| | | |intro HX; repeat split].
  - pose proof (mi7_dinv_steps M 62 _ (proj2 HM) Hd) as H.
    destruct (edivsteps 62 (eta, F, G)) as [[eta1 f1] g1].
    unfold dst_e, dst_f, dst_g in *; cbn [fst snd] in *. subst F' G'. exact H.
  - rewrite EF, EG, (mi7_edivsteps_gcd M) by (try apply HM; assumption). exact Hgcd.
  - apply mi7_cong_iff; [assumption|].
    apply (mi7_odd_divide_pow2 M _ 62 Hodd); [lia|].
    exists (kd' * X + u * kd + v * ke).
    replace (2 ^ 62 * (D' * X - F')) with ((2 ^ 62 * D') * X - 2 ^ 62 * F') by ring.
    replace (2 ^ 62 * D') with (kd' * M + (u * D + v * E)) by lia.
    rewrite HF'.
    replace ((kd' * M + (u * D + v * E)) * X - (u * F + v * G))
      with (kd' * M * X + u * (D * X - F) + v * (E * X - G)) by ring.
    rewrite HD, HE. ring.
  - apply mi7_cong_iff; [assumption|].
    apply (mi7_odd_divide_pow2 M _ 62 Hodd); [lia|].
    exists (ke' * X + q * kd + r * ke).
    replace (2 ^ 62 * (E' * X - G')) with ((2 ^ 62 * E') * X - 2 ^ 62 * G') by ring.
    replace (2 ^ 62 * E') with (ke' * M + (q * D + r * E)) by lia.
    rewrite HG'.
    replace ((ke' * M + (q * D + r * E)) * X - (q * F + r * G))
      with (ke' * M * X + q * (D * X - F) + r * (E * X - G)) by ring.
    rewrite HD, HE. ring.
  - destruct (H0 HX) as (HFM & HG0 & HDM).
    destruct (mi7_edivsteps_g0 62 (eta, F, G) HG0) as [Hf Hg]. unfold dst_f at 2 in Hf.
    cbn [fst snd] in Hf. lia.
  - destruct (H0 HX) as (HFM & HG0 & HDM).
    destruct (mi7_edivsteps_g0 62 (eta, F, G) HG0) as [Hf Hg]. lia.
  - destruct (H0 HX) as (HFM & HG0 & HDM).
    destruct (mi7_edivsteps_g0 62 (eta, F, G) HG0) as [Hf Hg]. unfold dst_f at 2 in Hf.
    cbn [fst snd] in Hf.
    assert (u = 2^62) as Hu.
    { apply (Z.mul_reg_r _ _ M HM0). rewrite Hf, HG0, HFM in HF. lia. }
    assert (v = 0) as Hv by lia.
    apply Z.mod_divide in HDM; [|assumption]. destruct HDM as [k Hk].
    apply Z.mod_divide; [assumption|].
    apply (mi7_odd_divide_pow2 M _ 62 Hodd); [lia|].
    exists (kd' + 2^62 * k).
    replace (2 ^ 62 * D') with (kd' * M + (u * D + v * E)) by lia.
    rewrite Hu, Hv, Hk. ring.
Qed.

(** The bounds of eta at the head of the loop, when g is not 0. *)
Lemma mi7_inv_eta : forall M X eta F G D E, M < 2^521 ->
  mi7_inv M X eta F G D E -> G <> 0 -> -521 <= eta <= 520.
Proof.
  intros M X eta F G D E HM (Hd & _) HG. split.
  - apply (mi7_dinv_eta_lower M (eta, F, G)); assumption.
  - apply Hd.
Qed.

Lemma mi7_inv_odd : forall M X eta F G D E, mi7_inv M X eta F G D E -> Z.odd F = true.
Proof. intros M X eta F G D E (Hd & _). apply Hd. Qed.

(** The range of f and g after the divsteps. *)
Lemma mi7_range_step : forall B eta F G, - B <= F < B -> - B <= G < B ->
  - B <= dst_f (edivsteps 62 (eta, F, G)) < B /\ - B <= dst_g (edivsteps 62 (eta, F, G)) < B.
Proof.
  intros B eta F G HF HG. apply (mi7_drange_steps B 62 (eta, F, G)). split; assumption.
Qed.

(** What the update of f and g needs: the divisions by 2^62 are exact, and the results are in
    range. *)
Lemma mi7_fg_pre : forall B eta F G u v q r, - B <= F < B -> - B <= G < B ->
  u * F + v * G = 2^62 * dst_f (edivsteps 62 (eta, F, G)) ->
  q * F + r * G = 2^62 * dst_g (edivsteps 62 (eta, F, G)) ->
  (2^62 | u * F + v * G) /\ (2^62 | q * F + r * G) /\
  - 2^62 * B <= u * F + v * G < 2^62 * B /\ - 2^62 * B <= q * F + r * G < 2^62 * B.
Proof.
  intros B eta F G u v q r HF HG Hf Hg.
  destruct (mi7_range_step B eta F G HF HG) as [Hf' Hg']. rewrite Hf, Hg.
  split; [apply Z.divide_factor_l|]. split; [apply Z.divide_factor_l|]. lia.
Qed.

(** One iteration of the loop, before the test for g = 0 and the reduction of [len]. *)
Lemma mi7_loop_step : forall M X B eta F G D E u v q r eta' F' G' D' E',
  3 <= M < 2^521 -> Z.odd M = true ->
  mi7_inv M X eta F G D E -> - B <= F < B -> - B <= G < B ->
  Z.abs u + Z.abs v <= 2^62 ->
  u * F + v * G = 2^62 * dst_f (edivsteps 62 (eta, F, G)) ->
  q * F + r * G = 2^62 * dst_g (edivsteps 62 (eta, F, G)) ->
  eta' = dst_e (edivsteps 62 (eta, F, G)) ->
  2^62 * F' = u * F + v * G ->
  2^62 * G' = q * F + r * G ->
  (2^62 * D') mod M = (u * D + v * E) mod M ->
  (2^62 * E') mod M = (q * D + r * E) mod M ->
  mi7_inv M X eta' F' G' D' E' /\ - B <= F' < B /\ - B <= G' < B.
Proof.
  intros M X B eta F G D E u v q r eta' F' G' D' E' HM Hodd Hinv HF HG Huv Hf Hg -> HF' HG'
         HD' HE'.
  destruct (mi7_inv_step M X eta F G D E u v q r F' G' D' E' HM Hodd Hinv Huv Hf Hg HF' HG'
              HD' HE') as (-> & -> & H).
  split; [exact H|]. apply mi7_range_step; assumption.
Qed.

(** The result: when g = 0, D or -D (for a negative f) modulo M is the inverse of X. *)
Lemma mi7_inv_final : forall M X eta F D E sign,
  3 <= M -> 0 <= X < M -> (X <> 0 -> Z.gcd X M = 1) ->
  mi7_inv M X eta F 0 D E ->
  (sign < 0 <-> F < 0) ->
  let R := (if sign <? 0 then - D else D) mod M in
  0 <= R < M /\ (X = 0 -> R = 0) /\ (X <> 0 -> (R * X) mod M = 1).
Proof.
  intros M X eta F D E sign HM HX Hcop (Hd & Hgcd & HD & _ & H0) Hsign R.
  assert (M <> 0) as HM0 by lia.
  split; [apply Z.mod_pos_bound; lia|]. split.
  - intro HX0. destruct (H0 HX0) as (HFM & _ & HDM). subst R.
    destruct (sign <? 0) eqn:Hs; [apply Z.ltb_lt in Hs; lia | exact HDM].
  - intro HX0. specialize (Hcop HX0).
    rewrite Z.gcd_0_r, (Z.gcd_comm M X), Hcop in Hgcd.
    subst R. rewrite Z.mul_mod_idemp_l by assumption.
    apply mi7_cong_iff in HD; [|assumption]. destruct HD as [k Hk].
    transitivity (1 mod M); [|apply Z.mod_small; lia].
    apply mi7_cong_iff; [assumption|].
    destruct (sign <? 0) eqn:Hs; [apply Z.ltb_lt in Hs | apply Z.ltb_ge in Hs].
    + exists (- k). lia.
    + exists k. lia.
Qed.

(** ** Limbs in radix 2^62 *)

(** The value of a list of limbs ([s62_val] of spec_modinv_inner.v is the same term). *)
Definition mi7_s62 (l : list Z) : Z := fold_right (fun a acc => a + 2^62 * acc) 0 l.

Lemma mi7_s62_cons : forall a l, mi7_s62 (a :: l) = a + 2^62 * mi7_s62 l.
Proof. reflexivity. Qed.

Lemma mi7_s62_zero : forall l, Forall (fun a => a = 0) l -> mi7_s62 l = 0.
Proof.
  induction l as [|a l IH]; intro H; [reflexivity|].
  inversion H; subst. rewrite mi7_s62_cons, IH by assumption. reflexivity.
Qed.

(** With all limbs but the top one in [0, 2^62), and a top limb [t] in [-2^62, 2^62): *)

(** the value is 0 only if all limbs are 0, *)
Lemma mi7_s62_zero_inv : forall l t, Forall (fun a => 0 <= a < 2^62) l -> - 2^62 <= t < 2^62 ->
  mi7_s62 (l ++ [t]) = 0 -> Forall (fun a => a = 0) (l ++ [t]).
Proof.
  induction l as [|a l IH]; intros t Hl Ht H; cbn [app] in *.
  - rewrite mi7_s62_cons in H. cbn in H. constructor; [lia | constructor].
  - inversion Hl; subst. rewrite mi7_s62_cons in H.
    assert (a = 0 /\ mi7_s62 (l ++ [t]) = 0) as [-> H'] by lia.
    constructor; [reflexivity|]. apply IH; assumption.
Qed.

(** the sign is the sign of the top limb, *)
Lemma mi7_s62_sign : forall l t, Forall (fun a => 0 <= a < 2^62) l ->
  (mi7_s62 (l ++ [t]) < 0 <-> t < 0).
Proof.
  induction l as [|a l IH]; intros t Hl; cbn [app].
  - rewrite mi7_s62_cons. cbn. lia.
  - inversion Hl; subst. rewrite mi7_s62_cons. specialize (IH t H2). lia.
Qed.

(** and the value is in [-2^(62 n), 2^(62 n)) for n limbs. *)
Lemma mi7_s62_range : forall l t, Forall (fun a => 0 <= a < 2^62) l -> - 2^62 <= t < 2^62 ->
  - 2^(62 * (Z.of_nat (length l) + 1)) <= mi7_s62 (l ++ [t])
  < 2^(62 * (Z.of_nat (length l) + 1)).
Proof.
  induction l as [|a l IH]; intros t Hl Ht; cbn [app].
  - rewrite mi7_s62_cons. cbn. lia.
  - inversion Hl; subst. rewrite mi7_s62_cons. specialize (IH t H2 Ht).
    cbn [length]. rewrite Nat2Z.inj_succ.
    replace (62 * (Z.succ (Z.of_nat (length l)) + 1))
      with (62 + 62 * (Z.of_nat (length l) + 1)) by lia.
    rewrite Z.pow_add_r by lia. lia.
Qed.

(** The low 62 bits are those of limb 0. *)
Lemma mi7_s62_mod : forall a l, mi7_s62 (a :: l) mod 2^62 = a mod 2^62.
Proof.
  intros. rewrite mi7_s62_cons, Z.mul_comm. apply Z.mod_add. lia.
Qed.

(** Dropping a top limb [t] after adding it to the limb below. *)
Lemma mi7_s62_reduce : forall l a t, mi7_s62 (l ++ [a; t]) = mi7_s62 (l ++ [a + 2^62 * t]).
Proof.
  induction l as [|b l IH]; intros a t; cbn [app].
  - unfold mi7_s62, fold_right. ring.
  - rewrite !mi7_s62_cons, IH. reflexivity.
Qed.

(** ** 64-bit words *)

(** [a | (t << 62)] for a top limb [t] that is 0 or -1 (as integers: lor with 0 or -2^62). *)
Lemma mi7_lor_top : forall a, 0 <= a < 2^62 -> Z.lor a (- 2^62) = a - 2^62.
Proof.
  intros a Ha.
  assert (Z.land a (- 2^62) = 0) as Hland.
  { change (- 2^62) with (Z.lnot (Z.ones 62)).
    rewrite <- Z.ldiff_land, Z.ldiff_ones_r by lia.
    rewrite Z.shiftr_div_pow2, Z.div_small by lia. reflexivity. }
  pose proof (Z.add_lor_land a (- 2^62)) as H. rewrite Hland in H. lia.
Qed.
