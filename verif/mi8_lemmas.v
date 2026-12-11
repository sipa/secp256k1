(** The mathematics of secp256k1_modinv64_521 (src/modinv64_impl.h): facts about the divsteps
    on integers, the invariant of the loop of that function, and what it gives at the end.
    Nothing here depends on C or on Verifiable C. *)
From Stdlib Require Import ZArith Lia List Bool.
Require Import fv521.divstep fv521.Fe.
Import ListNotations.
Local Open Scope Z_scope.

(** ** Congruences *)

Lemma eqm_divide : forall M a b, M <> 0 -> (a mod M = b mod M <-> (M | a - b)).
Proof.
  intros M a b HM. split.
  - intro H. exists (a / M - b / M).
    pose proof (Z.div_mod a M HM). pose proof (Z.div_mod b M HM). lia.
  - intros [k Hk]. replace a with (b + k * M) by lia. apply Z.mod_add. exact HM.
Qed.

Lemma odd_gcd_2 : forall M, Z.odd M = true -> Z.gcd M 2 = 1.
Proof.
  intros M HM.
  pose proof (Z.gcd_nonneg M 2) as Hnn.
  pose proof (Z.gcd_divide_l M 2) as [a Ha].
  pose proof (Z.gcd_divide_r M 2) as Hr.
  assert (Hle : Z.gcd M 2 <= 2) by (apply Z.divide_pos_le; [lia | exact Hr]).
  destruct Hr as [b Hb].
  pose proof (Zmod_odd M) as Hm. rewrite HM in Hm.
  assert (Hc : Z.gcd M 2 = 0 \/ Z.gcd M 2 = 1 \/ Z.gcd M 2 = 2) by lia.
  destruct Hc as [Hc | [Hc | Hc]]; [rewrite Hc in Hb; lia | exact Hc |].
  rewrite Hc in Ha. exfalso. revert Hm. rewrite Ha. rewrite Z.mod_mul by lia. discriminate.
Qed.

(** An odd [M] that divides [2^k * x] divides [x]. *)
Lemma odd_cancel_pow2 : forall M k x, Z.odd M = true -> 0 <= k -> (M | 2^k * x) -> (M | x).
Proof.
  intros M k x HM Hk H. apply (Z.gauss M (2^k) x H).
  apply Z.coprime_pow_r; [exact Hk|]. apply odd_gcd_2. exact HM.
Qed.

(** ** One divstep *)

Lemma hdivstep_spec : forall zeta f g, Z.odd f = true ->
  exists zeta' f' g', hdivstep (zeta, f, g) = (zeta', f', g') /\
    Z.odd f' = true /\ Z.abs zeta' <= Z.abs zeta + 2 /\
    ((f' = g /\ 2 * g' = g - f) \/ (f' = f /\ 2 * g' = g + f) \/ (f' = f /\ 2 * g' = g)).
Proof.
  intros zeta f g Hf. unfold hdivstep.
  pose proof (Zmod_odd f) as Hf2. rewrite Hf in Hf2.
  pose proof (Zmod_odd g) as Hg2.
  destruct (Z.odd g) eqn:Hog.
  - destruct (zeta <? 0); cbn [andb].
    + eexists _, _, _. split; [reflexivity|]. split; [exact Hog|]. split; [lia|].
      left. split; [reflexivity|]. Z.div_mod_to_equations. lia.
    + eexists _, _, _. split; [reflexivity|]. split; [exact Hf|]. split; [lia|].
      right. left. split; [reflexivity|]. rewrite Hg2. Z.div_mod_to_equations. lia.
  - rewrite andb_false_r.
    eexists _, _, _. split; [reflexivity|]. split; [exact Hf|]. split; [lia|].
    right. right. split; [reflexivity|]. rewrite Hg2. Z.div_mod_to_equations. lia.
Qed.

(** ** Many divsteps *)

Lemma hdivsteps_S : forall n s, hdivsteps (S n) s = hdivstep (hdivsteps n s).
Proof. reflexivity. Qed.

Lemma hdivsteps_add : forall a b s, hdivsteps (a + b) s = hdivsteps a (hdivsteps b s).
Proof. intros. unfold hdivsteps. apply Nat.iter_add. Qed.

(** What [n] divsteps from (-1, M, X) keep: f is odd, the counter grows by at most 2 in each
    step, f and g stay in [-M, M], a common divisor of f and g is one of M and X, and for X = 0
    nothing changes but the counter. *)
Definition dgood (M X : Z) (n : Z) (s : dstate) : Prop :=
  Z.odd (dst_f s) = true /\ Z.abs (dst_e s) <= 1 + 2 * n /\
  Z.abs (dst_f s) <= M /\ Z.abs (dst_g s) <= M /\
  (forall c, (c | dst_f s) -> (c | dst_g s) -> (c | M) /\ (c | X)) /\
  (X = 0 -> dst_f s = M /\ dst_g s = 0).

Lemma dgood_step : forall M X n s, dgood M X n s -> dgood M X (n + 1) (hdivstep s).
Proof.
  intros M X n [[zeta f] g] (Hodd & Hz & Hf & Hg & Hdiv & H0).
  unfold dst_e, dst_f, dst_g in *; cbn [fst snd] in *.
  destruct (hdivstep_spec zeta f g Hodd) as (zeta' & f' & g' & -> & Hodd' & Hz' & Hc).
  unfold dgood, dst_e, dst_f, dst_g; cbn [fst snd]. split; [exact Hodd'|]. split; [lia|]. split; [lia|]. split; [lia|]. split.
  - intros c Hcf Hcg. apply Hdiv.
    + destruct Hc as [[-> E] | [[-> E] | [-> E]]]; [|exact Hcf|exact Hcf].
      replace f with (g - 2 * g') by lia.
      apply Z.divide_sub_r; [exact Hcf|]. apply Z.divide_mul_r. exact Hcg.
    + destruct Hc as [[-> E] | [[-> E] | [-> E]]]; [exact Hcf| |].
      * replace g with (2 * g' - f) by lia.
        apply Z.divide_sub_r; [|exact Hcf]. apply Z.divide_mul_r. exact Hcg.
      * rewrite <- E. apply Z.divide_mul_r. exact Hcg.
  - intro HX. destruct (H0 HX) as [-> ->].
    destruct Hc as [[-> E'] | [[-> E'] | [-> E']]].
    + discriminate Hodd'.
    + pose proof (Zmod_odd M) as Hm. rewrite Hodd in Hm. exfalso.
      revert Hm. replace M with (g' * 2) by lia. rewrite Z.mod_mul by lia. discriminate.
    + split; [reflexivity | lia].
Qed.

Lemma dgood_init : forall M X, Z.odd M = true -> 0 <= X < M -> dgood M X 0 (-1, M, X).
Proof.
  intros M X HM HX. unfold dgood, dst_e, dst_f, dst_g; cbn [fst snd].
  split; [exact HM|]. split; [lia|]. split; [lia|]. split; [lia|]. split; [auto|].
  intros ->. auto.
Qed.

Lemma hdivsteps_good : forall M X n, Z.odd M = true -> 0 <= X < M ->
  dgood M X (Z.of_nat n) (hdivsteps n (-1, M, X)).
Proof.
  intros M X n HM HX. induction n as [|n IH].
  - apply dgood_init; assumption.
  - rewrite hdivsteps_S, Nat2Z.inj_succ. apply dgood_step. exact IH.
Qed.

(** ** The invariant of the loop of secp256k1_modinv64_521

    After [i] iterations: [zeta], [F], [G] are the state after [61 i] divsteps from
    (-1, M, X), and [D], [E] are such that D X = F and E X = G modulo M. For X = 0, D stays
    0 modulo M. *)
Definition mi_inv (M X : Z) (i : Z) (zeta D E F G : Z) : Prop :=
  hdivsteps (Z.to_nat (61 * i)) (-1, M, X) = (zeta, F, G) /\
  (D * X) mod M = F mod M /\ (E * X) mod M = G mod M /\
  (X = 0 -> D mod M = 0).

Lemma mi_inv_init : forall M X, 0 < M -> mi_inv M X 0 (-1) 0 1 M X.
Proof.
  intros M X HM. unfold mi_inv. split; [reflexivity|]. split.
  - rewrite Z.mul_0_l, Z.mod_same by lia. apply Z.mod_0_l. lia.
  - split; [rewrite Z.mul_1_l; reflexivity|]. intros _. apply Z.mod_0_l. lia.
Qed.

Lemma mi_inv_good : forall M X i zeta D E F G, Z.odd M = true -> 0 <= X < M -> 0 <= i ->
  mi_inv M X i zeta D E F G -> dgood M X (61 * i) (zeta, F, G).
Proof.
  intros M X i zeta D E F G HM HX Hi (Hs & _).
  rewrite <- Hs. rewrite <- (Z2Nat.id (61 * i)) at 1 by lia. apply hdivsteps_good; assumption.
Qed.

(** What the calls in the loop body need. *)
Lemma mi_inv_facts : forall M X i zeta D E F G, Z.odd M = true -> 0 <= X < M -> 0 <= i ->
  mi_inv M X i zeta D E F G ->
  Z.odd F = true /\ Z.abs zeta <= 1 + 122 * i /\ Z.abs F <= M /\ Z.abs G <= M.
Proof.
  intros M X i zeta D E F G HM HX Hi H.
  destruct (mi_inv_good _ _ _ _ _ _ _ _ HM HX Hi H) as (Ho & Hz & Hf & Hg & _).
  unfold dst_e, dst_f, dst_g in *; cbn [fst snd] in *. repeat split; try assumption; lia.
Qed.

(** The state after the next 61 divsteps. *)
Lemma mi_inv_next : forall M X i zeta D E F G, Z.odd M = true -> 0 <= X < M -> 0 <= i ->
  mi_inv M X i zeta D E F G ->
  hdivsteps (Z.to_nat (61 * (i + 1))) (-1, M, X) = hdivsteps 61 (zeta, F, G) /\
  Z.abs (dst_f (hdivsteps 61 (zeta, F, G))) <= M /\
  Z.abs (dst_g (hdivsteps 61 (zeta, F, G))) <= M.
Proof.
  intros M X i zeta D E F G HM HX Hi (Hs & _).
  assert (E1 : hdivsteps (Z.to_nat (61 * (i + 1))) (-1, M, X) = hdivsteps 61 (zeta, F, G)).
  { replace (61 * (i + 1)) with (61 + 61 * i) by ring.
    rewrite Z2Nat.inj_add by lia. change (Z.to_nat 61) with 61%nat.
    rewrite hdivsteps_add, Hs. reflexivity. }
  split; [exact E1|]. rewrite <- E1.
  destruct (hdivsteps_good M X (Z.to_nat (61 * (i + 1))) HM HX) as (_ & _ & Hf & Hg & _).
  split; assumption.
Qed.

(** The algebra of one iteration, for D X = F and E X = G modulo M. *)
Lemma step_identity : forall c M X D E F G u v D' F' kd ke kd',
  D * X - F = kd * M -> E * X - G = ke * M ->
  c * D' - (u * D + v * E) = kd' * M -> c * F' = u * F + v * G ->
  c * (D' * X - F') = (kd' * X + u * kd + v * ke) * M.
Proof.
  intros c M X D E F G u v D' F' kd ke kd' H1 H2 H3 H4.
  replace (c * (D' * X - F'))
    with ((c * D' - (u * D + v * E)) * X + u * (D * X - F) + v * (E * X - G)
          + (u * F + v * G - c * F')) by ring.
  rewrite H3, H1, H2, H4. ring.
Qed.

(** One iteration: the matrix (u, v; q, r) of 61 divsteps maps (F, G) to 2^62 (F', G')
    exactly and (D, E) to 2^62 (D', E') modulo M. *)
Lemma mi_inv_step : forall M X i zeta D E F G u v q r D' E' F' G',
  Z.odd M = true -> 0 <= X < M -> 0 <= i ->
  mi_inv M X i zeta D E F G ->
  Z.abs u + Z.abs v <= 2^62 ->
  u * F + v * G = 2^62 * dst_f (hdivsteps 61 (zeta, F, G)) ->
  q * F + r * G = 2^62 * dst_g (hdivsteps 61 (zeta, F, G)) ->
  2^62 * F' = u * F + v * G ->
  2^62 * G' = q * F + r * G ->
  (2^62 * D') mod M = (u * D + v * E) mod M ->
  (2^62 * E') mod M = (q * D + r * E) mod M ->
  mi_inv M X (i + 1) (dst_e (hdivsteps 61 (zeta, F, G))) D' E' F' G'.
Proof.
  intros M X i zeta D E F G u v q r D' E' F' G' HM HX Hi Hinv Huv Hf Hg HF' HG' HD' HE'.
  assert (HM0 : M <> 0) by lia.
  destruct (mi_inv_next _ _ _ _ _ _ _ _ HM HX Hi Hinv) as (Hnext & _).
  pose proof (mi_inv_good _ _ _ _ _ _ _ _ HM HX Hi Hinv) as (_ & _ & _ & _ & _ & H0).
  unfold dst_f, dst_g in H0; cbn [fst snd] in H0.
  destruct Hinv as (Hs & HDX & HEX & HD0).
  assert (HF'' : F' = dst_f (hdivsteps 61 (zeta, F, G))) by lia.
  assert (HG'' : G' = dst_g (hdivsteps 61 (zeta, F, G))) by lia.
  apply (eqm_divide M) in HDX, HEX, HD', HE'; try exact HM0.
  destruct HDX as [kd HDX]. destruct HEX as [ke HEX].
  destruct HD' as [kd' HD']. destruct HE' as [ke' HE'].
  unfold mi_inv. split; [|split; [|split]].
  - rewrite Hnext, HF'', HG''. destruct (hdivsteps 61 (zeta, F, G)) as [[a b] c]. reflexivity.
  - apply eqm_divide; [exact HM0|]. apply (odd_cancel_pow2 M 62); [exact HM | lia |].
    exists (kd' * X + u * kd + v * ke).
    apply (step_identity _ _ _ _ _ _ _ _ _ _ _ _ _ _ HDX HEX HD' HF').
  - apply eqm_divide; [exact HM0|]. apply (odd_cancel_pow2 M 62); [exact HM | lia |].
    exists (ke' * X + q * kd + r * ke).
    apply (step_identity _ _ _ _ _ _ _ _ _ _ _ _ _ _ HDX HEX HE' HG').
  - intro HX0. destruct (H0 HX0) as [-> ->].
    specialize (HD0 HX0). apply Z.mod_divide in HD0; [|exact HM0]. destruct HD0 as [k0 HD0].
    (* F' = M: for X = 0 the divsteps do not change f *)
    assert (HF'M : F' = M).
    { rewrite HF''. rewrite <- Hnext.
      destruct (hdivsteps_good M X (Z.to_nat (61 * (i + 1))) HM HX) as (_ & _ & _ & _ & _ & H0').
      apply (H0' HX0). }
    assert (Hu : u = 2^62).
    { apply (Z.mul_cancel_r _ _ M HM0). lia. }
    assert (Hv : v = 0) by lia.
    apply Z.mod_divide; [exact HM0|]. apply (odd_cancel_pow2 M 62); [exact HM | lia |].
    exists (kd' + u * k0). rewrite Hv, HD0 in HD'. lia.
Qed.

(** After 20 iterations: g = 0 (this is the premise [hdivsteps_converge]), f is 1 or -1
    unless X = 0, and D or -D is the inverse of X. [sign] has the sign of F. *)
Lemma mi_inv_final : hdivsteps_converge ->
  forall M X zeta D E F G sign,
  Z.odd M = true -> 3 <= M < 2^521 -> 0 <= X < M -> (X <> 0 -> Z.gcd X M = 1) ->
  mi_inv M X 20 zeta D E F G ->
  (sign <? 0) = (F <? 0) ->
  let R := (if sign <? 0 then - D else D) mod M in
  0 <= R < M /\ (X = 0 -> R = 0) /\ (X <> 0 -> (R * X) mod M = 1).
Proof.
  intros Hconv M X zeta D E F G sign HM HM3 HX Hgcd Hinv Hsign R.
  assert (HM0 : M <> 0) by lia.
  assert (H20 : 0 <= 20) by lia.
  pose proof (mi_inv_good _ _ _ _ _ _ _ _ HM HX H20 Hinv) as (_ & _ & _ & _ & Hdiv & _).
  unfold dst_f, dst_g in Hdiv; cbn [fst snd] in Hdiv.
  destruct Hinv as (Hs & HDX & _ & HD0).
  assert (HG : G = 0).
  { assert (HM521 : M < 2^521) by lia. pose proof (Hconv M X HM HX HM521) as Hc.
    change (Z.to_nat (61 * 20)) with 1220%nat in Hs. rewrite Hs in Hc. exact Hc. }
  subst G.
  split; [apply Z.mod_pos_bound; lia|]. split.
  - intro HX0. specialize (HD0 HX0). subst R.
    destruct (sign <? 0); [|exact HD0].
    apply Z.mod_divide; [exact HM0|]. apply Z.mod_divide in HD0; [|exact HM0].
    apply Z.divide_opp_r. exact HD0.
  - intro HX0. specialize (Hgcd HX0).
    destruct (Hdiv F (Z.divide_refl F) (Z.divide_0_r F)) as [HFM HFX].
    assert (HF1 : (F | 1)) by (rewrite <- Hgcd; apply Z.gcd_greatest; assumption).
    apply Z.divide_1_r in HF1.
    apply (eqm_divide M) in HDX; [|exact HM0]. destruct HDX as [k Hk].
    subst R. rewrite Z.mul_mod_idemp_l by exact HM0.
    transitivity (1 mod M); [|apply Z.mod_small; lia].
    apply eqm_divide; [exact HM0|].
    destruct HF1 as [-> | ->]; rewrite Hsign.
    + change (1 <? 0) with false. cbv iota. exists k. lia.
    + change (- (1) <? 0) with true. cbv iota. exists (- k). lia.
Qed.

(** ** Limbs *)

Lemma signed62_val_mod : forall a0 a1 a2 a3 a4 a5 a6 a7 a8,
  signed62_val [a0; a1; a2; a3; a4; a5; a6; a7; a8] mod 2^62 = a0 mod 2^62.
Proof.
  intros. unfold signed62_val.
  replace (a0 + 2^62 * a1 + 2^124 * a2 + 2^186 * a3 + 2^248 * a4 + 2^310 * a5 + 2^372 * a6
           + 2^434 * a7 + 2^496 * a8)
    with (a0 + (a1 + 2^62 * a2 + 2^124 * a3 + 2^186 * a4 + 2^248 * a5 + 2^310 * a6
                + 2^372 * a7 + 2^434 * a8) * 2^62) by ring.
  apply Z.mod_add. lia.
Qed.

(** With the lower limbs in [0, 2^62), the top limb has the sign of the value. *)
Lemma signed62_val_sign : forall a0 a1 a2 a3 a4 a5 a6 a7 a8,
  0 <= a0 < 2^62 -> 0 <= a1 < 2^62 -> 0 <= a2 < 2^62 -> 0 <= a3 < 2^62 ->
  0 <= a4 < 2^62 -> 0 <= a5 < 2^62 -> 0 <= a6 < 2^62 -> 0 <= a7 < 2^62 ->
  (a8 <? 0) = (signed62_val [a0; a1; a2; a3; a4; a5; a6; a7; a8] <? 0).
Proof.
  intros. unfold signed62_val.
  destruct (Z.ltb_spec a8 0); symmetry; [apply Z.ltb_lt | apply Z.ltb_ge]; lia.
Qed.

(** The range that secp256k1_modinv64_521_update_fg_62 needs for 2^62 times the new f or g. *)
Lemma fg_range : forall M a b, Z.abs b <= M -> M < 2^521 -> a = 2^62 * b ->
  - 2^62 * 2^(62 * 9) <= a < 2^62 * 2^(62 * 9).
Proof. intros M a b Hb HM ->. change (62 * 9) with 558. lia. Qed.
