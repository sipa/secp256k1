(** The loop of secp256k1_modinv64_521_divsteps_61 (src/modinv64_impl.h) on integers: its
    invariant, and that one iteration of the C code, written in the operations of Word.v,
    maintains it. *)
From Stdlib Require Import ZArith Lia Bool.
Require Import fv521.Word fv521.word_lemmas fv521.divstep.
Local Open Scope Z_scope.

(** ** Congruences, as divisibility of the difference *)

Lemma dvd_refl : forall m a, (m | a - a).
Proof. intros. rewrite Z.sub_diag. apply Z.divide_0_r. Qed.

Lemma dvd_trans : forall m a b c, (m | a - b) -> (m | b - c) -> (m | a - c).
Proof.
  intros m a b c H1 H2. replace (a - c) with ((a - b) + (b - c)) by ring.
  apply Z.divide_add_r; assumption.
Qed.

(** From a congruence modulo 2^64, which is what lia proves about wrapped results. *)
Lemma dvd64_of_mod : forall a b, a mod 2^64 = b mod 2^64 -> (2^64 | a - b).
Proof.
  intros a b H. apply Z.cong_iff_ex in H. destruct H as [t H]. exists t. exact H.
Qed.

Lemma mod_of_dvd64 : forall a b, (2^64 | a - b) -> a mod 2^64 = b mod 2^64.
Proof. intros a b [t H]. apply Z.cong_iff_ex. exists t. exact H. Qed.

Lemma dvd_weaken : forall k m a b, (k | m) -> (m | a - b) -> (k | a - b).
Proof. intros k m a b Hk H. eapply Z.divide_trans; eassumption. Qed.

Lemma pow2_dvd_64 : forall k, 0 <= k <= 64 -> (2^k | 2^64).
Proof.
  intros k Hk. exists (2^(64 - k)). rewrite <- Z.pow_add_r by lia. f_equal. lia.
Qed.

Lemma dvd_half : forall P a b, (2 * P | a - b) -> Z.even b = true -> (P | a / 2 - b / 2).
Proof.
  intros P a b [t Ht] Hb. exists t.
  pose proof (Zmod_even b) as Eb. rewrite Hb in Eb.
  assert (Et : a = b + 2 * (t * P)) by lia.
  Z.to_euclidean_division_equations. lia.
Qed.

Lemma dvd_parity : forall P a b, (2 * P | a - b) -> Z.odd a = Z.odd b.
Proof.
  intros P a b [t Ht].
  pose proof (Zmod_odd a) as Ea. pose proof (Zmod_odd b) as Eb.
  assert (Et : a = b + 2 * (t * P)) by lia.
  destruct (Z.odd a), (Z.odd b); try reflexivity; exfalso;
    Z.to_euclidean_division_equations; lia.
Qed.

Lemma dvd_via64 : forall P a a' b, (P | 2^64) ->
  a mod 2^64 = a' mod 2^64 -> (P | a' - b) -> (P | a - b).
Proof.
  intros P a a' b HP Ha Hb. apply dvd_trans with a'; [|exact Hb].
  apply dvd_weaken with (2^64); [exact HP | apply dvd64_of_mod; exact Ha].
Qed.

Lemma half_exact : forall x, Z.even x = true -> 2 * (x / 2) = x.
Proof.
  intros x H. pose proof (Zmod_even x) as E. rewrite H in E.
  Z.to_euclidean_division_equations; lia.
Qed.

(** Congruences modulo 2^64 between wrapped results. *)
Ltac m64 := Z.to_euclidean_division_equations; lia.
Ltac d64 := apply dvd64_of_mod; m64.

(** ** The masks *)

Lemma mask_sign : forall z, - 2^63 <= z < 2^63 -> Z.shiftr z 63 = if z <? 0 then -1 else 0.
Proof.
  intros z Hz. rewrite Z.shiftr_div_pow2 by lia.
  destruct (z <? 0) eqn:E; [apply Z.ltb_lt in E | apply Z.ltb_ge in E];
    Z.to_euclidean_division_equations; lia.
Qed.

Lemma mask_low : forall g, - Z.land g 1 = if Z.odd g then -1 else 0.
Proof.
  intro g. change 1 with (2^1 - 1) at 1. rewrite land_ones by lia. change (2^1) with 2.
  rewrite Zmod_odd. destruct (Z.odd g); reflexivity.
Qed.

Lemma lxor_m1 : forall x, Z.lxor x (-1) = - x - 1.
Proof. intro x. rewrite Z.lxor_m1_r. unfold Z.lnot. lia. Qed.

(** ** The invariant *)

(** After [n] iterations: [zc] is the zeta of the state after [n] divsteps from
    [(zeta, f, g)]; the uint64_t variables f and g hold [fc] and [gc] modulo 2^64, which agree
    with the f and g of that state in the low [62 - n] bits; u, v, q, r hold [uc], [vc], [qc],
    [rc] modulo 2^64, congruent to the entries of the matrix that maps [(f, g)] to 2^(n+1)
    times the state. *)
Definition inv61 (zeta f g n zc fc gc uc vc qc rc : Z) : Prop :=
  let st := hdivsteps (Z.to_nat n) (zeta, f, g) in
  zc = dst_e st /\ - 2^30 - n <= zc <= 2^30 + n /\
  Z.odd (dst_f st) = true /\
  (2^(62 - n) | fc - dst_f st) /\ (2^(62 - n) | gc - dst_g st) /\
  exists U V Q R,
    (2^64 | uc - U) /\ (2^64 | vc - V) /\ (2^64 | qc - Q) /\ (2^64 | rc - R) /\
    U * f + V * g = 2^(n + 1) * dst_f st /\ Q * f + R * g = 2^(n + 1) * dst_g st /\
    Z.abs U + Z.abs V <= 2^(n + 1) /\ Z.abs Q + Z.abs R <= 2^(n + 1).

Lemma inv61_init : forall zeta f g f0 g0,
  - 2^30 <= zeta <= 2^30 -> Z.odd f = true ->
  f mod 2^62 = f0 mod 2^62 -> g mod 2^62 = g0 mod 2^62 ->
  inv61 zeta f g 0 zeta f0 g0 2 0 0 2.
Proof.
  intros zeta f g f0 g0 Hz Hf Hf0 Hg0. unfold inv61.
  change (hdivsteps (Z.to_nat 0) (zeta, f, g)) with (zeta, f, g).
  unfold dst_e, dst_f, dst_g, fst, snd.
  split; [reflexivity|]. split; [lia|]. split; [exact Hf|].
  split; [|split].
  - symmetry in Hf0. apply Z.cong_iff_ex in Hf0. destruct Hf0 as [t Ht]. exists t. exact Ht.
  - symmetry in Hg0. apply Z.cong_iff_ex in Hg0. destruct Hg0 as [t Ht]. exists t. exact Ht.
  - exists 2, 0, 0, 2. repeat split; try apply dvd_refl; lia.
Qed.

Lemma inv61_zeta_range : forall zeta f g n zc fc gc uc vc qc rc,
  0 <= n <= 61 -> inv61 zeta f g n zc fc gc uc vc qc rc -> - 2^63 <= zc < 2^63.
Proof. intros zeta f g n zc fc gc uc vc qc rc Hn (_ & H & _). lia. Qed.

(** One iteration of the loop. *)
Lemma inv61_step : forall zeta f g n zc fc gc uc vc qc rc,
  0 <= n < 61 ->
  inv61 zeta f g n zc fc gc uc vc qc rc ->
  let m1 := Z.shiftr zc 63 in
  let m2 := - Z.land gc 1 in
  let x := u64_sub (Z.lxor fc m1) m1 in
  let y := u64_sub (Z.lxor uc m1) m1 in
  let z := u64_sub (Z.lxor vc m1) m1 in
  let g1 := u64_add gc (Z.land x m2) in
  let q1 := u64_add qc (Z.land y m2) in
  let r1 := u64_add rc (Z.land z m2) in
  let m3 := Z.land m1 m2 in
  let f1 := u64_add fc (Z.land g1 m3) in
  let u1 := u64_add uc (Z.land q1 m3) in
  let v1 := u64_add vc (Z.land r1 m3) in
  inv61 zeta f g (n + 1) (Z.lxor zc m3 - 1) f1 (Z.shiftr g1 1) (Z.shiftl u1 1) (Z.shiftl v1 1)
        q1 r1.
Proof.
  intros zeta f g n zc fc gc uc vc qc rc Hn H.
  assert (Hzr : - 2^63 <= zc < 2^63) by (eapply inv61_zeta_range; [|exact H]; lia).
  unfold inv61 in *.
  replace (Z.to_nat (n + 1)) with (S (Z.to_nat n)) by lia.
  change (hdivsteps (S (Z.to_nat n)) (zeta, f, g))
    with (hdivstep (hdivsteps (Z.to_nat n) (zeta, f, g))).
  destruct (hdivsteps (Z.to_nat n) (zeta, f, g)) as [[Z0 F] G].
  unfold dst_e, dst_f, dst_g, fst, snd in H.
  destruct H as (-> & Hzb & HF & Hfc & Hgc & U & V & Q & R & HU & HV & HQ & HR & HUV & HQR &
                 BU & BQ).
  (* powers of two *)
  remember (2^(62 - (n + 1))) as P eqn:EP.
  assert (EP2 : 2^(62 - n) = 2 * P).
  { subst P. rewrite <- Z.pow_succ_r by lia. f_equal. lia. }
  rewrite EP2 in Hfc, Hgc.
  assert (HP64 : (2 * P | 2^64)) by (rewrite <- EP2; apply pow2_dvd_64; lia).
  remember (2^(n + 1)) as T eqn:ET.
  assert (ET2 : 2^(n + 1 + 1) = 2 * T).
  { subst T. rewrite <- Z.pow_succ_r by lia. f_equal. }
  rewrite ET2.
  (* parities *)
  assert (Og : Z.odd gc = Z.odd G) by (eapply dvd_parity; exact Hgc).
  pose proof (Zmod_odd F) as OF. rewrite HF in OF.
  pose proof (Zmod_odd G) as OG.
  apply mod_of_dvd64 in HU, HV, HQ, HR.
  (* the masks *)
  rewrite (mask_sign Z0 Hzr), (mask_low gc), Og.
  unfold hdivstep.
  destruct (Z0 <? 0) eqn:Ez; [apply Z.ltb_lt in Ez | apply Z.ltb_ge in Ez];
    destruct (Z.odd G) eqn:EG; cbv zeta; cbv beta iota delta [andb];
    rewrite ?lxor_m1, ?Z.lxor_0_r, ?Z.land_m1_r, ?Z.land_0_r, ?Z.land_0_l;
    unfold u64_add, u64_sub, dst_e, dst_f, dst_g, fst, snd;
    rewrite Z.shiftr_div_pow2, !Z.shiftl_mul_pow2 by lia;
    change (2^1) with 2.
  - (* zeta < 0, g odd: (f, g) := (g, (g - f) / 2) *)
    assert (Ev : Z.even (G - F) = true).
    { rewrite Z.even_sub, <- !Z.negb_odd, HF, EG. reflexivity. }
    pose proof (half_exact _ Ev) as Eh.
    split; [lia|]. split; [lia|]. split; [exact EG|]. split; [|split].
    + apply dvd_weaken with (2 * P); [exists 2; ring|].
      apply (dvd_via64 _ _ gc); [exact HP64 | m64 | exact Hgc].
    + apply dvd_half; [|exact Ev].
      apply (dvd_via64 _ _ (gc - fc)); [exact HP64 | m64 |].
      replace (gc - fc - (G - F)) with ((gc - G) - (fc - F)) by ring.
      apply Z.divide_sub_r; assumption.
    + exists (2 * Q), (2 * R), (Q - U), (R - V).
      split; [d64|]. split; [d64|]. split; [d64|]. split; [d64|].
      split; [|split; [|lia]].
      * replace (2 * Q * f + 2 * R * g) with (2 * (Q * f + R * g)) by ring.
        rewrite HQR. ring.
      * replace ((Q - U) * f + (R - V) * g) with ((Q * f + R * g) - (U * f + V * g)) by ring.
        rewrite HQR, HUV.
        replace (2 * T * ((G - F) / 2)) with (T * (2 * ((G - F) / 2))) by ring.
        rewrite Eh. ring.
  - (* zeta < 0, g even: g := g / 2 *)
    rewrite OG. replace (G + 0 * F) with G by ring.
    assert (Ev : Z.even G = true) by (rewrite <- Z.negb_odd, EG; reflexivity).
    pose proof (half_exact _ Ev) as Eh.
    split; [lia|]. split; [lia|]. split; [exact HF|]. split; [|split].
    + apply dvd_weaken with (2 * P); [exists 2; ring|].
      apply (dvd_via64 _ _ fc); [exact HP64 | m64 | exact Hfc].
    + apply dvd_half; [|exact Ev].
      apply (dvd_via64 _ _ gc); [exact HP64 | m64 | exact Hgc].
    + exists (2 * U), (2 * V), Q, R.
      split; [d64|]. split; [d64|]. split; [d64|]. split; [d64|].
      split; [|split; [|lia]].
      * replace (2 * U * f + 2 * V * g) with (2 * (U * f + V * g)) by ring.
        rewrite HUV. ring.
      * rewrite HQR. replace (2 * T * (G / 2)) with (T * (2 * (G / 2))) by ring.
        rewrite Eh. ring.
  - (* zeta >= 0, g odd: g := (g + f) / 2 *)
    rewrite OG, Z.mul_1_l.
    assert (Ev : Z.even (G + F) = true).
    { rewrite Z.even_add, <- !Z.negb_odd, HF, EG. reflexivity. }
    pose proof (half_exact _ Ev) as Eh.
    split; [lia|]. split; [lia|]. split; [exact HF|]. split; [|split].
    + apply dvd_weaken with (2 * P); [exists 2; ring|].
      apply (dvd_via64 _ _ fc); [exact HP64 | m64 | exact Hfc].
    + apply dvd_half; [|exact Ev].
      apply (dvd_via64 _ _ (gc + fc)); [exact HP64 | m64 |].
      replace (gc + fc - (G + F)) with ((gc - G) + (fc - F)) by ring.
      apply Z.divide_add_r; assumption.
    + exists (2 * U), (2 * V), (Q + U), (R + V).
      split; [d64|]. split; [d64|]. split; [d64|]. split; [d64|].
      split; [|split; [|lia]].
      * replace (2 * U * f + 2 * V * g) with (2 * (U * f + V * g)) by ring.
        rewrite HUV. ring.
      * replace ((Q + U) * f + (R + V) * g) with ((Q * f + R * g) + (U * f + V * g)) by ring.
        rewrite HQR, HUV.
        replace (2 * T * ((G + F) / 2)) with (T * (2 * ((G + F) / 2))) by ring.
        rewrite Eh. ring.
  - (* zeta >= 0, g even: g := g / 2 *)
    rewrite OG. replace (G + 0 * F) with G by ring.
    assert (Ev : Z.even G = true) by (rewrite <- Z.negb_odd, EG; reflexivity).
    pose proof (half_exact _ Ev) as Eh.
    split; [lia|]. split; [lia|]. split; [exact HF|]. split; [|split].
    + apply dvd_weaken with (2 * P); [exists 2; ring|].
      apply (dvd_via64 _ _ fc); [exact HP64 | m64 | exact Hfc].
    + apply dvd_half; [|exact Ev].
      apply (dvd_via64 _ _ gc); [exact HP64 | m64 | exact Hgc].
    + exists (2 * U), (2 * V), Q, R.
      split; [d64|]. split; [d64|]. split; [d64|]. split; [d64|].
      split; [|split; [|lia]].
      * replace (2 * U * f + 2 * V * g) with (2 * (U * f + V * g)) by ring.
        rewrite HUV. ring.
      * rewrite HQR. replace (2 * T * (G / 2)) with (T * (2 * (G / 2))) by ring.
        rewrite Eh. ring.
Qed.

(** After the loop. *)
Lemma inv61_final : forall zeta f g zc fc gc uc vc qc rc,
  inv61 zeta f g 61 zc fc gc uc vc qc rc ->
  zc = dst_e (hdivsteps 61 (zeta, f, g)) /\
  exists U V Q R,
    uc mod 2^64 = U mod 2^64 /\ vc mod 2^64 = V mod 2^64 /\
    qc mod 2^64 = Q mod 2^64 /\ rc mod 2^64 = R mod 2^64 /\
    (Z.abs U + Z.abs V <= 2^62 /\ Z.abs Q + Z.abs R <= 2^62) /\
    U * f + V * g = 2^62 * dst_f (hdivsteps 61 (zeta, f, g)) /\
    Q * f + R * g = 2^62 * dst_g (hdivsteps 61 (zeta, f, g)).
Proof.
  intros zeta f g zc fc gc uc vc qc rc H. unfold inv61 in H.
  change (Z.to_nat 61) with 61%nat in H. change (61 + 1) with 62 in H.
  destruct H as (Hz & _ & _ & _ & _ & U & V & Q & R & HU & HV & HQ & HR & HUV & HQR & BU & BQ).
  split; [exact Hz|]. exists U, V, Q, R.
  repeat split; try (apply mod_of_dvd64; assumption); assumption.
Qed.
