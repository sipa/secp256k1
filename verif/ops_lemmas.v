(** The limb-wise field operations on limbs: negation, multiplication by a small integer,
    halving, and the facts about normalized elements that the comparisons use. *)
From Stdlib Require Import ZArith List Lia Bool.
Require Import fv521.Word fv521.Fe fv521.word_lemmas.
Import ListNotations.
Local Open Scope Z_scope.

(** ** secp521r1_fe_negate *)

Lemma fe_negate_limbs : forall ma m la,
  fe_mag ma la -> ma <= m -> 0 <= m <= 31 ->
  exists a0 a1 a2 a3 a4 a5 a6 a7 a8,
    la = [a0; a1; a2; a3; a4; a5; a6; a7; a8] /\
    let c := u64_mul 288230376151711743 (m + 1) in
    let c8 := u64_mul 144115188075855871 (m + 1) in
    let l := [u64_sub c a0; u64_sub c a1; u64_sub c a2; u64_sub c a3; u64_sub c a4;
              u64_sub c a5; u64_sub c a6; u64_sub c a7; u64_sub c8 a8] in
    fe_mag (m + 1) l /\ feq (feval l) (- feval la).
Proof.
  intros ma m la (Hma & a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & -> & Ha) Hm Hm'.
  exists a0, a1, a2, a3, a4, a5, a6, a7, a8.
  split; [reflexivity|]. cbv zeta.
  unfold limb_bound, limb8_bound in *.
  rewrite !u64_mul_small by lia.
  rewrite !u64_sub_small by nia.
  split.
  - split; [lia|]. do 9 eexists. split; [reflexivity|].
    unfold limb_bound, limb8_bound. nia.
  - apply (feq_intro _ _ (m + 1)). unfold feval, p521. ring.
Qed.

(** ** secp521r1_fe_mul_int *)

Lemma fe_mul_int_limbs : forall m a l,
  fe_mag m l -> 0 <= a <= 32 -> m * a <= 32 ->
  exists a0 a1 a2 a3 a4 a5 a6 a7 a8,
    l = [a0; a1; a2; a3; a4; a5; a6; a7; a8] /\
    let l' := [u64_mul a0 a; u64_mul a1 a; u64_mul a2 a; u64_mul a3 a; u64_mul a4 a;
               u64_mul a5 a; u64_mul a6 a; u64_mul a7 a; u64_mul a8 a] in
    fe_mag (m * a) l' /\ feval l' = feval l * a.
Proof.
  intros m a l (Hm & a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & -> & Ha) Ha' Hma.
  exists a0, a1, a2, a3, a4, a5, a6, a7, a8.
  split; [reflexivity|]. cbv zeta.
  unfold limb_bound, limb8_bound in *.
  assert (0 <= m * a) by nia.
  rewrite !u64_mul_small by nia.
  split.
  - split; [lia|]. do 9 eexists. split; [reflexivity|].
    unfold limb_bound, limb8_bound. nia.
  - unfold feval. ring.
Qed.

(** ** Normalized elements *)

(** The value of a normalized element is the representative in [0, p). *)
Lemma fe_norm_eval : forall l x, fe_norm l -> feq (feval l) x -> feval l = x mod p521.
Proof.
  intros l x Hn Hv. pose proof (fe_norm_range l Hn). unfold feq in Hv.
  rewrite <- Hv. symmetry. apply Z.mod_small. assumption.
Qed.

(** ** secp521r1_fe_set_int *)

Lemma fe_set_int_limbs : forall a, 0 <= a <= 32767 ->
  let l := [a; 0; 0; 0; 0; 0; 0; 0; 0] in
  fe_mag (if a =? 0 then 0 else 1) l /\ fe_norm l /\ feval l = a.
Proof.
  intros a Ha l. subst l. split; [|split].
  - split; [destruct (a =? 0); lia|]. do 9 eexists. split; [reflexivity|].
    unfold limb_bound, limb8_bound. destruct (Z.eqb_spec a 0); lia.
  - do 9 eexists. split; [reflexivity|]. unfold feval, p521. lia.
  - unfold feval. ring.
Qed.

(** ** secp521r1_fe_is_zero *)

Lemma lor_bound : forall x y k, 0 <= x < 2^k -> 0 <= y < 2^k -> 0 <= Z.lor x y < 2^k.
Proof.
  intros x y k Hx Hy.
  destruct (Z.eq_dec x 0) as [->|Hx0]; [rewrite Z.lor_0_l; assumption|].
  destruct (Z.eq_dec y 0) as [->|Hy0]; [rewrite Z.lor_0_r; assumption|].
  assert (0 <= Z.lor x y) by (apply Z.lor_nonneg; lia).
  split; [assumption|].
  assert (Z.lor x y <> 0) by (intro E; apply Z.lor_eq_0_iff in E; lia).
  apply Z.log2_lt_pow2; [lia|].
  rewrite Z.log2_lor by lia.
  apply Z.max_lub_lt; apply Z.log2_lt_pow2; lia.
Qed.

(** The bitwise or of the limbs of a normalized element is 0 if and only if the element is. *)
Lemma fe_is_zero_limbs : forall l x, fe_norm l -> feq (feval l) x ->
  0 <= fold_left Z.lor l 0 < 2^64 /\ (fold_left Z.lor l 0 =? 0) = (x mod p521 =? 0).
Proof.
  intros l x Hn Hv. rewrite <- (fe_norm_eval l x Hn Hv).
  destruct Hn as (a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & -> & H).
  cbn [fold_left]. rewrite Z.lor_0_l.
  assert (a8 < 2^58) by (unfold feval, p521 in *; lia).
  split.
  - assert (0 <= Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor a0 a1) a2) a3) a4) a5)
                                  a6) a7) a8 < 2^58)
      by (repeat apply lor_bound; lia).
    lia.
  - apply eq_true_iff_eq. rewrite !Z.eqb_eq, !Z.lor_eq_0_iff. unfold feval. lia.
Qed.

(** ** secp521r1_fe_is_odd *)

Lemma land_1 : forall x, Z.land x 1 = x mod 2.
Proof. intro. apply (land_ones x 1). lia. Qed.

Lemma fe_is_odd_limbs : forall l x, fe_norm l -> feq (feval l) x ->
  exists a0 a1 a2 a3 a4 a5 a6 a7 a8,
    l = [a0; a1; a2; a3; a4; a5; a6; a7; a8] /\ 0 <= a0 < 2^58 /\
    Z.land a0 1 = if Z.odd (x mod p521) then 1 else 0.
Proof.
  intros l x Hn Hv. rewrite <- (fe_norm_eval l x Hn Hv).
  destruct Hn as (a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & -> & H).
  exists a0, a1, a2, a3, a4, a5, a6, a7, a8. split; [reflexivity|]. split; [lia|].
  rewrite land_1, Zmod_odd.
  replace (feval [a0; a1; a2; a3; a4; a5; a6; a7; a8])
    with (a0 + 2 * (2^57 * a1 + 2^115 * a2 + 2^173 * a3 + 2^231 * a4 + 2^289 * a5 + 2^347 * a6
                    + 2^405 * a7 + 2^463 * a8)) by (unfold feval; ring).
  rewrite Z.odd_add_mul_2. reflexivity.
Qed.

(** ** secp521r1_fe_cmp_var *)

(** The limbs above limb [i] are the same. *)
Definition limbs_eq_above (i : Z) (la lb : list Z) : Prop :=
  forall j, i < j < 9 -> nth (Z.to_nat j) la 0 = nth (Z.to_nat j) lb 0.

Lemma limbs_eq_above_8 : forall la lb, limbs_eq_above 8 la lb.
Proof. intros la lb j Hj. lia. Qed.

Lemma limbs_eq_above_step : forall i la lb,
  limbs_eq_above i la lb -> nth (Z.to_nat i) la 0 = nth (Z.to_nat i) lb 0 ->
  limbs_eq_above (i - 1) la lb.
Proof.
  intros i la lb H E j Hj. destruct (Z.eq_dec j i) as [->|]; [assumption | apply H; lia].
Qed.

(** Comparing the limbs of normalized elements from the most significant one on compares the
    values. *)
Lemma fe_cmp_limbs : forall la lb xa xb i,
  fe_norm la -> fe_norm lb -> feq (feval la) xa -> feq (feval lb) xb ->
  -1 <= i <= 8 -> limbs_eq_above i la lb ->
  (i = -1 -> (xa mod p521 ?= xb mod p521) = Eq) /\
  (0 <= i -> nth (Z.to_nat i) la 0 > nth (Z.to_nat i) lb 0 ->
   (xa mod p521 ?= xb mod p521) = Gt) /\
  (0 <= i -> nth (Z.to_nat i) la 0 < nth (Z.to_nat i) lb 0 ->
   (xa mod p521 ?= xb mod p521) = Lt).
Proof.
  intros la lb xa xb i Hna Hnb Hva Hvb Hi He.
  rewrite <- (fe_norm_eval la xa Hna Hva), <- (fe_norm_eval lb xb Hnb Hvb).
  destruct Hna as (a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & -> & Ha).
  destruct Hnb as (b0 & b1 & b2 & b3 & b4 & b5 & b6 & b7 & b8 & -> & Hb).
  assert (E0 : i < 0 -> a0 = b0) by (intro; apply (He 0); lia).
  assert (E1 : i < 1 -> a1 = b1) by (intro; apply (He 1); lia).
  assert (E2 : i < 2 -> a2 = b2) by (intro; apply (He 2); lia).
  assert (E3 : i < 3 -> a3 = b3) by (intro; apply (He 3); lia).
  assert (E4 : i < 4 -> a4 = b4) by (intro; apply (He 4); lia).
  assert (E5 : i < 5 -> a5 = b5) by (intro; apply (He 5); lia).
  assert (E6 : i < 6 -> a6 = b6) by (intro; apply (He 6); lia).
  assert (E7 : i < 7 -> a7 = b7) by (intro; apply (He 7); lia).
  assert (E8 : i < 8 -> a8 = b8) by (intro; apply (He 8); lia).
  clear He.
  rewrite Z.compare_eq_iff, Z.compare_gt_iff, Z.compare_lt_iff.
  unfold feval in *.
  assert (Hc : i = -1 \/ i = 0 \/ i = 1 \/ i = 2 \/ i = 3 \/ i = 4 \/ i = 5 \/ i = 6 \/ i = 7
               \/ i = 8) by lia.
  clear Hi.
  repeat (destruct Hc as [Hc | Hc]; [subst i | ]); [.. | subst i];
    (split; [intros H0; lia | split; intros H0 H1; [|]]); try lia;
    cbv [Z.to_nat Pos.to_nat Pos.iter_op Nat.add nth] in H1; lia.
Qed.

(** ** secp521r1_fe_cmov *)

Lemma fe_cmov_limbs : forall (flag : bool) mr ma (nr na : bool) lr la xr xa,
  fe_mag mr lr -> fe_mag ma la -> (nr = true -> fe_norm lr) -> (na = true -> fe_norm la) ->
  feq (feval lr) xr -> feq (feval la) xa ->
  let l := if flag then la else lr in
  fe_mag (Z.max mr ma) l /\ (andb nr na = true -> fe_norm l) /\
  feq (feval l) (if flag then xa else xr).
Proof.
  intros flag mr ma nr na lr la xr xa Hr Ha Hrn Han Hrv Hav l. subst l.
  assert (mr <= 32 /\ ma <= 32) as [? ?] by (destruct Hr, Ha; lia).
  split; [|split].
  - destruct flag; [apply (fe_mag_mono ma) | apply (fe_mag_mono mr)]; auto; lia.
  - intro Hn. apply andb_true_iff in Hn. destruct Hn. destruct flag; auto.
  - destruct flag; assumption.
Qed.

(** ** secp521r1_fe_half *)

(** The lowest bit and the other bits of a limb. *)
Lemma half_parts : forall a, 0 <= a ->
  0 <= Z.land a 1 <= 1 /\ 0 <= Z.shiftr a 1 /\ a = 2 * Z.shiftr a 1 + Z.land a 1.
Proof.
  intros a Ha. rewrite land_1. rewrite (shiftr_div a 1) by lia. change (2^1) with 2.
  pose proof (Z.div_mod a 2 ltac:(lia)). pose proof (Z.mod_pos_bound a 2 ltac:(lia)).
  assert (0 <= a / 2) by (apply Z.div_pos; lia). lia.
Qed.

Lemma shiftr_clear_bit : forall a, 0 <= a -> Z.shiftr (a - Z.land a 1) 1 = Z.shiftr a 1.
Proof.
  intros a Ha. destruct (half_parts a Ha) as (_ & _ & E).
  replace (a - Z.land a 1) with (Z.shiftr a 1 * 2) by lia.
  rewrite (shiftr_div (_ * 2) 1) by lia. change (2^1) with 2. apply Z.div_mul. lia.
Qed.

Lemma fe_half_limbs : forall m l,
  fe_mag m l ->
  exists a0 a1 a2 a3 a4 a5 a6 a7 a8,
    l = [a0; a1; a2; a3; a4; a5; a6; a7; a8] /\
    let odd := Z.land a0 1 in
    let l' := [u64_add (Z.shiftr (u64_sub a0 odd) 1) (Z.shiftl (Z.land a1 1) 57);
               u64_add (Z.shiftr a1 1) (Z.shiftl (Z.land a2 1) 57);
               u64_add (Z.shiftr a2 1) (Z.shiftl (Z.land a3 1) 57);
               u64_add (Z.shiftr a3 1) (Z.shiftl (Z.land a4 1) 57);
               u64_add (Z.shiftr a4 1) (Z.shiftl (Z.land a5 1) 57);
               u64_add (Z.shiftr a5 1) (Z.shiftl (Z.land a6 1) 57);
               u64_add (Z.shiftr a6 1) (Z.shiftl (Z.land a7 1) 57);
               u64_add (Z.shiftr a7 1) (Z.shiftl (Z.land a8 1) 57);
               u64_add (Z.shiftr a8 1) (Z.shiftl odd 56)] in
    fe_mag (m / 2 + 1) l' /\ feq (feval l') (feval l * 2^520).
Proof.
  intros m l (Hm & a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & -> & Ha).
  exists a0, a1, a2, a3, a4, a5, a6, a7, a8.
  split; [reflexivity|]. cbv zeta.
  unfold limb_bound, limb8_bound in *.
  destruct (half_parts a0 ltac:(lia)) as (B0 & Q0 & E0).
  destruct (half_parts a1 ltac:(lia)) as (B1 & Q1 & E1).
  destruct (half_parts a2 ltac:(lia)) as (B2 & Q2 & E2).
  destruct (half_parts a3 ltac:(lia)) as (B3 & Q3 & E3).
  destruct (half_parts a4 ltac:(lia)) as (B4 & Q4 & E4).
  destruct (half_parts a5 ltac:(lia)) as (B5 & Q5 & E5).
  destruct (half_parts a6 ltac:(lia)) as (B6 & Q6 & E6).
  destruct (half_parts a7 ltac:(lia)) as (B7 & Q7 & E7).
  destruct (half_parts a8 ltac:(lia)) as (B8 & Q8 & E8).
  rewrite (u64_sub_small a0) by lia. rewrite shiftr_clear_bit by lia.
  rewrite !shiftl_mul by lia.
  pose proof (Z.div_mod m 2 ltac:(lia)) as Em. pose proof (Z.mod_pos_bound m 2 ltac:(lia)) as Bm.
  set (b0 := Z.land a0 1) in *. set (q0 := Z.shiftr a0 1) in *.
  set (b1 := Z.land a1 1) in *. set (q1 := Z.shiftr a1 1) in *.
  set (b2 := Z.land a2 1) in *. set (q2 := Z.shiftr a2 1) in *.
  set (b3 := Z.land a3 1) in *. set (q3 := Z.shiftr a3 1) in *.
  set (b4 := Z.land a4 1) in *. set (q4 := Z.shiftr a4 1) in *.
  set (b5 := Z.land a5 1) in *. set (q5 := Z.shiftr a5 1) in *.
  set (b6 := Z.land a6 1) in *. set (q6 := Z.shiftr a6 1) in *.
  set (b7 := Z.land a7 1) in *. set (q7 := Z.shiftr a7 1) in *.
  set (b8 := Z.land a8 1) in *. set (q8 := Z.shiftr a8 1) in *.
  set (h := m / 2) in *.
  rewrite !u64_add_small by lia.
  split.
  - split; [lia|]. do 9 eexists. split; [reflexivity|].
    unfold limb_bound, limb8_bound. lia.
  - set (v := feval _) at 1.
    assert (E : 2 * v = feval [a0; a1; a2; a3; a4; a5; a6; a7; a8] + b0 * p521)
      by (subst v; unfold feval, p521; lia).
    apply (feq_intro _ _ (b0 * 2^520 - v)). unfold p521 in *. lia.
Qed.

(** ** secp521r1_fe_equal *)

Lemma fe_equal_iff : forall xa xb, ((- xa + xb) mod p521 =? 0) = (xa mod p521 =? xb mod p521).
Proof.
  intros. apply eq_true_iff_eq. rewrite !Z.eqb_eq. split; intro H.
  - symmetry. change (feq xb xa).
    assert (E : feq (- xa + xb) 0) by (unfold feq; rewrite H; reflexivity).
    apply feq_iff in E. destruct E as [k E]. apply (feq_intro _ _ k). lia.
  - change (feq xa xb) in H. change (feq (- xa + xb) 0). rewrite H. apply feq_of_eq. ring.
Qed.
