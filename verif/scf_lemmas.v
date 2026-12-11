(** The arithmetic of secp521r1_scalar_fold (src/secp521r1/scalar_9x64_impl.h): the limbs of the
    result after each of its loops. No C code here. *)
From Stdlib Require Import ZArith List Lia Bool.
Require Import VST.zlist.sublist VST.zlist.list_solver.
Require Import fv521.Word fv521.Sc fv521.word_lemmas.
Import ListNotations.
Local Open Scope Z_scope.

Local Notation u64_list l := (Forall (fun a => 0 <= a < 2^64) l).

(** ** The value of lists of limbs *)

Lemma lv_app : forall l1 l2,
  limbs_val (l1 ++ l2) = limbs_val l1 + 2^(64 * Zlength l1) * limbs_val l2.
Proof. intros. rewrite Zlength_correct. apply limbs_val_app. Qed.

Lemma lv_range : forall l, u64_list l -> 0 <= limbs_val l < 2^(64 * Zlength l).
Proof. intros l Hl. rewrite Zlength_correct. apply limbs_val_range. exact Hl. Qed.

Lemma lv_Zrepeat0 : forall n, limbs_val (Zrepeat 0 n) = 0.
Proof.
  intro n. unfold Zrepeat. induction (Z.to_nat n) as [|k IH]; cbn [repeat limbs_val].
  - reflexivity.
  - rewrite IH. reflexivity.
Qed.

(** The limbs below limb [k], limb [k], and the limbs above it. *)
Lemma list_split3 : forall (l : list Z) k, 0 <= k < Zlength l ->
  l = sublist 0 k l ++ Znth k l :: sublist (k + 1) (Zlength l) l.
Proof.
  intros l k Hk.
  change (Znth k l :: sublist (k + 1) (Zlength l) l)
    with ([Znth k l] ++ sublist (k + 1) (Zlength l) l).
  rewrite <- sublist_len_1 by lia. rewrite !sublist_rejoin by lia.
  symmetry. apply sublist_same; lia.
Qed.

Lemma lv_split : forall l k, 0 <= k < Zlength l ->
  limbs_val l = limbs_val (sublist 0 k l)
                + 2^(64 * k) * (Znth k l + 2^64 * limbs_val (sublist (k + 1) (Zlength l) l)).
Proof.
  intros l k Hk. rewrite (list_split3 l k Hk) at 1.
  rewrite lv_app. cbn [limbs_val]. rewrite Zlength_sublist by lia.
  replace (k - 0) with k by lia. reflexivity.
Qed.

Lemma lv_upd : forall l k v, 0 <= k < Zlength l ->
  limbs_val (upd_Znth k l v) = limbs_val l + 2^(64 * k) * (v - Znth k l).
Proof.
  intros l k v Hk. rewrite (lv_split l k Hk).
  rewrite upd_Znth_unfold by lia.
  change ([v] ++ sublist (k + 1) (Zlength l) l) with (v :: sublist (k + 1) (Zlength l) l).
  rewrite lv_app. cbn [limbs_val]. rewrite Zlength_sublist by lia.
  replace (k - 0) with k by lia. ring.
Qed.

Lemma lv_snoc : forall l j, 0 <= j < Zlength l ->
  limbs_val (sublist 0 (j + 1) l) = limbs_val (sublist 0 j l) + 2^(64 * j) * Znth j l.
Proof.
  intros l j Hj. rewrite sublist_last_1 by lia. rewrite lv_app.
  cbn [limbs_val]. rewrite Zlength_sublist by lia.
  replace (j - 0) with j by lia. ring.
Qed.

Lemma u64_list_sublist : forall (l : list Z) lo hi, u64_list l -> u64_list (sublist lo hi l).
Proof. intros. apply Forall_sublist. assumption. Qed.

Lemma u64_list_Znth : forall (l : list Z) k, u64_list l -> 0 <= k < Zlength l ->
  0 <= Znth k l < 2^64.
Proof. intros l k Hu Hk. exact (@sublist.Forall_Znth Z _ (fun a => 0 <= a < 2^64) l k Hk Hu). Qed.

(** ** The first loop and the statement after it: r = l mod 2^521 *)

(** The first [i] limbs of r in the first loop. *)
Definition fold_copy (ll : list Z) (i : Z) : list Z :=
  sublist 0 (Z.min i 8) ll ++ Zrepeat 0 (i - Z.min i 8).

Lemma fold_copy_0 : forall ll, fold_copy ll 0 = [].
Proof. intro. unfold fold_copy. change (Z.min 0 8) with 0. rewrite sublist_nil. reflexivity. Qed.

Lemma fold_copy_Zlength : forall ll i, 8 <= Zlength ll -> 0 <= i -> Zlength (fold_copy ll i) = i.
Proof.
  intros ll i Hl Hi. unfold fold_copy.
  rewrite Zlength_app, Zlength_sublist, Zlength_Zrepeat by lia. lia.
Qed.

Lemma fold_copy_step : forall ll i, 8 <= Zlength ll -> 0 <= i ->
  fold_copy ll (i + 1) = fold_copy ll i ++ [if i <? 8 then Znth i ll else 0].
Proof.
  intros ll i Hl Hi. unfold fold_copy. destruct (Z.ltb_spec i 8).
  - rewrite !Z.min_l by lia. rewrite !Z.sub_diag.
    change (Zrepeat 0 0) with (@nil Z). rewrite !app_nil_r.
    apply sublist_last_1; lia.
  - rewrite !Z.min_r by lia. rewrite <- app_assoc. f_equal.
    change [0] with (Zrepeat 0 1). rewrite Zrepeat_app by lia. f_equal. lia.
Qed.

Lemma fold_copy_u64 : forall ll i, u64_list ll -> u64_list (fold_copy ll i).
Proof.
  intros ll i Hl. unfold fold_copy. apply Forall_app. split.
  - apply Forall_sublist. assumption.
  - apply Forall_repeat. lia.
Qed.

(** The limbs of r before the second loop. *)
Definition fold_start (ll : list Z) (out : Z) : list Z :=
  upd_Znth 8 (fold_copy ll out) (Z.land (Znth 8 ll) 511).

Lemma land_511 : forall x, Z.land x 511 = x mod 2^9.
Proof. intro. apply (land_ones x 9). lia. Qed.

Lemma fold_start_Zlength : forall ll out, 9 <= Zlength ll -> 9 <= out ->
  Zlength (fold_start ll out) = out.
Proof.
  intros. unfold fold_start.
  rewrite upd_Znth_Zlength; rewrite fold_copy_Zlength by lia; lia.
Qed.

Lemma fold_start_u64 : forall ll out, u64_list ll -> u64_list (fold_start ll out).
Proof.
  intros ll out Hl. unfold fold_start. apply Forall_upd_Znth.
  - apply fold_copy_u64. assumption.
  - rewrite land_511.
    assert (0 <= Znth 8 ll mod 2^9 < 2^9) by (apply Z.mod_pos_bound; lia). lia.
Qed.

Lemma fold_start_val : forall ll out, 9 <= Zlength ll -> 9 <= out -> u64_list ll ->
  limbs_val (fold_start ll out) = limbs_val ll mod 2^521.
Proof.
  intros ll out Hl Ho Hu. unfold fold_start.
  rewrite lv_upd by (rewrite fold_copy_Zlength by lia; lia).
  unfold fold_copy. rewrite Z.min_r by lia.
  assert (Hs : Zlength (sublist 0 8 ll) = 8) by (rewrite Zlength_sublist by lia; lia).
  rewrite app_Znth2 by lia. rewrite Hs, Znth_Zrepeat by lia.
  rewrite lv_app, lv_Zrepeat0, Hs, land_511.
  rewrite (lv_split ll 8) by lia.
  pose proof (lv_range (sublist 0 8 ll) (u64_list_sublist ll 0 8 Hu)) as HA.
  rewrite Hs in HA.
  set (A := limbs_val (sublist 0 8 ll)) in *.
  set (R := limbs_val (sublist (8 + 1) (Zlength ll) ll)).
  set (a := Znth 8 ll).
  assert (Ha : 0 <= a mod 2^9 < 2^9) by (apply Z.mod_pos_bound; lia).
  pose proof (Z.div_mod a (2^9) ltac:(lia)) as Hd.
  apply Z.mod_unique with (q := a / 2^9 + 2^55 * R).
  - left. change (64 * 8) with 512 in *.
    assert (2^521 = 2^512 * 2^9) by reflexivity. nia.
  - change (64 * 8) with 512. rewrite Hd at 1.
    change (2^521) with (2^512 * 2^9). change (2^64) with (2^9 * 2^55). ring.
Qed.

(** ** The second loop *)

(** The 64 bits of [L] from bit 521 + 64 i: limb [i] of L / 2^521. *)
Definition fold_high (L i : Z) : Z := (L / 2^(521 + 64 * i)) mod 2^64.

Lemma fold_high_range : forall L i, 0 <= fold_high L i < 2^64.
Proof. intros. unfold fold_high. apply Z.mod_pos_bound. reflexivity. Qed.

(** The value that the C code computes for it. *)
Lemma fold_high_eq : forall ll i, u64_list ll -> 0 <= i -> i + 9 < Zlength ll ->
  (Z.lor (Z.shiftr (Znth (i + 8) ll) 9) (Z.shiftl (Znth (i + 9) ll) 55)) mod 2^64
  = fold_high (limbs_val ll) i.
Proof.
  intros ll i Hu Hi Hl. unfold fold_high.
  assert (Ha : 0 <= Znth (i + 8) ll < 2^64) by (apply u64_list_Znth; [assumption | lia]).
  assert (Hb : 0 <= Znth (i + 9) ll < 2^64) by (apply u64_list_Znth; [assumption | lia]).
  rewrite shiftr_div, shiftl_mul by lia.
  assert (Ha9 : 0 <= Znth (i + 8) ll / 2^9 < 2^55).
  { split; [apply Z.div_pos; lia|]. apply Z.div_lt_upper_bound; [lia|].
    change (2^9 * 2^55) with (2^64). lia. }
  rewrite lor_add_disjoint by lia.
  rewrite (lv_split ll (i + 8)) by lia.
  assert (Es : sublist (i + 8 + 1) (Zlength ll) ll
               = Znth (i + 9) ll :: sublist (i + 10) (Zlength ll) ll).
  { rewrite (sublist_split (i + 8 + 1) (i + 10) (Zlength ll)) by lia.
    replace (i + 8 + 1) with (i + 9) by lia. replace (i + 10) with (i + 9 + 1) by lia.
    rewrite sublist_len_1 by lia. reflexivity. }
  rewrite Es. cbn [limbs_val].
  pose proof (lv_range (sublist 0 (i + 8) ll) (u64_list_sublist ll 0 (i + 8) Hu)) as HA.
  rewrite Zlength_sublist in HA by lia. replace (i + 8 - 0) with (i + 8) in HA by lia.
  set (A := limbs_val (sublist 0 (i + 8) ll)) in *.
  set (R := limbs_val (sublist (i + 10) (Zlength ll) ll)).
  set (a := Znth (i + 8) ll) in *. set (b := Znth (i + 9) ll) in *.
  replace (521 + 64 * i) with (64 * (i + 8) + 9) by lia.
  rewrite Z.pow_add_r by lia.
  assert (HP : 0 < 2^(64 * (i + 8))) by (apply Z.pow_pos_nonneg; lia).
  set (P := 2^(64 * (i + 8))) in *.
  rewrite <- Z.div_div by lia.
  replace (A + P * (a + 2^64 * (b + 2^64 * R))) with (A + (a + 2^64 * (b + 2^64 * R)) * P)
    by ring.
  rewrite Z.div_add by lia. rewrite (Z.div_small A P) by lia. rewrite Z.add_0_l.
  replace (a + 2^64 * (b + 2^64 * R)) with (a + (2^55 * b + 2^64 * 2^55 * R) * 2^9).
  2: { change (2^64) with (2^55 * 2^9). ring. }
  rewrite Z.div_add by lia.
  replace (a / 2^9 + (2^55 * b + 2^64 * 2^55 * R)) with (a / 2^9 + b * 2^55 + 2^55 * R * 2^64)
    by ring.
  symmetry. apply Z.mod_add. lia.
Qed.

(** The value of r after [i] iterations of the second loop. *)
Definition fold_val (L i : Z) : Z := L mod 2^521 + ((L / 2^521) mod 2^(64 * i)) * sc_c.

Lemma fold_val_0 : forall L, fold_val L 0 = L mod 2^521.
Proof. intro. unfold fold_val. change (2^(64 * 0)) with 1. rewrite Z.mod_1_r. lia. Qed.

Lemma fold_val_step : forall L i, 0 <= i ->
  fold_val L (i + 1) = fold_val L i + 2^(64 * i) * (fold_high L i * sc_c).
Proof.
  intros L i Hi. unfold fold_val, fold_high.
  assert (HP : 0 < 2^(64 * i)) by (apply Z.pow_pos_nonneg; lia).
  replace (64 * (i + 1)) with (64 * i + 64) by lia.
  rewrite (Z.pow_add_r 2 (64 * i) 64) by lia.
  rewrite Z.rem_mul_r by lia.
  rewrite (Z.pow_add_r 2 521 (64 * i)) by lia.
  rewrite <- Z.div_div by lia. ring.
Qed.

Lemma fold_val_le : forall L i, 0 <= L -> 0 <= i ->
  fold_val L i <= L mod 2^521 + (L / 2^521) * sc_c.
Proof.
  intros L i HL Hi. unfold fold_val.
  assert (HP : 0 < 2^(64 * i)) by (apply Z.pow_pos_nonneg; lia).
  assert (0 <= L / 2^521) by (apply Z.div_pos; lia).
  pose proof (Z.mod_le (L / 2^521) (2^(64 * i)) ltac:(lia) HP).
  pose proof sc_c_range. nia.
Qed.

Lemma fold_val_all : forall L high, 0 <= high -> 0 <= L < 2^(521 + 64 * high) ->
  fold_val L high = L mod 2^521 + (L / 2^521) * sc_c.
Proof.
  intros L high Hh HL. unfold fold_val. rewrite (Z.mod_small (L / 2^521)); [reflexivity|].
  split; [apply Z.div_pos; lia|].
  apply Z.div_lt_upper_bound; [lia|]. rewrite <- Z.pow_add_r by lia. lia.
Qed.

(** The invariant of the second loop: [lr] are the limbs of r before iteration [i]. *)
Definition fold_inv (L out i : Z) (lr : list Z) : Prop :=
  Zlength lr = out /\ u64_list lr /\ limbs_val lr = fold_val L i.

(** The limbs [lr] of r and the carry into limb [k] stand for [T]. *)
Definition fold_row (out k : Z) (lr : list Z) (carry T : Z) : Prop :=
  Zlength lr = out /\ u64_list lr /\ 0 <= carry < 2^64
  /\ limbs_val lr + 2^(64 * k) * carry = T.

(** r[k] += h * c + carry: nothing wraps around. *)
Lemma fold_row_mul : forall out k lr carry T h c,
  fold_row out k lr carry T -> 0 <= k < out -> 0 <= h < 2^64 -> 0 <= c < 2^64 ->
  let t := u128_accum_u64 (u128_accum_u64 (u128_mul h c) (Znth k lr)) carry in
  fold_row out (k + 1) (upd_Znth k lr (u128_to_u64 t)) (t / 2^64) (T + 2^(64 * k) * (h * c)).
Proof.
  intros out k lr carry T h c (Hlen & Hu & Hc & Hv) Hk Hh Hcj t.
  assert (Hr : 0 <= Znth k lr < 2^64) by (apply u64_list_Znth; [assumption | lia]).
  assert (Et : t = h * c + Znth k lr + carry).
  { unfold t, u128_accum_u64, u128_mul.
    rewrite (Z.mod_small (h * c + Znth k lr)) by nia. apply Z.mod_small. nia. }
  assert (Ht : 0 <= t < 2^128) by nia.
  clearbody t.
  unfold u128_to_u64.
  assert (Hm : 0 <= t mod 2^64 < 2^64) by (apply Z.mod_pos_bound; lia).
  pose proof (Z.div_mod t (2^64) ltac:(lia)) as Hd.
  split; [rewrite upd_Znth_Zlength by lia; assumption|].
  split; [apply Forall_upd_Znth; assumption|].
  split.
  { split; [apply Z.div_pos; lia|]. apply Z.div_lt_upper_bound; lia. }
  rewrite lv_upd by lia.
  replace (64 * (k + 1)) with (64 * k + 64) by lia. rewrite Z.pow_add_r by lia.
  set (P := 2^(64 * k)) in *.
  replace (limbs_val lr + P * (t mod 2^64 - Znth k lr) + P * 2^64 * (t / 2^64))
    with (limbs_val lr + P * carry + P * (2^64 * (t / 2^64) + t mod 2^64 - Znth k lr - carry))
    by ring.
  rewrite <- Hd, Hv, Et. f_equal. f_equal. ring.
Qed.

(** r[k] += carry *)
Lemma fold_row_carry : forall out k lr carry T,
  fold_row out k lr carry T -> 0 <= k < out ->
  let t := u128_accum_u64 (Znth k lr) carry in
  fold_row out (k + 1) (upd_Znth k lr (u128_to_u64 t)) (t / 2^64) T.
Proof.
  intros out k lr carry T (Hlen & Hu & Hc & Hv) Hk t.
  assert (Hr : 0 <= Znth k lr < 2^64) by (apply u64_list_Znth; [assumption | lia]).
  assert (Et : t = Znth k lr + carry).
  { unfold t, u128_accum_u64. apply Z.mod_small. lia. }
  assert (Ht : 0 <= t < 2^128) by lia.
  clearbody t.
  unfold u128_to_u64.
  assert (Hm : 0 <= t mod 2^64 < 2^64) by (apply Z.mod_pos_bound; lia).
  pose proof (Z.div_mod t (2^64) ltac:(lia)) as Hd.
  split; [rewrite upd_Znth_Zlength by lia; assumption|].
  split; [apply Forall_upd_Znth; assumption|].
  split.
  { split; [apply Z.div_pos; lia|]. apply Z.div_lt_upper_bound; lia. }
  rewrite lv_upd by lia.
  replace (64 * (k + 1)) with (64 * k + 64) by lia. rewrite Z.pow_add_r by lia.
  set (P := 2^(64 * k)) in *.
  replace (limbs_val lr + P * (t mod 2^64 - Znth k lr) + P * 2^64 * (t / 2^64))
    with (limbs_val lr + P * carry + P * (2^64 * (t / 2^64) + t mod 2^64 - Znth k lr - carry))
    by ring.
  rewrite <- Hd, Hv, Et. ring.
Qed.

Lemma sc_order_c_Znth_range : forall j, 0 <= j < 5 -> 0 <= Znth j sc_order_c_limbs < 2^64.
Proof.
  intros j Hj. apply u64_list_Znth; [|exact Hj].
  unfold sc_order_c_limbs. repeat constructor; lia.
Qed.

(** The first inner loop: [j] limbs of c are done. *)
Definition fold_mul_inv (L out i j : Z) (lr : list Z) (carry : Z) : Prop :=
  fold_row out (i + j) lr carry
    (fold_val L i + 2^(64 * i) * (fold_high L i * limbs_val (sublist 0 j sc_order_c_limbs))).

Lemma fold_mul_init : forall L out i lr, fold_inv L out i lr -> fold_mul_inv L out i 0 lr 0.
Proof.
  intros L out i lr (Hlen & Hu & Hv). unfold fold_mul_inv, fold_row.
  rewrite sublist_nil. cbn [limbs_val]. repeat split; try assumption; lia.
Qed.

Lemma fold_mul_step : forall L out i j lr carry,
  fold_mul_inv L out i j lr carry -> 0 <= i -> 0 <= j < 5 -> i + j < out ->
  let t := u128_accum_u64
             (u128_accum_u64 (u128_mul (fold_high L i) (Znth j sc_order_c_limbs))
                (Znth (i + j) lr)) carry in
  fold_mul_inv L out i (j + 1) (upd_Znth (i + j) lr (u128_to_u64 t)) (t / 2^64).
Proof.
  intros L out i j lr carry Hinv Hi Hj Hij t. unfold fold_mul_inv in *.
  pose proof (fold_row_mul out (i + j) lr carry _ (fold_high L i) (Znth j sc_order_c_limbs)
                Hinv ltac:(lia) (fold_high_range L i) (sc_order_c_Znth_range j Hj)) as Hs.
  cbv zeta in Hs. fold t in Hs.
  replace (i + (j + 1)) with (i + j + 1) by lia.
  rewrite lv_snoc by (change (Zlength sc_order_c_limbs) with 5; lia).
  replace (64 * (i + j)) with (64 * i + 64 * j) in Hs by lia.
  rewrite Z.pow_add_r in Hs by lia.
  match goal with
  | H : fold_row _ _ _ _ ?T1 |- fold_row _ _ _ _ ?T2 => replace T2 with T1; [exact H | ring]
  end.
Qed.

(** The second inner loop: the carry is at limb [j]. *)
Definition fold_carry_inv (L out i j : Z) (lr : list Z) (carry : Z) : Prop :=
  fold_row out j lr carry (fold_val L (i + 1)).

Lemma fold_carry_init : forall L out i lr carry, 0 <= i ->
  fold_mul_inv L out i 5 lr carry -> fold_carry_inv L out i (i + 5) lr carry.
Proof.
  intros L out i lr carry Hi Hinv. unfold fold_mul_inv, fold_carry_inv in *.
  rewrite fold_val_step by assumption.
  replace sc_c with (limbs_val (sublist 0 5 sc_order_c_limbs)) by reflexivity.
  exact Hinv.
Qed.

Lemma fold_carry_step : forall L out i j lr carry,
  fold_carry_inv L out i j lr carry -> 0 <= j < out ->
  let t := u128_accum_u64 (Znth j lr) carry in
  fold_carry_inv L out i (j + 1) (upd_Znth j lr (u128_to_u64 t)) (t / 2^64).
Proof. intros L out i j lr carry Hinv Hj. apply fold_row_carry; assumption. Qed.

(** After the second inner loop the carry is 0, because the result fits in [out] limbs. *)
Lemma fold_carry_final : forall L out i lr carry,
  fold_carry_inv L out i out lr carry -> 0 <= L -> 0 <= i -> 0 <= out ->
  L mod 2^521 + (L / 2^521) * sc_c < 2^(64 * out) ->
  fold_inv L out (i + 1) lr.
Proof.
  intros L out i lr carry (Hlen & Hu & Hc & Hv) HL Hi Ho Hfit.
  pose proof (fold_val_le L (i + 1) HL ltac:(lia)) as Hle.
  pose proof (lv_range lr Hu) as Hr. rewrite Hlen in Hr.
  assert (HP : 0 < 2^(64 * out)) by (apply Z.pow_pos_nonneg; lia).
  set (P := 2^(64 * out)) in *.
  assert (carry = 0) by nia. subst carry.
  split; [assumption|]. split; [assumption|]. lia.
Qed.

Lemma fold_inv_start : forall ll out, 9 <= Zlength ll -> 9 <= out -> u64_list ll ->
  fold_inv (limbs_val ll) out 0 (fold_start ll out).
Proof.
  intros ll out Hl Ho Hu. split; [apply fold_start_Zlength; assumption|].
  split; [apply fold_start_u64; assumption|].
  rewrite fold_val_0. apply fold_start_val; assumption.
Qed.

Lemma fold_inv_final : forall L out high lr, fold_inv L out high lr -> 0 <= high ->
  0 <= L < 2^(521 + 64 * high) ->
  Zlength lr = out /\ u64_list lr /\ limbs_val lr = L mod 2^521 + (L / 2^521) * sc_c.
Proof.
  intros L out high lr (Hlen & Hu & Hv) Hh HL.
  rewrite fold_val_all in Hv by assumption. auto.
Qed.
