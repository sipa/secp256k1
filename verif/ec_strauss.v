(** Strauss' algorithm with wNAF digits: the mathematics of secp521r1_ecmult_strauss_wnaf.
    Nothing in this file depends on C or on Verifiable C. *)
From Stdlib Require Import ZArith Lia Bool List Setoid Morphisms.
Require Import VST.zlist.sublist.
Require Import fv521.Fe fv521.fe_field fv521.curve fv521.cg_group fv521.Sc fv521.Ecm.
Require Import fv521.curve_order fv521.gb_lemmas.
Import ListNotations.
Local Open Scope Z_scope.

#[export] Instance Inhabitant_point_ec : Inhabitant point := Inf.

(** ** Sums of multiples *)

Lemma msm_cons : forall xp l, msm (xp :: l) = pt_add (pt_mul (fst xp) (snd xp)) (msm l).
Proof. reflexivity. Qed.

Lemma msm_nil : msm [] = Inf.
Proof. reflexivity. Qed.

Lemma msm_single : forall x P, pt_eq (msm [(x, P)]) (pt_mul x P).
Proof. intros. rewrite msm_cons, msm_nil. cbn [fst snd]. apply pt_add_Inf_r. Qed.

(** 2 (sum of x_j P_j) = sum of (2 x_j) P_j. *)
Lemma msm_double : forall l, Forall (fun xp => on_curve (snd xp)) l ->
  pt_eq (pt_double (msm l)) (msm (map (fun xp => (2 * fst xp, snd xp)) l)).
Proof.
  induction 1 as [|xp l Hxp Hl IH]; [reflexivity|].
  cbn [map]. rewrite !msm_cons. cbn [fst snd].
  rewrite <- IH. rewrite <- !pt_mul_2.
  rewrite pt_mul_add_pt by auto using pt_mul_on_curve, msm_on_curve.
  rewrite <- pt_mul_mul by assumption. reflexivity.
Qed.

Lemma combine_on_curve : forall (xs : list Z) Ps, Forall on_curve Ps ->
  Forall (fun xp : Z * point => on_curve (snd xp)) (combine xs Ps).
Proof.
  intros xs Ps H. revert xs.
  induction H as [|P Ps HP _ IH]; intros [|x xs]; cbn [combine]; constructor; auto.
Qed.

(** (L + (G + R)) + D = (L + (D + G)) + R. *)
Lemma pt_add_shuffle : forall L G R D,
  on_curve L -> on_curve G -> on_curve R -> on_curve D ->
  pt_eq (pt_add (pt_add L (pt_add G R)) D) (pt_add (pt_add L (pt_add D G)) R).
Proof.
  intros L G R D HL HG HR HD.
  rewrite (pt_add_comm D G).
  rewrite (pt_add_assoc L G D) by assumption.
  rewrite (pt_add_assoc L G R) by assumption.
  rewrite <- (pt_add_assoc (pt_add L G) R D) by auto using pt_add_on_curve.
  rewrite <- (pt_add_assoc (pt_add L G) D R) by auto using pt_add_on_curve.
  rewrite (pt_add_comm R D). reflexivity.
Qed.

(** ** Digits *)

(** The number that the digits from position [i] on stand for: the sum of d_k 2^(k - i) over
    k >= i. *)
Definition dval_from (i : Z) (ds : list Z) : Z := digits_val 1 (skipn (Z.to_nat i) ds).

Lemma dval_from_0 : forall ds, dval_from 0 ds = digits_val 1 ds.
Proof. reflexivity. Qed.

Lemma digits_skipn_step : forall n ds,
  digits_val 1 (skipn n ds) = nth n ds 0 + 2 * digits_val 1 (skipn (S n) ds).
Proof.
  induction n as [|n IH]; intros ds; destruct ds as [|d ds].
  - reflexivity.
  - change (skipn 0 (d :: ds)) with (d :: ds). change (skipn 1 (d :: ds)) with ds.
    cbn [digits_val nth]. lia.
  - reflexivity.
  - change (skipn (S n) (d :: ds)) with (skipn n ds).
    change (skipn (S (S n)) (d :: ds)) with (skipn (S n) ds).
    change (nth (S n) (d :: ds) 0) with (nth n ds 0). apply IH.
Qed.

Lemma Znth_nth : forall (ds : list Z) i, 0 <= i -> Znth i ds = nth (Z.to_nat i) ds 0.
Proof. intros. unfold Znth. destruct (Z_lt_dec i 0); [lia | reflexivity]. Qed.

(** The value from position i is the digit i plus twice the value from position i + 1. *)
Lemma dval_from_step : forall ds i, 0 <= i ->
  dval_from i ds = Znth i ds + 2 * dval_from (i + 1) ds.
Proof.
  intros. unfold dval_from. rewrite Znth_nth by assumption.
  replace (Z.to_nat (i + 1)) with (S (Z.to_nat i)) by lia. apply digits_skipn_step.
Qed.

Lemma wnaf_bits_Znth0 : forall ds i, 0 <= i -> wnaf_bits ds <= i -> Znth i ds = 0.
Proof.
  intros. rewrite Znth_nth by assumption. apply wnaf_bits_zero.
  pose proof (wnaf_bits_range ds). lia.
Qed.

Lemma digits_val_zeros : forall ds, (forall k, nth k ds 0 = 0) -> digits_val 1 ds = 0.
Proof.
  induction ds as [|d ds IH]; intros H; cbn [digits_val]; [reflexivity|].
  rewrite IH by (intros k; apply (H (S k))). specialize (H 0%nat). cbn [nth] in H. lia.
Qed.

Lemma nth_skipn_ec : forall (ds : list Z) n k, nth k (skipn n ds) 0 = nth (n + k) ds 0.
Proof.
  induction ds as [|d ds IH]; intros n k.
  - rewrite skipn_nil. generalize (n + k)%nat. intros m. destruct k, m; reflexivity.
  - destruct n; [reflexivity|]. apply IH.
Qed.

(** There is nothing from the position [wnaf_bits] on. *)
Lemma dval_from_top : forall ds i, 0 <= i -> wnaf_bits ds <= i -> dval_from i ds = 0.
Proof.
  intros ds i Hi Hb. unfold dval_from. apply digits_val_zeros. intros k.
  rewrite nth_skipn_ec. apply wnaf_bits_zero. pose proof (wnaf_bits_range ds). lia.
Qed.

(** A digit that is not 0 is odd, and so is the index of its table entry in range. *)
Lemma odd_mod2 : forall n, Z.odd n = true -> n mod 2 = 1.
Proof. intros n H. rewrite Zmod_odd, H. reflexivity. Qed.

Lemma wnaf_digit_5_idx : forall n, wnaf_digit 5 n -> n <> 0 ->
  Z.odd n = true /\ -16 < n < 16 /\ 0 <= (Z.abs n - 1) / 2 < 8.
Proof.
  intros n [H | [Ho Hr]] Hn; [contradiction|].
  change (2 ^ (5 - 1)) with 16 in Hr.
  split; [assumption|]. split; [lia|].
  split; [apply Z.div_pos; lia | apply Z.div_lt_upper_bound; lia].
Qed.

Lemma wnaf_digit_14_idx : forall n, wnaf_digit 14 n -> n <> 0 ->
  Z.odd n = true /\ -8192 < n < 8192 /\ 0 <= (Z.abs n - 1) / 2 < 4096.
Proof.
  intros n [H | [Ho Hr]] Hn; [contradiction|].
  change (2 ^ (14 - 1)) with 8192 in Hr.
  split; [assumption|]. split; [lia|].
  split; [apply Z.div_pos; lia | apply Z.div_lt_upper_bound; lia].
Qed.

Lemma wnaf_digit_5_range : forall n, wnaf_digit 5 n -> -16 < n < 16.
Proof. intros n [H | [Ho Hr]]; [|change (2 ^ (5 - 1)) with 16 in Hr]; lia. Qed.

Lemma wnaf_digit_14_range : forall n, wnaf_digit 14 n -> -8192 < n < 8192.
Proof. intros n [H | [Ho Hr]]; [|change (2 ^ (14 - 1)) with 8192 in Hr]; lia. Qed.

(** ** The terms of the sum: digits and a point *)

Definition tsum (f : list Z -> Z) (T : list (list Z * point)) : list (Z * point) :=
  map (fun t => (f (fst t), snd t)) T.

Definition terms_ok (T : list (list Z * point)) : Prop := Forall (fun t => on_curve (snd t)) T.

(** What r is after the digits from position [i] on. *)
Definition acc (i : Z) (T : list (list Z * point)) : point := msm (tsum (dval_from i) T).

(** What r is at position [i] after the doubling and the digits of the first [m] terms. *)
Definition mid (i m : Z) (T : list (list Z * point)) : point :=
  pt_add (msm (tsum (dval_from i) (sublist 0 m T)))
         (msm (tsum (fun ds => 2 * dval_from (i + 1) ds) (sublist m (Zlength T) T))).

Lemma tsum_nil : forall f, tsum f [] = [].
Proof. reflexivity. Qed.

Lemma tsum_cons : forall f t T, tsum f (t :: T) = (f (fst t), snd t) :: tsum f T.
Proof. reflexivity. Qed.

Lemma tsum_app : forall f T1 T2, tsum f (T1 ++ T2) = tsum f T1 ++ tsum f T2.
Proof. intros. apply map_app. Qed.

Lemma tsum_on_curve : forall f T, terms_ok T ->
  Forall (fun xp : Z * point => on_curve (snd xp)) (tsum f T).
Proof. intros f T H. unfold tsum. induction H; cbn [map]; constructor; auto. Qed.

Lemma terms_ok_sublist : forall T lo hi, terms_ok T -> terms_ok (sublist lo hi T).
Proof. intros. apply Forall_sublist. assumption. Qed.

Lemma acc_on_curve : forall i T, terms_ok T -> on_curve (acc i T).
Proof. intros. apply msm_on_curve, tsum_on_curve. assumption. Qed.

Lemma mid_on_curve : forall i m T, terms_ok T -> on_curve (mid i m T).
Proof.
  intros. apply pt_add_on_curve; apply msm_on_curve, tsum_on_curve, terms_ok_sublist; assumption.
Qed.

(** The doubling. *)
Lemma mid_0 : forall i T, terms_ok T -> pt_eq (pt_double (acc (i + 1) T)) (mid i 0 T).
Proof.
  intros i T H. unfold mid, acc. rewrite sublist_nil. rewrite sublist_same by reflexivity.
  rewrite tsum_nil, msm_nil. rewrite pt_add_Inf_l.
  rewrite msm_double by (apply tsum_on_curve; assumption).
  unfold tsum. rewrite map_map. reflexivity.
Qed.

Lemma mid_end : forall i T, terms_ok T -> pt_eq (mid i (Zlength T) T) (acc i T).
Proof.
  intros i T H. unfold mid, acc. rewrite sublist_nil. rewrite sublist_same by reflexivity.
  rewrite tsum_nil, msm_nil. apply pt_add_Inf_r.
Qed.

(** The digit of the term [m]. *)
Lemma mid_step : forall i m T, terms_ok T -> 0 <= i -> 0 <= m < Zlength T ->
  pt_eq (pt_add (mid i m T) (pt_mul (Znth i (fst (Znth m T))) (snd (Znth m T))))
        (mid i (m + 1) T).
Proof.
  intros i m T HT Hi Hm. unfold mid.
  rewrite (sublist_split 0 m (m + 1)) by lia.
  rewrite (sublist_len_1 m) by lia.
  rewrite (sublist_next m (Zlength T)) by lia.
  assert (HA : on_curve (snd (Znth m T))).
  { unfold terms_ok in HT. rewrite Forall_forall in HT. apply HT. apply Znth_In. lia. }
  destruct (Znth m T) as [ds A]. cbn [fst snd] in *.
  rewrite tsum_app, !tsum_cons, tsum_nil. cbn [fst snd].
  pose proof (terms_ok_sublist T 0 m HT) as H1.
  pose proof (terms_ok_sublist T (m + 1) (Zlength T) HT) as H2.
  apply (tsum_on_curve (dval_from i)) in H1.
  apply (tsum_on_curve (fun ds => 2 * dval_from (i + 1) ds)) in H2.
  rewrite msm_app; [|exact H1|apply Forall_cons; [exact HA|apply Forall_nil]].
  rewrite msm_single, msm_cons. cbn [fst snd].
  rewrite (dval_from_step ds i) by assumption.
  rewrite (pt_mul_add (Znth i ds)) by assumption.
  apply pt_add_shuffle; auto using msm_on_curve, pt_mul_on_curve.
Qed.

Lemma mid_skip : forall i m T, terms_ok T -> 0 <= i -> 0 <= m < Zlength T ->
  Znth i (fst (Znth m T)) = 0 -> pt_eq (mid i m T) (mid i (m + 1) T).
Proof.
  intros i m T HT Hi Hm H0. rewrite <- (mid_step i m T) by assumption.
  rewrite H0, pt_mul_0. symmetry. apply pt_add_Inf_r.
Qed.

(** Before the first digit, and after the last one. *)
Lemma acc_top : forall b T, 0 <= b -> Forall (fun t => wnaf_bits (fst t) <= b) T ->
  acc b T = Inf.
Proof.
  intros b T Hb H. unfold acc. induction H as [|t T Ht _ IH]; [reflexivity|].
  rewrite tsum_cons, msm_cons. cbn [fst snd]. rewrite IH.
  rewrite dval_from_top by assumption. rewrite pt_mul_0. reflexivity.
Qed.

Lemma acc_0 : forall T, acc 0 T = msm (tsum (digits_val 1) T).
Proof. reflexivity. Qed.

(** ** The first loop: the points that are kept, and their tables *)

(** The odd multiples A, 3 A, ..., 15 A of a point, and the tables of the points kept. *)
Definition odd_mults (A : point) : list point :=
  map (fun k => pt_mul (2 * k + 1) A) [0; 1; 2; 3; 4; 5; 6; 7].

Definition tab_pts (kept : list (list Z * point)) : list point :=
  flat_map (fun t => odd_mults (snd t)) kept.

Lemma odd_mults_Zlength : forall A, Zlength (odd_mults A) = 8.
Proof. reflexivity. Qed.

Lemma odd_mults_Znth : forall A k, 0 <= k < 8 -> Znth k (odd_mults A) = pt_mul (2 * k + 1) A.
Proof.
  intros A k Hk.
  assert (k = 0 \/ k = 1 \/ k = 2 \/ k = 3 \/ k = 4 \/ k = 5 \/ k = 6 \/ k = 7) as H by lia.
  repeat (destruct H as [-> | H]; [reflexivity|]). subst k. reflexivity.
Qed.

Lemma tab_pts_app : forall k1 k2, tab_pts (k1 ++ k2) = tab_pts k1 ++ tab_pts k2.
Proof. intros. unfold tab_pts. apply flat_map_app. Qed.

Lemma tab_pts_Zlength : forall kept, Zlength (tab_pts kept) = 8 * Zlength kept.
Proof.
  induction kept as [|t kept IH]; [reflexivity|].
  change (tab_pts (t :: kept)) with (odd_mults (snd t) ++ tab_pts kept).
  rewrite Zlength_app, Zlength_cons, IH, odd_mults_Zlength. lia.
Qed.

Lemma tab_pts_Znth : forall kept j k, 0 <= j < Zlength kept -> 0 <= k < 8 ->
  Znth (8 * j + k) (tab_pts kept) = pt_mul (2 * k + 1) (snd (Znth j kept)).
Proof.
  induction kept as [|t kept IH]; intros j k Hj Hk.
  - rewrite Zlength_nil in Hj. lia.
  - rewrite Zlength_cons in Hj.
    change (tab_pts (t :: kept)) with (odd_mults (snd t) ++ tab_pts kept).
    destruct (Z.eq_dec j 0) as [-> | Hj0].
    + rewrite app_Znth1 by (rewrite odd_mults_Zlength; lia).
      rewrite Znth_0_cons. replace (8 * 0 + k) with k by lia. apply odd_mults_Znth. assumption.
    + rewrite app_Znth2 by (rewrite odd_mults_Zlength; lia).
      rewrite odd_mults_Zlength. rewrite Znth_pos_cons by lia.
      replace (8 * j + k - 8) with (8 * (j - 1) + k) by lia. apply IH; lia.
Qed.

(** The table that secp521r1_ecmult_odd_multiples_table_gej writes. *)
Lemma odd_mults_gej : forall A (l : list (Z * Z * Z * bool)), Zlength l = 8 ->
  (forall i, 0 <= i < 8 -> gej_pt_of (pt_mul (2 * i + 1) A) (Znth i l)) ->
  Forall2 gej_pt_of (odd_mults A) l.
Proof.
  intros A l Hl H.
  do 8 (destruct l as [|? l]; [rewrite ?Zlength_cons, Zlength_nil in Hl; lia|]).
  destruct l; [|rewrite !Zlength_cons in Hl; pose proof (Zlength_nonneg l); lia].
  unfold odd_mults. cbn [map].
  repeat constructor.
  - exact (H 0 ltac:(lia)).
  - exact (H 1 ltac:(lia)).
  - exact (H 2 ltac:(lia)).
  - exact (H 3 ltac:(lia)).
  - exact (H 4 ltac:(lia)).
  - exact (H 5 ltac:(lia)).
  - exact (H 6 ltac:(lia)).
  - exact (H 7 ltac:(lia)).
Qed.

(** The entry k of the table of the point j, in affine coordinates. *)
Lemma tab_pts_ge : forall kept (l : list (Z * Z * bool)) j k,
  Forall2 ge_pt_of (tab_pts kept) l -> 0 <= j < Zlength kept -> 0 <= k < 8 ->
  ge_pt_of (pt_mul (2 * k + 1) (snd (Znth j kept))) (Znth (8 * j + k) l).
Proof.
  intros kept l j k H Hj Hk. rewrite <- tab_pts_Znth by assumption.
  apply Forall2_Znth; [assumption|]. rewrite tab_pts_Zlength. lia.
Qed.

(** A point that is kept: on the curve, with 521 digits for the window 5. *)
Definition kept_ok (t : list Z * point) : Prop :=
  on_curve (snd t) /\ Zlength (fst t) = 521 /\ Forall (wnaf_digit 5) (fst t).

(** The invariant of the first loop, after the points 0, ..., np - 1: [kept] are the digits
    and the points with a scalar that is not 0 and that are not infinity, [tab] is what the
    array prej holds, and [bits] is at least the number of digits of each point. *)
Record inv1 (Ps : list point) (xs : list Z) (np : Z) (kept : list (list Z * point))
    (tab : list (Z * Z * Z * bool)) (bits : Z) : Prop := {
  inv1_le : Zlength kept <= np;
  inv1_ok : Forall kept_ok kept;
  inv1_tab : Forall2 gej_pt_of (tab_pts kept) tab;
  inv1_range : 0 <= bits <= 521;
  inv1_bits : Forall (fun t => wnaf_bits (fst t) <= bits) kept;
  inv1_sum : pt_eq (msm (tsum (digits_val 1) kept))
                   (msm (combine (sublist 0 np xs) (sublist 0 np Ps)))
}.

Lemma inv1_init : forall Ps xs, inv1 Ps xs 0 [] [] 0.
Proof.
  intros. split; [rewrite Zlength_nil; lia | constructor | constructor | lia | constructor |].
  rewrite !sublist_nil. reflexivity.
Qed.

Lemma inv1_tab_Zlength : forall Ps xs np kept tab bits, inv1 Ps xs np kept tab bits ->
  Zlength tab = 8 * Zlength kept.
Proof.
  intros Ps xs np kept tab bits H. rewrite <- tab_pts_Zlength. symmetry.
  apply (Forall2_Zlength (inv1_tab _ _ _ _ _ _ H)).
Qed.

(** The sum over the first np + 1 points. *)
Lemma msm_combine_next : forall (xs : list Z) (Ps : list point) np,
  0 <= np < Zlength Ps -> Zlength xs = Zlength Ps -> Forall on_curve Ps ->
  pt_eq (msm (combine (sublist 0 (np + 1) xs) (sublist 0 (np + 1) Ps)))
        (pt_add (msm (combine (sublist 0 np xs) (sublist 0 np Ps)))
                (pt_mul (Znth np xs) (Znth np Ps))).
Proof.
  intros xs Ps np Hnp Hlen HPs.
  rewrite (sublist_split 0 np (np + 1) xs) by lia.
  rewrite (sublist_split 0 np (np + 1) Ps) by lia.
  rewrite (sublist_len_1 np xs) by lia. rewrite (sublist_len_1 np Ps) by lia.
  rewrite combine_app' by (rewrite !Zlength_sublist by lia; reflexivity).
  cbn [combine].
  assert (HP : on_curve (Znth np Ps)).
  { rewrite Forall_forall in HPs. apply HPs, Znth_In. lia. }
  rewrite msm_app.
  - rewrite msm_single. reflexivity.
  - apply combine_on_curve, Forall_sublist, HPs.
  - apply Forall_cons; [exact HP | apply Forall_nil].
Qed.

(** A point with the scalar 0, or the point at infinity, is skipped. *)
Lemma inv1_skip : forall Ps xs (la : list (Z * Z * Z * bool)) np kept tab bits,
  inv1 Ps xs np kept tab bits -> 0 <= np < Zlength Ps -> Zlength xs = Zlength Ps ->
  Forall on_curve Ps -> Forall2 gej_pt_of Ps la ->
  Znth np xs = 0 \/ jinf (Znth np la) = true ->
  inv1 Ps xs (np + 1) kept tab bits.
Proof.
  intros Ps xs la np kept tab bits [H1 H2 H3 H4 H5 H6] Hnp Hlen HPs Hla Hz.
  split; try assumption; [lia|].
  rewrite msm_combine_next by assumption. rewrite <- H6.
  assert (E : pt_mul (Znth np xs) (Znth np Ps) = Inf).
  { destruct Hz as [Hz | Hz]; [rewrite Hz; apply pt_mul_0|].
    pose proof (Forall2_Znth _ _ _ Hla np Hnp) as Hc.
    destruct (Znth np la) as [[[X Y] Zc] inf]. cbn [jinf snd] in Hz. subst inf.
    destruct (Znth np Ps); cbn [gej_pt_of gej_pt] in Hc; [apply pt_mul_Inf|].
    destruct Hc as [Hc _]. discriminate Hc. }
  rewrite E. symmetry. apply pt_add_Inf_r.
Qed.

(** A point that is kept: its digits [ds] and its table [l8]. *)
Lemma inv1_keep : forall Ps xs np kept tab bits ds (l8 : list (Z * Z * Z * bool)),
  inv1 Ps xs np kept tab bits -> 0 <= np < Zlength Ps -> Zlength xs = Zlength Ps ->
  Forall on_curve Ps -> Zlength ds = 521 -> Forall (wnaf_digit 5) ds ->
  digits_val 1 ds = wnaf_scalar (Znth np xs) -> Zlength l8 = 8 ->
  (forall i, 0 <= i < 8 -> gej_pt_of (pt_mul (2 * i + 1) (Znth np Ps)) (Znth i l8)) ->
  inv1 Ps xs (np + 1) (kept ++ [(ds, Znth np Ps)]) (tab ++ l8) (Z.max bits (wnaf_bits ds)).
Proof.
  intros Ps xs np kept tab bits ds l8 [H1 H2 H3 H4 H5 H6] Hnp Hlen HPs Hds Hw Hv Hl8 Ht.
  assert (HP : on_curve (Znth np Ps)).
  { rewrite Forall_forall in HPs. apply HPs, Znth_In. lia. }
  pose proof (wnaf_bits_range ds) as Hb. rewrite <- Zlength_correct, Hds in Hb.
  split.
  - rewrite Zlength_app, Zlength_cons, Zlength_nil. lia.
  - apply Forall_app. split; [assumption|]. apply Forall_cons; [|apply Forall_nil].
    split; [exact HP | split; assumption].
  - rewrite tab_pts_app. apply Forall2_app; [assumption|].
    cbn [tab_pts flat_map snd]. rewrite app_nil_r. apply odd_mults_gej; assumption.
  - lia.
  - apply Forall_app. split.
    + eapply Forall_impl; [|exact H5]. cbn beta. intros t Hle. lia.
    + apply Forall_cons; [cbn [fst]; lia | apply Forall_nil].
  - rewrite msm_combine_next by assumption. rewrite <- H6.
    rewrite tsum_app, tsum_cons, tsum_nil. cbn [fst snd].
    assert (Hk : terms_ok kept).
    { eapply Forall_impl; [|exact H2]. intros t Hk. apply Hk. }
    rewrite msm_app;
      [|apply tsum_on_curve; assumption|apply Forall_cons; [exact HP | apply Forall_nil]].
    rewrite msm_single, Hv. rewrite wnaf_scalar_mul by auto using on_curve_n_torsion.
    reflexivity.
Qed.

Lemma inv1_done : forall Ps xs kept tab bits,
  inv1 Ps xs (Zlength Ps) kept tab bits -> Zlength xs = Zlength Ps ->
  pt_eq (msm (tsum (digits_val 1) kept)) (msm (combine xs Ps)).
Proof.
  intros Ps xs kept tab bits H Hlen. rewrite (inv1_sum _ _ _ _ _ _ H).
  rewrite !sublist_same by lia. reflexivity.
Qed.

Lemma kept_terms_ok : forall kept, Forall kept_ok kept -> terms_ok kept.
Proof. intros kept H. eapply Forall_impl; [|exact H]. intros t Hk. apply Hk. Qed.

Lemma kept_Znth_ok : forall kept j, Forall kept_ok kept -> 0 <= j < Zlength kept ->
  kept_ok (Znth j kept).
Proof. intros kept j H Hj. rewrite Forall_forall in H. apply H, Znth_In. assumption. Qed.

Lemma kept_digit : forall kept j i, Forall kept_ok kept -> 0 <= j < Zlength kept ->
  0 <= i < 521 -> wnaf_digit 5 (Znth i (fst (Znth j kept))).
Proof.
  intros kept j i H Hj Hi. destruct (kept_Znth_ok kept j H Hj) as (_ & Hl & Hd).
  rewrite Forall_forall in Hd. apply Hd, Znth_In. lia.
Qed.

(** ** The terms of the generator *)

(** The digits of g mod 2^261 and of g / 2^261, and no digits without a multiple of G. *)
Definition g_ok (has_ng : bool) (g : Z) (ds1 ds261 : list Z) : Prop :=
  if has_ng
  then Zlength ds1 = 262 /\ Zlength ds261 = 262 /\
       Forall (wnaf_digit 14) ds1 /\ Forall (wnaf_digit 14) ds261 /\
       digits_val 1 ds1 = g mod 2 ^ 261 /\ digits_val 1 ds261 = g / 2 ^ 261
  else ds1 = [] /\ ds261 = [].

Lemma wnaf_scalar_small : forall x, x < 2 ^ 520 -> wnaf_scalar x = x.
Proof.
  intros x H. unfold wnaf_scalar. destruct (Z.ltb_spec x (2 ^ 520)); [reflexivity | lia].
Qed.

Lemma split_range : forall g, 0 <= g < n521 ->
  0 <= g mod 2 ^ 261 < 2 ^ 261 /\ 0 <= g / 2 ^ 261 < 2 ^ 260.
Proof.
  intros g Hg. pose proof n521_range. split; [apply Z.mod_pos_bound; lia|].
  split; [apply Z.div_pos; lia|]. apply Z.div_lt_upper_bound; [lia|].
  change (2 ^ 261 * 2 ^ 260) with (2 ^ 521). lia.
Qed.

(** The two parts of the scalar of G are small enough for 262 digits. *)
Lemma split_wnaf_1 : forall g, 0 <= g < n521 ->
  Z.abs (wnaf_scalar (g mod 2 ^ 261)) < 2 ^ (262 - 1).
Proof.
  intros g Hg. destruct (split_range g Hg) as [H1 _].
  rewrite wnaf_scalar_small by lia. change (2 ^ (262 - 1)) with (2 ^ 261). lia.
Qed.

Lemma split_wnaf_261 : forall g, 0 <= g < n521 ->
  Z.abs (wnaf_scalar (g / 2 ^ 261)) < 2 ^ (262 - 1).
Proof.
  intros g Hg. destruct (split_range g Hg) as [_ H2].
  rewrite wnaf_scalar_small by lia. change (2 ^ (262 - 1)) with (2 ^ 261). lia.
Qed.

Lemma g_ok_intro : forall g ds1 ds261, 0 <= g < n521 ->
  Zlength ds1 = 262 -> Forall (wnaf_digit 14) ds1 ->
  digits_val 1 ds1 = wnaf_scalar (g mod 2 ^ 261) ->
  Zlength ds261 = 262 -> Forall (wnaf_digit 14) ds261 ->
  digits_val 1 ds261 = wnaf_scalar (g / 2 ^ 261) ->
  g_ok true g ds1 ds261.
Proof.
  intros g ds1 ds261 Hg L1 D1 V1 L2 D2 V2. destruct (split_range g Hg) as [H1 H2].
  rewrite wnaf_scalar_small in V1, V2 by lia. cbn [g_ok]. tauto.
Qed.

Lemma g_ok_nil : forall g, g_ok false g [] [].
Proof. intros. split; reflexivity. Qed.

Lemma kept_bits_mono : forall (kept : list (list Z * point)) b b',
  Forall (fun t => wnaf_bits (fst t) <= b) kept -> b <= b' ->
  Forall (fun t => wnaf_bits (fst t) <= b') kept.
Proof.
  intros kept b b' H Hb. eapply Forall_impl; [|exact H]. cbv beta. intros. lia.
Qed.

Definition G261 : point := pt_mul (2 ^ 261) G521.

Lemma G261_on_curve : on_curve G261.
Proof. apply pt_mul_on_curve, G521_on_curve. Qed.

(** All terms: the points that are kept, G and 2^261 G. *)
Definition sterms (kept : list (list Z * point)) (ds1 ds261 : list Z) : list (list Z * point) :=
  kept ++ [(ds1, G521); (ds261, G261)].

Lemma sterms_Zlength : forall kept ds1 ds261,
  Zlength (sterms kept ds1 ds261) = Zlength kept + 2.
Proof. intros. unfold sterms. rewrite Zlength_app. reflexivity. Qed.

Lemma sterms_ok : forall kept ds1 ds261, Forall kept_ok kept -> terms_ok (sterms kept ds1 ds261).
Proof.
  intros. apply Forall_app. split; [apply kept_terms_ok; assumption|].
  apply Forall_cons; [apply G521_on_curve|]. apply Forall_cons; [apply G261_on_curve|].
  apply Forall_nil.
Qed.

Lemma sterms_Znth_kept : forall kept ds1 ds261 j, 0 <= j < Zlength kept ->
  Znth j (sterms kept ds1 ds261) = Znth j kept.
Proof. intros. unfold sterms. apply app_Znth1. lia. Qed.

Lemma sterms_Znth_g1 : forall kept ds1 ds261,
  Znth (Zlength kept) (sterms kept ds1 ds261) = (ds1, G521).
Proof.
  intros. unfold sterms. pose proof (Zlength_nonneg kept).
  rewrite app_Znth2 by lia. rewrite Z.sub_diag. reflexivity.
Qed.

Lemma sterms_Znth_g261 : forall kept ds1 ds261,
  Znth (Zlength kept + 1) (sterms kept ds1 ds261) = (ds261, G261).
Proof.
  intros. unfold sterms. pose proof (Zlength_nonneg kept).
  rewrite app_Znth2 by lia. replace (Zlength kept + 1 - Zlength kept) with 1 by lia.
  reflexivity.
Qed.

Lemma g_ok_bits : forall has_ng g ds1 ds261, g_ok has_ng g ds1 ds261 ->
  0 <= wnaf_bits ds1 <= 262 /\ 0 <= wnaf_bits ds261 <= 262.
Proof.
  intros has_ng g ds1 ds261 H.
  pose proof (wnaf_bits_range ds1) as H1. pose proof (wnaf_bits_range ds261) as H2.
  rewrite <- Zlength_correct in H1, H2.
  destruct has_ng; cbn [g_ok] in H.
  - destruct H as (E1 & E2 & _). lia.
  - destruct H as [-> ->]. rewrite Zlength_nil in *. lia.
Qed.

(** Without a multiple of G no digit is read. *)
Lemma g_ok_has_ng : forall has_ng g ds1 ds261 i, g_ok has_ng g ds1 ds261 -> 0 <= i ->
  i < wnaf_bits ds1 \/ i < wnaf_bits ds261 -> has_ng = true.
Proof.
  intros [|] g ds1 ds261 i H Hi0 Hi; [reflexivity|]. destruct H as [-> ->].
  cbn [wnaf_bits] in Hi. lia.
Qed.

Lemma g_ok_digit1 : forall g ds1 ds261 i, g_ok true g ds1 ds261 -> 0 <= i < 262 ->
  wnaf_digit 14 (Znth i ds1).
Proof.
  intros g ds1 ds261 i (E1 & _ & H1 & _) Hi. rewrite Forall_forall in H1. apply H1, Znth_In. lia.
Qed.

Lemma g_ok_digit261 : forall g ds1 ds261 i, g_ok true g ds1 ds261 -> 0 <= i < 262 ->
  wnaf_digit 14 (Znth i ds261).
Proof.
  intros g ds1 ds261 i (_ & E2 & _ & H2 & _) Hi. rewrite Forall_forall in H2.
  apply H2, Znth_In. lia.
Qed.

(** ** The steps of the main loop on these terms *)

Section Steps.
Variables (kept : list (list Z * point)) (ds1 ds261 : list Z).
Hypothesis Hkept : Forall kept_ok kept.
Let T := sterms kept ds1 ds261.

Lemma st_acc_on_curve : forall i, on_curve (acc i T).
Proof. intros. apply acc_on_curve, sterms_ok, Hkept. Qed.

Lemma st_mid_on_curve : forall i m, on_curve (mid i m T).
Proof. intros. apply mid_on_curve, sterms_ok, Hkept. Qed.

Lemma st_start : forall bits, 0 <= bits ->
  Forall (fun t => wnaf_bits (fst t) <= bits) kept ->
  wnaf_bits ds1 <= bits -> wnaf_bits ds261 <= bits -> pt_eq Inf (acc bits T).
Proof.
  intros bits Hb Hk H1 H2. rewrite acc_top; [reflexivity | assumption|].
  apply Forall_app. split; [assumption|].
  apply Forall_cons; [exact H1|]. apply Forall_cons; [exact H2|]. apply Forall_nil.
Qed.

Lemma st_double : forall i, pt_eq (pt_double (acc (i + 1) T)) (mid i 0 T).
Proof. intros. apply mid_0, sterms_ok, Hkept. Qed.

Lemma st_step_kept : forall i j, 0 <= i -> 0 <= j < Zlength kept ->
  pt_eq (pt_add (mid i j T) (pt_mul (Znth i (fst (Znth j kept))) (snd (Znth j kept))))
        (mid i (j + 1) T).
Proof.
  intros i j Hi Hj. rewrite <- (sterms_Znth_kept kept ds1 ds261 j Hj).
  apply mid_step; [apply sterms_ok, Hkept | assumption|].
  unfold T. rewrite sterms_Zlength. lia.
Qed.

Lemma st_skip_kept : forall i j, 0 <= i -> 0 <= j < Zlength kept ->
  Znth i (fst (Znth j kept)) = 0 -> pt_eq (mid i j T) (mid i (j + 1) T).
Proof.
  intros i j Hi Hj H0. rewrite <- (st_step_kept i j Hi Hj). rewrite H0, pt_mul_0.
  symmetry. apply pt_add_Inf_r.
Qed.

Lemma st_step_g1 : forall i, 0 <= i ->
  pt_eq (pt_add (mid i (Zlength kept) T) (pt_mul (Znth i ds1) G521))
        (mid i (Zlength kept + 1) T).
Proof.
  intros i Hi. pose proof (Zlength_nonneg kept).
  pose proof (mid_step i (Zlength kept) T (sterms_ok kept ds1 ds261 Hkept) Hi) as H1.
  unfold T in H1 at 1. rewrite sterms_Zlength in H1. specialize (H1 ltac:(lia)).
  unfold T in H1 at 2 3. rewrite sterms_Znth_g1 in H1. exact H1.
Qed.

Lemma st_skip_g1 : forall i, 0 <= i -> Znth i ds1 = 0 ->
  pt_eq (mid i (Zlength kept) T) (mid i (Zlength kept + 1) T).
Proof.
  intros i Hi H0. rewrite <- (st_step_g1 i Hi). rewrite H0, pt_mul_0.
  symmetry. apply pt_add_Inf_r.
Qed.

Lemma st_step_g261 : forall i, 0 <= i ->
  pt_eq (pt_add (mid i (Zlength kept + 1) T) (pt_mul (Znth i ds261) G261)) (acc i T).
Proof.
  intros i Hi. pose proof (Zlength_nonneg kept).
  pose proof (mid_step i (Zlength kept + 1) T (sterms_ok kept ds1 ds261 Hkept) Hi) as H1.
  unfold T in H1 at 1. rewrite sterms_Zlength in H1. specialize (H1 ltac:(lia)).
  unfold T in H1 at 2 3. rewrite sterms_Znth_g261 in H1. cbn [fst snd] in H1.
  rewrite H1. replace (Zlength kept + 1 + 1) with (Zlength T).
  - apply mid_end, sterms_ok, Hkept.
  - unfold T. rewrite sterms_Zlength. lia.
Qed.

Lemma st_skip_g261 : forall i, 0 <= i -> Znth i ds261 = 0 ->
  pt_eq (mid i (Zlength kept + 1) T) (acc i T).
Proof.
  intros i Hi H0. rewrite <- (st_step_g261 i Hi). rewrite H0, pt_mul_0.
  symmetry. apply pt_add_Inf_r.
Qed.

(** The result. *)
Lemma st_result : forall Ps xs has_ng g, Forall on_curve Ps ->
  pt_eq (msm (tsum (digits_val 1) kept)) (msm (combine xs Ps)) ->
  g_ok has_ng g ds1 ds261 ->
  pt_eq (acc 0 T) (pt_add (msm (combine xs Ps)) (pt_mul (if has_ng then g else 0) G521)).
Proof.
  intros Ps xs has_ng g HPs Hsum Hg. rewrite acc_0. unfold T, sterms.
  rewrite tsum_app. rewrite msm_app.
  2: apply tsum_on_curve, kept_terms_ok, Hkept.
  2: { apply Forall_cons; [apply G521_on_curve|]. apply Forall_cons; [apply G261_on_curve|].
       apply Forall_nil. }
  rewrite Hsum. rewrite !tsum_cons, tsum_nil, !msm_cons, msm_nil. cbn [fst snd].
  rewrite pt_add_Inf_r.
  destruct has_ng; cbn [g_ok] in Hg.
  - destruct Hg as (_ & _ & _ & _ & E1 & E2). rewrite E1, E2. unfold G261.
    rewrite <- pt_mul_mul by apply G521_on_curve.
    rewrite <- pt_mul_add by apply G521_on_curve.
    replace (g mod 2 ^ 261 + g / 2 ^ 261 * 2 ^ 261) with g; [reflexivity|].
    pose proof (Z.div_mod g (2 ^ 261) ltac:(lia)). lia.
  - destruct Hg as [-> ->]. cbn [digits_val]. rewrite !pt_mul_0. reflexivity.
Qed.

End Steps.
