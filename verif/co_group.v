(** The points of secp521r1 are a finite group of the Coqprime library ([ell_group]). The
    number of its elements, [curve_card], is at most 2 p + 1 and odd, and [curve_card] times a
    point of the curve is infinity. *)
From Stdlib Require Import ZArith Lia List Setoid Morphisms.
From Coqprime Require SMain FGroup EGroup.
Require Import fv521.Fe fv521.fe_field fv521.curve fv521.cg_field fv521.cg_group.
Require Import fv521.curve_order2 fv521.Sc fv521.Ecm.
Local Open Scope Z_scope.

(** ** The list of the residues *)

(** The residues of s, ..., s + m - 1. *)
Definition Fp_seq (s m : nat) : list Fp := map (fun i => of_Z (Z.of_nat i)) (seq s m).

Lemma Fp_seq_nodup : forall m s, Z.of_nat s + Z.of_nat m <= p521 -> NoDup (Fp_seq s m).
Proof.
  unfold Fp_seq. induction m as [|m IH]; intros s H; cbn [seq map]; constructor.
  - intro Hin. apply in_map_iff in Hin. destruct Hin as (j & Hj & Hjs).
    apply in_seq in Hjs. apply of_Z_eq_iff in Hj. unfold feq in Hj.
    rewrite !Z.mod_small in Hj by lia. lia.
  - apply IH. lia.
Qed.

Lemma Fp_seq_all : forall n, Z.of_nat n = p521 ->
  NoDup (Fp_seq 0 n) /\ (forall a, In a (Fp_seq 0 n)) /\ Z.of_nat (length (Fp_seq 0 n)) = p521.
Proof.
  intros n Hn. split; [|split].
  - apply Fp_seq_nodup. lia.
  - intro a. unfold Fp_seq. apply in_map_iff. exists (Z.to_nat (fval a)).
    assert (Ha : 0 <= fval a < p521).
    { rewrite <- (fval_red a). apply Z.mod_pos_bound. exact p521_pos. }
    split.
    + rewrite Z2Nat.id by lia. apply of_Z_fval.
    + apply in_seq. lia.
  - unfold Fp_seq. rewrite length_map, length_seq. exact Hn.
Qed.

(** The residues 0, ..., p - 1. The list is opaque, so that nothing computes with its p
    elements. *)
Definition Fp_all_sig :
  {l : list Fp | NoDup l /\ (forall a, In a l) /\ Z.of_nat (length l) = p521}.
Proof.
  exists (Fp_seq 0 (Z.to_nat p521)).
  exact (Fp_seq_all (Z.to_nat p521) (Z2Nat.id p521 (Z.lt_le_incl 0 p521 p521_pos))).
Qed.

Definition Fp_all : list Fp := proj1_sig Fp_all_sig.

Lemma Fp_all_nodup : NoDup Fp_all.
Proof. exact (proj1 (proj2_sig Fp_all_sig)). Qed.

Lemma Fp_all_in : forall a, In a Fp_all.
Proof. exact (proj1 (proj2 (proj2_sig Fp_all_sig))). Qed.

Lemma Fp_all_length : Z.of_nat (length Fp_all) = p521.
Proof. exact (proj2 (proj2 (proj2_sig Fp_all_sig))). Qed.

(** ** The group *)

(** The points of the curve with [ell_add]: a finite group, because the field is finite. *)
Definition ell_group : FGroup.FGroup ell_add := SMain.EFGroup Fp_ell Fp_all_nodup Fp_all_in.

(** The number of points of the curve, with the point at infinity. *)
Definition curve_card : Z := FGroup.g_order ell_group.

Lemma curve_card_pos : 0 < curve_card.
Proof. apply FGroup.g_order_pos. Qed.

(** For each x there are at most two points. *)
Lemma curve_card_le : curve_card <= 2 * p521 + 1.
Proof. rewrite <- Fp_all_length. exact (SMain.EFGroup_order Fp_ell Fp_all_nodup Fp_all_in). Qed.

Lemma ell_group_in : forall e, In e (FGroup.s ell_group).
Proof. exact (SMain.FELLK_in Fp_ell Fp_all Fp_all_in). Qed.

Lemma ell_group_e : FGroup.e ell_group = SMain.inf_elt F1 Fadd Fmul FA FB.
Proof. reflexivity. Qed.

(** The order of a group as an exponent gives the neutral element (Lagrange). *)
Lemma gpow_curve_card : forall e : ell,
  EGroup.gpow e ell_group curve_card = SMain.inf_elt F1 Fadd Fmul FA FB.
Proof.
  intro e. exact (EGroup.fermat_gen ell (SMain.ceqb Fp_ell) ell_add e ell_group (ell_group_in e)).
Qed.

(** [of_ell] maps the powers of the group to the multiples of [pt_mul]. *)
Lemma of_ell_gpow : forall (e : ell) k, 0 <= k ->
  pt_eq (of_ell (EGroup.gpow e ell_group k)) (pt_mul k (of_ell e)).
Proof.
  intros e k Hk. pattern k. apply natlike_ind; [| |exact Hk].
  - rewrite EGroup.gpow_0, ell_group_e, pt_mul_0. reflexivity.
  - intros x Hx IH. unfold Z.succ.
    rewrite EGroup.gpow_add by (try apply ell_group_in; lia).
    rewrite EGroup.gpow_1 by apply ell_group_in.
    rewrite of_ell_add, IH. rewrite pt_mul_succ by apply of_ell_on_curve.
    apply pt_add_comm.
Qed.

(** The number of points times a point is infinity. *)
Theorem pt_mul_curve_card : forall P, on_curve P -> pt_eq (pt_mul curve_card P) Inf.
Proof.
  intros P HP. rewrite <- (of_ell_to_ell P HP).
  rewrite <- of_ell_gpow by (apply Z.lt_le_incl; exact curve_card_pos).
  rewrite gpow_curve_card. reflexivity.
Qed.

(** ** The number of points is odd *)

(** A list without repetitions that a map f with f (f a) = a and f a <> a maps to itself has
    an even number of elements. *)
Lemma involution_even : forall (A : Type) (f : A -> A) n (l : list A),
  (length l <= n)%nat -> NoDup l ->
  (forall a, In a l -> In (f a) l /\ f (f a) = a /\ f a <> a) ->
  exists k, length l = (2 * k)%nat.
Proof.
  intros A f. induction n as [|n IH]; intros l Hn Hl Hf.
  - destruct l; [exists 0%nat; reflexivity | cbn [length] in Hn; lia].
  - destruct l as [|a l']; [exists 0%nat; reflexivity|].
    inversion Hl as [|? ? Ha Hl']; subst.
    destruct (Hf a (in_eq a l')) as (Hfa & Hffa & Hne).
    destruct Hfa as [Hfa | Hfa]; [symmetry in Hfa; contradiction|].
    apply in_split in Hfa. destruct Hfa as (l1 & l2 & ->).
    pose proof (NoDup_remove_1 _ _ _ Hl') as Hl''.
    pose proof (NoDup_remove_2 _ _ _ Hl') as Hfa.
    destruct (IH (l1 ++ l2)) as [k Hk].
    + cbn [length] in Hn. rewrite length_app in *. cbn [length] in Hn. lia.
    + exact Hl''.
    + intros b Hb.
      assert (Hb' : In b (l1 ++ f a :: l2)).
      { apply in_or_app. apply in_app_or in Hb. cbn [In]. tauto. }
      destruct (Hf b (in_cons a b _ Hb')) as (Hfb & Hffb & Hnb).
      split; [|split; assumption].
      destruct Hfb as [Hfb | Hfb].
      * exfalso. apply Hfa. rewrite Hfb, Hffb. exact Hb.
      * apply in_app_or in Hfb. apply in_or_app. cbn [In] in Hfb.
        destruct Hfb as [Hfb | [Hfb | Hfb]]; [tauto | | tauto].
        assert (Eb : b = a) by congruence. subst b. contradiction.
    + exists (S k). cbn [length]. rewrite length_app in *. cbn [length]. lia.
Qed.

(** The opposite of a point other than infinity is another point: y <> 0 on this curve. *)
Lemma ell_opp_neq : forall e, e <> SMain.inf_elt F1 Fadd Fmul FA FB -> SMain.opp Fp_ell e <> e.
Proof.
  intros e He Ho.
  assert (H : pt_eq (pt_neg (of_ell e)) (of_ell e)) by (rewrite <- of_ell_opp, Ho; reflexivity).
  pose proof (on_curve_odd _ (of_ell_on_curve e)) as Hy.
  destruct e as [|x y Hxy]; [contradiction He; reflexivity|].
  cbn [of_ell pt_neg pt_eq pt_odd] in H, Hy. destruct H as [_ H]. apply Hy.
  destruct (feq_mul_0 2 (fval y)) as [H0 | H0]; [|exfalso; exact (feq_2_neq_0 H0)|exact H0].
  transitivity (fval y - - fval y); [ring|]. rewrite H. ring.
Qed.

Theorem curve_card_odd : exists k, curve_card = 2 * k + 1.
Proof.
  pose proof (FGroup.unique_s ell_group) as Hu. pose proof ell_group_in as Hin.
  unfold curve_card, FGroup.g_order.
  assert (Hs : exists l, FGroup.s ell_group = SMain.inf_elt F1 Fadd Fmul FA FB :: l)
    by (eexists; reflexivity).
  destruct Hs as [l Hs]. rewrite Hs in *. inversion Hu as [|? ? Hinf Hl]; subst.
  destruct (involution_even _ (SMain.opp Fp_ell) (length l) l (le_n _) Hl) as [k Hk].
  - intros a Ha.
    assert (Hne : a <> SMain.inf_elt F1 Fadd Fmul FA FB) by (intros ->; exact (Hinf Ha)).
    split; [|split].
    + destruct (Hin (SMain.opp Fp_ell a)) as [Ho | Ho]; [|exact Ho].
      exfalso. apply Hne. rewrite <- (SMain.opp_opp Fp_ell a), <- Ho. reflexivity.
    + apply SMain.opp_opp.
    + exact (ell_opp_neq a Hne).
  - exists (Z.of_nat k). cbn [length]. unfold ell in *. lia.
Qed.
