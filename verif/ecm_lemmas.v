(** Lemmas for the proofs of the multiplication of points: arrays back to memory that is not
    initialized, and group elements of points that are equal. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.gb_spec.
Require Import fv521.gb_array fv521.spec_scalar fv521.sc_lemmas fv521.spec_ecmult.
Require Import fv521.cg_group fv521.curve_order2.

(** ** Arrays *)

(** An array of objects that can each be forgotten is an array that is not initialized. *)
Lemma elems_forget : forall {A} sh t (R : A -> val -> mpred) (l : list A) p,
  (forall x q, R x q |-- data_at_ sh t q) -> complete_legal_cosu_type t = true ->
  field_compatible (tarray t (Zlength l)) [] p ->
  elems (sizeof t) R l p |-- data_at_ sh (tarray t (Zlength l)) p.
Proof.
  intros A sh t R l p HR Ht. revert p. induction l as [|x l IH]; intros p FC.
  - cbn [elems]. rewrite Zlength_nil, data_at__tarray.
    rewrite data_at_zero_array_eq; [apply derives_refl | exact Ht | | reflexivity].
    eapply field_compatible_isptr; eassumption.
  - rewrite Zlength_cons in *. cbn [elems]. pose proof (Zlength_nonneg l) as Hl.
    rewrite (split2_data_at__Tarray_app 1 (Z.succ (Zlength l)) sh t p) by lia.
    apply (field_compatible_Tarray_split t 1) in FC; [|lia]. destruct FC as [FC1 FC2].
    assert (FC' : field_compatible (tarray t (Z.succ (Zlength l))) [] p).
    { apply (field_compatible_Tarray_split t 1); [lia | split; assumption]. }
    rewrite arr_field_address0 in FC2 |- * by (auto; lia). rewrite Z.mul_1_r in FC2 |- *.
    replace (Z.succ (Zlength l) - 1) with (Zlength l) in FC2 |- * by lia.
    apply sepcon_derives; [|apply IH; exact FC2].
    sep_apply (HR x p). rewrite (data_at__tarray sh t 1).
    rewrite (data_at_singleton_array_eq sh t (default_val t)) by reflexivity.
    apply derives_refl.
Qed.

Lemma gej_array_forget : forall sh l p,
  gej_array sh l p |-- data_at_ sh (tarray t_gej (Zlength l)) p.
Proof.
  intros. unfold gej_array. Intros. change 224 with (sizeof t_gej).
  apply elems_forget; [|reflexivity|assumption].
  intros [[[X Y] Zc] inf] q. apply gej_rep_forget.
Qed.

Lemma ge_array_m_forget : forall sh mx nx my ny l p, mx <= 4 -> my <= 3 ->
  ge_array_m sh mx nx my ny l p |-- data_at_ sh (tarray t_ge (Zlength l)) p.
Proof.
  intros. unfold ge_array_m. Intros. change 152 with (sizeof t_ge).
  apply elems_forget; [|reflexivity|assumption].
  intros c q. sep_apply (ge_at_m_weaken sh mx nx my ny c q); [assumption..|].
  destruct c as [[x y] inf]. apply ge_rep_forget.
Qed.

Lemma ge_array_forget : forall sh l p,
  ge_array sh l p |-- data_at_ sh (tarray t_ge (Zlength l)) p.
Proof. intros. rewrite ge_array_eq_m. apply ge_array_m_forget; lia. Qed.

Lemma sc_array_forget : forall sh xs p,
  sc_array sh xs p |-- data_at_ sh (tarray t_scalar (Zlength xs)) p.
Proof.
  intros. unfold sc_array. Intros. change 72 with (sizeof t_scalar).
  apply elems_forget; [|reflexivity|assumption].
  intros x q. apply scalar_rep_data_at_.
Qed.

(** ** Points *)

(** Every point of the curve can be doubled and added with the functions of the group. *)
Lemma on_curve_pt_odd : forall P, on_curve P -> pt_odd P.
Proof. exact on_curve_odd. Qed.

Lemma gej_pt_eq : forall P Q X Y Zc inf, pt_eq P Q -> gej_pt P X Y Zc inf -> gej_pt Q X Y Zc inf.
Proof.
  intros [|px py] [|qx qy] X Y Zc inf; cbn [pt_eq gej_pt]; try tauto.
  intros [Hx Hy] (Hi & Hz & HX & HY). rewrite <- Hx, <- Hy. auto.
Qed.

Lemma ge_pt_eq : forall P Q x y inf, pt_eq P Q -> ge_pt P x y inf -> ge_pt Q x y inf.
Proof.
  intros [|px py] [|qx qy] x y inf; cbn [pt_eq ge_pt]; try tauto.
  intros [Hx Hy] (Hi & HX & HY). rewrite <- Hx, <- Hy. auto.
Qed.

Lemma gej_pt_of_eq : forall P Q c, pt_eq P Q -> gej_pt_of P c -> gej_pt_of Q c.
Proof. intros P Q [[[X Y] Zc] inf]. apply gej_pt_eq. Qed.

Lemma ge_pt_of_eq : forall P Q c, pt_eq P Q -> ge_pt_of P c -> ge_pt_of Q c.
Proof. intros P Q [[x y] inf]. apply ge_pt_eq. Qed.

Lemma gej_is_eq : forall sh P Q r, pt_eq P Q -> gej_is sh P r |-- gej_is sh Q r.
Proof.
  intros. unfold gej_is. Intros c. Exists c. entailer!. eapply gej_pt_of_eq; eassumption.
Qed.

Lemma gej_is_intro : forall sh P X Y Zc inf r,
  gej_pt P X Y Zc inf -> gej_rep sh X Y Zc inf r |-- gej_is sh P r.
Proof. intros. unfold gej_is. Exists (X, Y, Zc, inf). entailer!. Qed.

Lemma feq_sub_0 : forall x y, feq (x - y) 0 -> feq x y.
Proof. intros x y H. transitivity (x - y + y); [ring|]. rewrite H. ring. Qed.

(** The points of a group element are equal. *)
Lemma gej_pt_unique : forall P Q X Y Zc inf,
  gej_pt P X Y Zc inf -> gej_pt Q X Y Zc inf -> pt_eq P Q.
Proof.
  intros [|px py] [|qx qy] X Y Zc inf; cbn [pt_eq gej_pt]; try tauto.
  - intros H1 (H2 & _). congruence.
  - intros (H1 & _) H2. congruence.
  - intros (_ & Hz & HX & HY) (_ & _ & HX' & HY').
    assert (Hz2 : ~ feq (Zc ^ 2) 0).
    { intro H. apply Hz. destruct (feq_mul_0 Zc Zc); auto. rewrite <- H. ring. }
    assert (Hz3 : ~ feq (Zc ^ 3) 0).
    { intro H. destruct (feq_mul_0 (Zc ^ 2) Zc); auto. rewrite <- H. ring. }
    split.
    + apply (feq_sub_0 px qx). destruct (feq_mul_0 (px - qx) (Zc ^ 2)); [|assumption|tauto].
      transitivity (px * Zc ^ 2 - qx * Zc ^ 2); [ring|]. rewrite <- HX, <- HX'. ring.
    + apply (feq_sub_0 py qy). destruct (feq_mul_0 (py - qy) (Zc ^ 3)); [|assumption|tauto].
      transitivity (py * Zc ^ 3 - qy * Zc ^ 3); [ring|]. rewrite <- HY, <- HY'. ring.
Qed.
