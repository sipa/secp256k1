(** [pt_add] of [curve] is the group law of secp521r1.

    The points of the curve, up to [pt_eq], are an abelian group with the sum [pt_add], the
    neutral element [Inf] and the opposite [pt_neg]. Associativity and closure come from the
    proof of the group law for the curves y^2 = x^3 + A x + B over a field in the Coqprime
    library (SMain.v), which is instantiated with the residues modulo p ([cg_field]). The other
    statements are proved directly. *)
From Stdlib Require Import ZArith Ring Field Setoid Morphisms.
From Coqprime Require SMain.
Require Import fv521.Fe fv521.fe_field fv521.curve fv521.cg_field.
Local Open Scope Z_scope.

(** ** The operations respect [pt_eq] *)

#[export] Instance pt_eq_equiv : Equivalence pt_eq.
Proof.
  split.
  - intros [|x y]; cbn [pt_eq]; [exact I | split; reflexivity].
  - intros [|x y] [|x' y']; cbn [pt_eq]; try tauto.
    intros [Hx Hy]. split; symmetry; assumption.
  - intros [|x y] [|x' y'] [|x'' y'']; cbn [pt_eq]; try tauto.
    intros [Hx Hy] [Hx' Hy']. split; etransitivity; eassumption.
Qed.

#[export] Instance Aff_Proper : Proper (feq ==> feq ==> pt_eq) Aff.
Proof. intros x x' Hx y y' Hy. cbn [pt_eq]. split; assumption. Qed.

#[export] Instance feqb_Proper : Proper (feq ==> feq ==> eq) feqb.
Proof. intros x x' Hx y y' Hy. unfold feqb, feq in *. rewrite Hx, Hy. reflexivity. Qed.

Lemma feqb_refl : forall x, feqb x x = true.
Proof. intro x. apply feqb_true. reflexivity. Qed.

Lemma feqb_sym : forall x y, feqb x y = feqb y x.
Proof. intros x y. unfold feqb. apply Z.eqb_sym. Qed.

#[export] Instance on_curve_Proper : Proper (pt_eq ==> iff) on_curve.
Proof.
  intros [|x y] [|x' y']; cbn [pt_eq on_curve]; try tauto.
  intros [Hx Hy]. rewrite Hx, Hy. reflexivity.
Qed.

#[export] Instance pt_neg_Proper : Proper (pt_eq ==> pt_eq) pt_neg.
Proof.
  intros [|x y] [|x' y']; cbn [pt_eq pt_neg]; try tauto.
  intros [Hx Hy]. split; [exact Hx | rewrite Hy; reflexivity].
Qed.

#[export] Instance pt_double_Proper : Proper (pt_eq ==> pt_eq) pt_double.
Proof.
  intros [|x y] [|x' y']; cbn [pt_eq pt_double]; try tauto.
  intros [Hx Hy]. rewrite (feqb_Proper y y' Hy 0 0 (reflexivity 0)).
  destruct (feqb y' 0); [exact I|]. cbv zeta. cbn [pt_eq]. rewrite Hx, Hy.
  split; reflexivity.
Qed.

#[export] Instance pt_add_Proper : Proper (pt_eq ==> pt_eq ==> pt_eq) pt_add.
Proof.
  intros [|x1 y1] [|x1' y1'] H1 [|x2 y2] [|x2' y2'] H2; cbn [pt_eq] in H1, H2;
    try contradiction; cbn [pt_add pt_eq]; try assumption.
  destruct H1 as [Hx1 Hy1], H2 as [Hx2 Hy2].
  rewrite (feqb_Proper x1 x1' Hx1 x2 x2' Hx2), (feqb_Proper y1 y1' Hy1 y2 y2' Hy2).
  destruct (feqb x1' x2').
  - destruct (feqb y1' y2'); [|exact I].
    apply pt_double_Proper. cbn [pt_eq]. split; assumption.
  - cbv zeta. cbn [pt_eq]. rewrite Hx1, Hy1, Hx2, Hy2. split; reflexivity.
Qed.

(** ** Neutral element, opposite, doubling, commutativity *)

Theorem pt_add_Inf_l : forall P, pt_eq (pt_add Inf P) P.
Proof. intro P. cbn [pt_add]. reflexivity. Qed.

Theorem pt_add_Inf_r : forall P, pt_eq (pt_add P Inf) P.
Proof. intros [|x y]; cbn [pt_add]; reflexivity. Qed.

(** The sum of a point with itself is its double, by definition. *)
Lemma pt_add_diag : forall P, pt_add P P = pt_double P.
Proof. intros [|x y]; cbn [pt_add]; [reflexivity|]. rewrite !feqb_refl. reflexivity. Qed.

Theorem pt_add_same : forall P, pt_eq (pt_add P P) (pt_double P).
Proof. intro P. rewrite pt_add_diag. reflexivity. Qed.

(** If y = -y then y = 0, and [pt_double] gives [Inf]. *)
Theorem pt_add_neg_r : forall P, pt_eq (pt_add P (pt_neg P)) Inf.
Proof.
  intros [|x y]; cbn [pt_neg pt_add]; [reflexivity|].
  rewrite feqb_refl. destruct (feqb y (- y)) eqn:E; [|reflexivity].
  apply feqb_true in E. cbn [pt_double].
  assert (H0 : feq y 0).
  { destruct (feq_mul_0 2 y) as [H | H]; [|exfalso; exact (feq_2_neq_0 H)|exact H].
    transitivity (y - - y); [ring|]. rewrite <- E. ring. }
  rewrite (proj2 (feqb_true y 0) H0). reflexivity.
Qed.

Theorem pt_add_comm : forall P Q, pt_eq (pt_add P Q) (pt_add Q P).
Proof.
  intros [|x1 y1] [|x2 y2]; cbn [pt_add]; try reflexivity.
  rewrite (feqb_sym x2 x1), (feqb_sym y2 y1).
  destruct (feqb x1 x2) eqn:Ex.
  - destruct (feqb y1 y2) eqn:Ey; [|reflexivity].
    apply pt_double_Proper. cbn [pt_eq]. split; apply feqb_true; assumption.
  - apply feqb_false in Ex. cbv zeta. cbn [pt_eq].
    assert (H21 : ~ feq (x2 - x1) 0).
    { intro H. apply Ex. transitivity (x2 - (x2 - x1)); [ring|]. rewrite H. ring. }
    assert (H12 : ~ feq (x1 - x2) 0).
    { intro H. apply Ex. transitivity (x1 - x2 + x2); [ring|]. rewrite H. ring. }
    split; field; split; assumption.
Qed.

Theorem pt_add_neg_l : forall P, pt_eq (pt_add (pt_neg P) P) Inf.
Proof. intro P. rewrite pt_add_comm. apply pt_add_neg_r. Qed.

Theorem pt_neg_on_curve : forall P, on_curve P -> on_curve (pt_neg P).
Proof.
  intros [|x y]; cbn [pt_neg on_curve]; [tauto|].
  intro H. rewrite <- H. ring.
Qed.

Theorem pt_neg_neg : forall P, pt_eq (pt_neg (pt_neg P)) P.
Proof. intros [|x y]; cbn [pt_neg pt_eq]; [exact I|]. split; [reflexivity | ring]. Qed.

Lemma feqb_opp : forall x y, feqb (- x) (- y) = feqb x y.
Proof.
  intros x y. destruct (feqb x y) eqn:E.
  - apply feqb_true. apply feqb_true in E. rewrite E. reflexivity.
  - apply feqb_false. apply feqb_false in E. intro H. apply E.
    transitivity (- - x); [ring|]. rewrite H. ring.
Qed.

Theorem pt_neg_double : forall P, pt_eq (pt_neg (pt_double P)) (pt_double (pt_neg P)).
Proof.
  intros [|x y]; cbn [pt_neg pt_double]; [reflexivity|].
  change 0 with (- 0) at 2. rewrite feqb_opp.
  destruct (feqb y 0) eqn:E; [reflexivity|].
  apply feqb_false in E. cbv zeta. cbn [pt_neg pt_eq].
  assert (En : ~ feq (- y) 0).
  { intro H. apply E. transitivity (- - y); [ring|]. rewrite H. ring. }
  split; field; repeat split; first [exact E | exact En | exact feq_2_neq_0].
Qed.

(** The opposite of a sum is the sum of the opposites. *)
Theorem pt_neg_add : forall P Q, pt_eq (pt_neg (pt_add P Q)) (pt_add (pt_neg P) (pt_neg Q)).
Proof.
  intros [|x1 y1] [|x2 y2]; cbn [pt_neg pt_add]; try reflexivity.
  rewrite feqb_opp. destruct (feqb x1 x2) eqn:Ex.
  - destruct (feqb y1 y2); [|reflexivity]. exact (pt_neg_double (Aff x1 y1)).
  - apply feqb_false in Ex. cbv zeta. cbn [pt_neg pt_eq].
    assert (Hd : ~ feq (x2 - x1) 0).
    { intro H. apply Ex. transitivity (x2 - (x2 - x1)); [ring|]. rewrite H. ring. }
    split; field; exact Hd.
Qed.

(** ** The points of the curve as points of a curve of Coqprime *)

(** The points of y^2 = x^3 + A x + B over the residues, with A = -3 and B = b521. A point
    other than infinity has a proof of the equation of the curve. *)
Definition ell : Set := SMain.elt F1 Fadd Fmul FA FB.

Definition ell_add : ell -> ell -> ell := SMain.add Fp_ell.

Definition of_ell (e : ell) : point :=
  match e with
  | @SMain.inf_elt _ _ _ _ _ _ => Inf
  | @SMain.curve_elt _ _ _ _ _ _ x y _ => Aff (fval x) (fval y)
  end.

Lemma of_ell_on_curve : forall e, on_curve (of_ell e).
Proof.
  intros [|x y H]; cbn [of_ell on_curve]; [exact I|].
  cbn [SMain.pow] in H. apply Fp_eq_iff in H. fval_push_in H.
  transitivity (fval y * fval y); [ring|]. rewrite H. ring.
Qed.

Lemma of_ell_inj : forall e1 e2, pt_eq (of_ell e1) (of_ell e2) -> e1 = e2.
Proof.
  intros [|x1 y1 H1] [|x2 y2 H2]; cbn [of_ell pt_eq]; try contradiction; [reflexivity|].
  intros [Hx Hy]. apply (SMain.curve_elt_irr Fp_ell); apply Fp_eq_iff; assumption.
Qed.

Lemma to_ell_ok : forall x y, on_curve (Aff x y) ->
  SMain.pow F1 Fmul (of_Z y) 2
  = Fadd (Fadd (SMain.pow F1 Fmul (of_Z x) 3) (Fmul FA (of_Z x))) FB.
Proof.
  intros x y H. cbn [on_curve] in H. cbn [SMain.pow]. apply Fp_eq_iff. fval_push.
  transitivity (y ^ 2); [ring|]. rewrite H. ring.
Qed.

(** The point of Coqprime's curve for a point of the curve: the coordinates are reduced. *)
Definition to_ell (P : point) : on_curve P -> ell :=
  match P with
  | Inf => fun _ => SMain.inf_elt F1 Fadd Fmul FA FB
  | Aff x y => fun H => SMain.curve_elt F1 Fadd Fmul FA FB (of_Z x) (of_Z y) (to_ell_ok x y H)
  end.

Lemma of_ell_to_ell : forall P (H : on_curve P), pt_eq (of_ell (to_ell P H)) P.
Proof.
  intros [|x y] H; cbn [to_ell of_ell pt_eq]; [exact I|]. split; apply fval_of_Z.
Qed.

Lemma to_ell_of_ell : forall e (H : on_curve (of_ell e)), to_ell (of_ell e) H = e.
Proof. intros e H. apply of_ell_inj. apply of_ell_to_ell. Qed.

(** [to_ell] is injective up to [pt_eq]. *)
Lemma to_ell_eq_iff : forall P Q (HP : on_curve P) (HQ : on_curve Q),
  to_ell P HP = to_ell Q HQ <-> pt_eq P Q.
Proof.
  intros P Q HP HQ. split; intro H.
  - rewrite <- (of_ell_to_ell P HP), <- (of_ell_to_ell Q HQ), H. reflexivity.
  - apply of_ell_inj. rewrite !of_ell_to_ell. exact H.
Qed.

Lemma of_ell_opp : forall e, pt_eq (of_ell (SMain.opp Fp_ell e)) (pt_neg (of_ell e)).
Proof.
  intros [|x y H]; cbn [SMain.opp of_ell pt_neg pt_eq]; [exact I|].
  split; [reflexivity | apply fval_opp].
Qed.

(** The sum of Coqprime is [pt_add]: the tangent and the chord have the same formulas, and
    Coqprime's condition y1 = -y2 for the sum infinity is that of [pt_add] because a point of
    Coqprime's curve that is doubled has y <> 0. *)
Lemma of_ell_add : forall e1 e2,
  pt_eq (of_ell (ell_add e1 e2)) (pt_add (of_ell e1) (of_ell e2)).
Proof.
  unfold ell_add.
  apply (SMain.add_case Fp_ell (fun p q r => pt_eq (of_ell r) (pt_add (of_ell p) (of_ell q)))).
  - intro p. cbn [of_ell pt_add]. reflexivity.
  - intro p. rewrite pt_add_Inf_r. reflexivity.
  - intro p. rewrite of_ell_opp, pt_add_neg_r. cbn [of_ell]. reflexivity.
  - intros p1 x1 y1 H1 p2 x2 y2 H2 l -> -> _ Hy Hl Hx2 Hy2.
    cbn [of_ell]. rewrite pt_add_diag. cbn [pt_double].
    apply Fp_neq_0 in Hy. rewrite (proj2 (feqb_false _ _) Hy).
    cbv zeta. cbn [pt_eq]. rewrite Hy2, Hx2, Hl. cbn [SMain.pow]. fval_push.
    split; field; (split; [exact Hy | exact feq_2_neq_0]).
  - intros p1 x1 y1 H1 p2 x2 y2 H2 p3 x3 y3 H3 l -> -> -> _ Hx Hl Hx3 Hy3.
    cbn [of_ell pt_add].
    assert (Hx' : ~ feq (fval x1) (fval x2)) by (rewrite <- Fp_eq_iff; exact Hx).
    rewrite (proj2 (feqb_false _ _) Hx').
    assert (Hd : ~ feq (fval x2 - fval x1) 0).
    { intro H. apply Hx'. transitivity (fval x2 - (fval x2 - fval x1)); [ring|].
      rewrite H. ring. }
    cbv zeta. cbn [pt_eq]. rewrite Hy3, Hx3, Hl. cbn [SMain.pow]. fval_push.
    split; field; exact Hd.
Qed.

Lemma pt_add_to_ell : forall P Q (HP : on_curve P) (HQ : on_curve Q),
  pt_eq (pt_add P Q) (of_ell (ell_add (to_ell P HP) (to_ell Q HQ))).
Proof. intros P Q HP HQ. rewrite of_ell_add, !of_ell_to_ell. reflexivity. Qed.

(** ** The sum of two points of the curve is on the curve *)

Theorem pt_add_on_curve : forall P Q, on_curve P -> on_curve Q -> on_curve (pt_add P Q).
Proof.
  intros P Q HP HQ. rewrite (pt_add_to_ell P Q HP HQ). apply of_ell_on_curve.
Qed.

Theorem pt_double_on_curve : forall P, on_curve P -> on_curve (pt_double P).
Proof. intros P HP. rewrite <- pt_add_diag. apply pt_add_on_curve; exact HP. Qed.

(** [to_ell] maps [pt_add] to the sum of Coqprime. *)
Lemma to_ell_add : forall P Q (HP : on_curve P) (HQ : on_curve Q) (H : on_curve (pt_add P Q)),
  to_ell (pt_add P Q) H = ell_add (to_ell P HP) (to_ell Q HQ).
Proof.
  intros P Q HP HQ H. apply of_ell_inj. rewrite of_ell_to_ell. apply pt_add_to_ell.
Qed.

(** ** Associativity *)

Theorem pt_add_assoc : forall P Q R, on_curve P -> on_curve Q -> on_curve R ->
  pt_eq (pt_add P (pt_add Q R)) (pt_add (pt_add P Q) R).
Proof.
  intros P Q R HP HQ HR.
  transitivity (of_ell (ell_add (to_ell P HP) (ell_add (to_ell Q HQ) (to_ell R HR)))).
  - rewrite !of_ell_add, !of_ell_to_ell. reflexivity.
  - unfold ell_add. rewrite (SMain.add_assoc Fp_ell). fold ell_add.
    rewrite !of_ell_add, !of_ell_to_ell. reflexivity.
Qed.

(** ** Cancellation *)

Theorem pt_add_cancel_r : forall P Q R, on_curve P -> on_curve Q -> on_curve R ->
  pt_eq (pt_add P R) (pt_add Q R) -> pt_eq P Q.
Proof.
  intros P Q R HP HQ HR H.
  rewrite <- (pt_add_Inf_r P), <- (pt_add_Inf_r Q), <- (pt_add_neg_r R).
  rewrite !pt_add_assoc by auto using pt_neg_on_curve. rewrite H. reflexivity.
Qed.

Theorem pt_add_cancel_l : forall P Q R, on_curve P -> on_curve Q -> on_curve R ->
  pt_eq (pt_add R P) (pt_add R Q) -> pt_eq P Q.
Proof.
  intros P Q R HP HQ HR H. apply (pt_add_cancel_r P Q R HP HQ HR).
  rewrite (pt_add_comm P R), (pt_add_comm Q R). exact H.
Qed.
