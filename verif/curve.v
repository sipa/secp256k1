(** The curve secp521r1, y^2 = x^3 - 3 x + b over the integers modulo p, and its points in
    Jacobian coordinates. Coordinates are integers that stand for their residue classes. *)
From Stdlib Require Import ZArith Lia Bool Ring Field Setoid Morphisms.
Require Import fv521.Fe fv521.fe_field.
Local Open Scope Z_scope.

Definition b521 : Z :=
  0x0051953eb9618e1c9a1f929a21a0b68540eea2da725b99b315f3b8b489918ef109e156193951ec7e937b1652c0bd3bb1bf073573df883d2c34f1ef451fd46b503f00.

Inductive point : Set :=
  | Inf : point
  | Aff : Z -> Z -> point.

Definition on_curve (P : point) : Prop :=
  match P with
  | Inf => True
  | Aff x y => feq (y ^ 2) (x ^ 3 - 3 * x + b521)
  end.

(** Points are equal if their coordinates are congruent. *)
Definition pt_eq (P Q : point) : Prop :=
  match P, Q with
  | Inf, Inf => True
  | Aff x y, Aff x' y' => feq x x' /\ feq y y'
  | _, _ => False
  end.

Definition pt_neg (P : point) : point :=
  match P with
  | Inf => Inf
  | Aff x y => Aff x (- y)
  end.

(** The tangent rule. A point with y = 0 has order 2. *)
Definition pt_double (P : point) : point :=
  match P with
  | Inf => Inf
  | Aff x y =>
      if feqb y 0 then Inf
      else let l := fdiv (3 * x ^ 2 - 3) (2 * y) in
           let x3 := l ^ 2 - 2 * x in
           Aff x3 (l * (x - x3) - y)
  end.

(** The chord rule, the tangent rule for equal points, and infinity for the sum of points with
    the same x and different y: on the curve these are opposite points ([same_x_opposite]). *)
Definition pt_add (P Q : point) : point :=
  match P, Q with
  | Inf, _ => Q
  | _, Inf => P
  | Aff x1 y1, Aff x2 y2 =>
      if feqb x1 x2 then (if feqb y1 y2 then pt_double P else Inf)
      else let l := fdiv (y2 - y1) (x2 - x1) in
           let x3 := l ^ 2 - x1 - x2 in
           Aff x3 (l * (x1 - x3) - y1)
  end.

Lemma same_x_opposite : forall x1 y1 x2 y2,
  on_curve (Aff x1 y1) -> on_curve (Aff x2 y2) -> feq x1 x2 -> ~ feq y1 y2 -> feq y1 (- y2).
Proof.
  cbn [on_curve]. intros x1 y1 x2 y2 H1 H2 Hx Hy.
  assert (H : feq ((y1 - y2) * (y1 + y2)) 0).
  { transitivity (y1 ^ 2 - y2 ^ 2); [ring|]. rewrite H1, H2, Hx. ring. }
  destruct (feq_mul_0 _ _ H) as [H0 | H0].
  - exfalso. apply Hy. transitivity (y1 - y2 + y2); [ring|]. rewrite H0. ring.
  - transitivity (y1 + y2 - y2); [ring|]. rewrite H0. ring.
Qed.

(** ** Affine and Jacobian coordinates *)

(** The affine coordinates [x], [y] and the flag [inf] are those of the point [P]. *)
Definition ge_pt (P : point) (x y : Z) (inf : bool) : Prop :=
  match P with
  | Inf => inf = true
  | Aff px py => inf = false /\ feq x px /\ feq y py
  end.

(** The Jacobian coordinates [X], [Y], [Zc] and the flag [inf] are those of the point [P]:
    (X / Zc^2, Y / Zc^3). *)
Definition gej_pt (P : point) (X Y Zc : Z) (inf : bool) : Prop :=
  match P with
  | Inf => inf = true
  | Aff px py => inf = false /\ ~ feq Zc 0 /\ feq X (px * Zc ^ 2) /\ feq Y (py * Zc ^ 3)
  end.

(** The point is not of order 2. All points of secp521r1 other than infinity are such points,
    because the order of the curve is odd. *)
Definition pt_odd (P : point) : Prop :=
  match P with
  | Inf => True
  | Aff _ y => ~ feq y 0
  end.

Lemma ge_pt_gej_pt : forall P x y inf, ge_pt P x y inf -> gej_pt P x y 1 inf.
Proof.
  intros [|px py] x y inf; cbn [ge_pt gej_pt]; [tauto|].
  intros (-> & Hx & Hy). repeat split.
  - exact feq_1_neq_0.
  - rewrite Hx. ring.
  - rewrite Hy. ring.
Qed.

(** ** Doubling *)

(** The formulas of secp521r1_gej_double, with L = 3/2 (X^2 - Z^4). *)
Lemma jac_double_correct : forall P X Y Zc inf L X3 Y3 Z3,
  gej_pt P X Y Zc inf -> pt_odd P ->
  feq (2 * L) (3 * (X ^ 2 - Zc ^ 4)) ->
  feq X3 (L ^ 2 - 2 * X * Y ^ 2) ->
  feq Y3 (- (L * (X3 - X * Y ^ 2) + Y ^ 4)) ->
  feq Z3 (Y * Zc) ->
  gej_pt (pt_double P) X3 Y3 Z3 inf.
Proof.
  intros [|px py] X Y Zc inf L X3 Y3 Z3; cbn [gej_pt pt_double pt_odd]; [tauto|].
  intros (-> & Hz & HX & HY) Hy HL HX3 HY3 HZ3.
  apply feqb_false in Hy. rewrite Hy. apply feqb_false in Hy. cbv zeta. cbn [gej_pt].
  apply fdiv_intro in HL; [|exact feq_2_neq_0].
  rewrite HX3 in HY3. rewrite HX3, HY3, HZ3. rewrite HL. rewrite HX, HY.
  split; [reflexivity|]. split; [|split].
  - apply feq_mul_neq_0; [|exact Hz].
    apply feq_mul_neq_0; [exact Hy|].
    intro H. apply Hz. destruct (feq_mul_0 (Zc ^ 2) Zc) as [H0 | H0]; [|destruct (feq_mul_0 Zc Zc)|]; auto.
    + rewrite <- H. ring.
    + rewrite <- H0. ring.
  - field. repeat split; auto using feq_2_neq_0.
  - field. repeat split; auto using feq_2_neq_0.
Qed.
