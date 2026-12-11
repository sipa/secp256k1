(** The addition of points in Jacobian coordinates: the formulas of secp521r1_gej_add_var and
    secp521r1_gej_add_ge_var compute the affine group law [pt_add]. *)
From Stdlib Require Import ZArith Lia Bool Ring Field Setoid Morphisms.
Require Import fv521.Fe fv521.fe_field fv521.curve.
Local Open Scope Z_scope.

(** The test of secp521r1_fe_normalizes_to_zero. *)
Lemma mod_eqb_0_true : forall x, (x mod p521 =? 0) = true -> feq x 0.
Proof. intros x H. apply (feqb_true x 0). exact H. Qed.

Lemma mod_eqb_0_false : forall x, (x mod p521 =? 0) = false -> ~ feq x 0.
Proof. intros x H. apply (feqb_false x 0). exact H. Qed.

(** ** Infinity *)

Lemma gej_pt_inf : forall P X Y Zc, gej_pt P X Y Zc true -> P = Inf.
Proof. intros [|px py] X Y Zc; cbn [gej_pt]; [reflexivity|]. intros (H & _). discriminate. Qed.

(** The double of infinity. *)
Lemma jac_double_inf : forall P X Y Zc X3 Y3 Z3,
  gej_pt P X Y Zc true -> gej_pt (pt_double P) X3 Y3 Z3 true.
Proof. intros P X Y Zc X3 Y3 Z3 H. rewrite (gej_pt_inf _ _ _ _ H). reflexivity. Qed.

(** The sum with infinity. *)
Lemma jac_add_inf_l : forall P Q X1 Y1 Z1 X2 Y2 Z2 inf2,
  gej_pt P X1 Y1 Z1 true -> gej_pt Q X2 Y2 Z2 inf2 -> gej_pt (pt_add P Q) X2 Y2 Z2 inf2.
Proof. intros P Q X1 Y1 Z1 X2 Y2 Z2 inf2 H HQ. rewrite (gej_pt_inf _ _ _ _ H). exact HQ. Qed.

Lemma jac_add_inf_r : forall P Q X1 Y1 Z1 X2 Y2 Z2 inf1,
  gej_pt P X1 Y1 Z1 inf1 -> gej_pt Q X2 Y2 Z2 true -> gej_pt (pt_add P Q) X1 Y1 Z1 inf1.
Proof.
  intros P Q X1 Y1 Z1 X2 Y2 Z2 inf1 HP H. rewrite (gej_pt_inf _ _ _ _ H).
  destruct P; exact HP.
Qed.

(** ** The values h and i of the C code *)

Lemma pow2_neq_0 : forall z, ~ feq z 0 -> ~ feq (z ^ 2) 0.
Proof.
  intros z Hz H. destruct (feq_mul_0 z z) as [H0 | H0]; [|tauto..].
  rewrite <- H. ring.
Qed.

Lemma pow3_neq_0 : forall z, ~ feq z 0 -> ~ feq (z ^ 3) 0.
Proof.
  intros z Hz H. destruct (feq_mul_0 (z ^ 2) z) as [H0 | H0]; [| |tauto].
  - rewrite <- H. ring.
  - exact (pow2_neq_0 z Hz H0).
Qed.

(** h = (x2 - x1) Z1^2 Z2^2 is 0 if and only if the x coordinates are equal. *)
Lemma jac_h_zero : forall px qx X1 Z1 X2 Z2 H,
  ~ feq Z1 0 -> ~ feq Z2 0 -> feq X1 (px * Z1 ^ 2) -> feq X2 (qx * Z2 ^ 2) ->
  feq H (X2 * Z1 ^ 2 - X1 * Z2 ^ 2) ->
  (feq H 0 <-> feq px qx).
Proof.
  intros px qx X1 Z1 X2 Z2 H Hz1 Hz2 HX1 HX2 HH.
  assert (E : feq H ((qx - px) * (Z1 ^ 2 * Z2 ^ 2))) by (rewrite HH, HX1, HX2; ring).
  split; intro H0.
  - rewrite E in H0. destruct (feq_mul_0 _ _ H0) as [H1 | H1].
    + transitivity (px + (qx - px)); [rewrite H1; ring | ring].
    + exfalso. revert H1. apply feq_mul_neq_0; apply pow2_neq_0; assumption.
  - rewrite E, H0. ring.
Qed.

(** i = (y1 - y2) Z1^3 Z2^3 is 0 if and only if the y coordinates are equal. *)
Lemma jac_i_zero : forall py qy Y1 Z1 Y2 Z2 I,
  ~ feq Z1 0 -> ~ feq Z2 0 -> feq Y1 (py * Z1 ^ 3) -> feq Y2 (qy * Z2 ^ 3) ->
  feq I (Y1 * Z2 ^ 3 - Y2 * Z1 ^ 3) ->
  (feq I 0 <-> feq py qy).
Proof.
  intros py qy Y1 Z1 Y2 Z2 I Hz1 Hz2 HY1 HY2 HI.
  assert (E : feq I ((py - qy) * (Z1 ^ 3 * Z2 ^ 3))) by (rewrite HI, HY1, HY2; ring).
  split; intro H0.
  - rewrite E in H0. destruct (feq_mul_0 _ _ H0) as [H1 | H1].
    + transitivity (qy + (py - qy)); [ring | rewrite H1; ring].
    + exfalso. revert H1. apply feq_mul_neq_0; apply pow3_neq_0; assumption.
  - rewrite E, H0. ring.
Qed.

(** ** The cases of the addition of two points that are not infinity *)

(** Equal points: the sum is the double. *)
Lemma jac_add_double : forall P Q X1 Y1 Z1 X2 Y2 Z2 H I,
  gej_pt P X1 Y1 Z1 false -> gej_pt Q X2 Y2 Z2 false ->
  feq H 0 -> feq I 0 ->
  feq H (X2 * Z1 ^ 2 - X1 * Z2 ^ 2) ->
  feq I (Y1 * Z2 ^ 3 - Y2 * Z1 ^ 3) ->
  pt_add P Q = pt_double P.
Proof.
  intros [|px py] [|qx qy] X1 Y1 Z1 X2 Y2 Z2 H I; cbn [gej_pt]; try discriminate.
  intros (_ & Hz1 & HX1 & HY1) (_ & Hz2 & HX2 & HY2) H0 I0 HH HI.
  apply (jac_h_zero px qx X1 Z1 X2 Z2 H Hz1 Hz2 HX1 HX2 HH) in H0.
  apply (jac_i_zero py qy Y1 Z1 Y2 Z2 I Hz1 Hz2 HY1 HY2 HI) in I0.
  apply feqb_true in H0, I0. cbn [pt_add]. rewrite H0, I0. reflexivity.
Qed.

(** Points with the same x and different y: the sum is infinity. *)
Lemma jac_add_opposite : forall P Q X1 Y1 Z1 X2 Y2 Z2 H I,
  gej_pt P X1 Y1 Z1 false -> gej_pt Q X2 Y2 Z2 false ->
  feq H 0 -> ~ feq I 0 ->
  feq H (X2 * Z1 ^ 2 - X1 * Z2 ^ 2) ->
  feq I (Y1 * Z2 ^ 3 - Y2 * Z1 ^ 3) ->
  pt_add P Q = Inf.
Proof.
  intros [|px py] [|qx qy] X1 Y1 Z1 X2 Y2 Z2 H I; cbn [gej_pt]; try discriminate.
  intros (_ & Hz1 & HX1 & HY1) (_ & Hz2 & HX2 & HY2) H0 I0 HH HI.
  apply (jac_h_zero px qx X1 Z1 X2 Z2 H Hz1 Hz2 HX1 HX2 HH) in H0.
  rewrite (jac_i_zero py qy Y1 Z1 Y2 Z2 I Hz1 Hz2 HY1 HY2 HI) in I0.
  apply feqb_true in H0. apply feqb_false in I0. cbn [pt_add]. rewrite H0, I0. reflexivity.
Qed.

(** Points with different x: the chord rule, with U1 = X1 Z2^2, S1 = Y1 Z2^3,
    h = X2 Z1^2 - U1 and i = S1 - Y2 Z1^3. *)
Lemma jac_add_correct : forall P Q X1 Y1 Z1 X2 Y2 Z2 H I X3 Y3 Z3,
  gej_pt P X1 Y1 Z1 false -> gej_pt Q X2 Y2 Z2 false ->
  ~ feq H 0 ->
  feq H (X2 * Z1 ^ 2 - X1 * Z2 ^ 2) ->
  feq I (Y1 * Z2 ^ 3 - Y2 * Z1 ^ 3) ->
  feq X3 (I ^ 2 - H ^ 3 - 2 * (X1 * Z2 ^ 2) * H ^ 2) ->
  feq Y3 (I * (X3 - X1 * Z2 ^ 2 * H ^ 2) - H ^ 3 * (Y1 * Z2 ^ 3)) ->
  feq Z3 (Z1 * (H * Z2)) ->
  gej_pt (pt_add P Q) X3 Y3 Z3 false.
Proof.
  intros [|px py] [|qx qy] X1 Y1 Z1 X2 Y2 Z2 H I X3 Y3 Z3; cbn [gej_pt]; try discriminate.
  intros (_ & Hz1 & HX1 & HY1) (_ & Hz2 & HX2 & HY2) H0 HH HI HX3 HY3 HZ3.
  assert (Hx : ~ feq px qx).
  { intro E. apply H0. apply (jac_h_zero px qx X1 Z1 X2 Z2 H Hz1 Hz2 HX1 HX2 HH). exact E. }
  assert (Hd : ~ feq (qx - px) 0).
  { intro E. apply Hx. transitivity (px + (qx - px)); [rewrite E; ring | ring]. }
  assert (Hz3 : ~ feq (Z1 * (H * Z2)) 0).
  { apply feq_mul_neq_0; [exact Hz1|]. apply feq_mul_neq_0; assumption. }
  apply feqb_false in Hx. cbn [pt_add]. rewrite Hx. cbv zeta. cbn [gej_pt].
  rewrite HX3 in HY3. rewrite HX3, HY3, HZ3. rewrite HI, HH. rewrite HX1, HY1, HX2, HY2.
  split; [reflexivity|]. split; [|split].
  - rewrite HH, HX1, HX2 in Hz3. exact Hz3.
  - field. exact Hd.
  - field. exact Hd.
Qed.

(** The same for a second point in affine coordinates, which is the case Z2 = 1. *)
Lemma jac_add_ge_correct : forall P Q X1 Y1 Z1 x2 y2 H I X3 Y3 Z3,
  gej_pt P X1 Y1 Z1 false -> ge_pt Q x2 y2 false ->
  ~ feq H 0 ->
  feq H (x2 * Z1 ^ 2 - X1) ->
  feq I (Y1 - y2 * Z1 ^ 3) ->
  feq X3 (I ^ 2 - H ^ 3 - 2 * X1 * H ^ 2) ->
  feq Y3 (I * (X3 - X1 * H ^ 2) - H ^ 3 * Y1) ->
  feq Z3 (Z1 * H) ->
  gej_pt (pt_add P Q) X3 Y3 Z3 false.
Proof.
  intros P Q X1 Y1 Z1 x2 y2 H I X3 Y3 Z3 HP HQ H0 HH HI HX3 HY3 HZ3.
  apply ge_pt_gej_pt in HQ.
  apply (jac_add_correct P Q X1 Y1 Z1 x2 y2 1 H I X3 Y3 Z3 HP HQ H0).
  - rewrite HH. ring.
  - rewrite HI. ring.
  - rewrite HX3. ring.
  - rewrite HY3. ring.
  - rewrite HZ3. ring.
Qed.

Lemma jac_add_ge_double : forall P Q X1 Y1 Z1 x2 y2 H I,
  gej_pt P X1 Y1 Z1 false -> ge_pt Q x2 y2 false ->
  feq H 0 -> feq I 0 ->
  feq H (x2 * Z1 ^ 2 - X1) -> feq I (Y1 - y2 * Z1 ^ 3) ->
  pt_add P Q = pt_double P.
Proof.
  intros P Q X1 Y1 Z1 x2 y2 H I HP HQ H0 I0 HH HI.
  apply ge_pt_gej_pt in HQ.
  apply (jac_add_double P Q X1 Y1 Z1 x2 y2 1 H I HP HQ H0 I0).
  - rewrite HH. ring.
  - rewrite HI. ring.
Qed.

Lemma jac_add_ge_opposite : forall P Q X1 Y1 Z1 x2 y2 H I,
  gej_pt P X1 Y1 Z1 false -> ge_pt Q x2 y2 false ->
  feq H 0 -> ~ feq I 0 ->
  feq H (x2 * Z1 ^ 2 - X1) -> feq I (Y1 - y2 * Z1 ^ 3) ->
  pt_add P Q = Inf.
Proof.
  intros P Q X1 Y1 Z1 x2 y2 H I HP HQ H0 I0 HH HI.
  apply ge_pt_gej_pt in HQ.
  apply (jac_add_opposite P Q X1 Y1 Z1 x2 y2 1 H I HP HQ H0 I0).
  - rewrite HH. ring.
  - rewrite HI. ring.
Qed.

(** The sum with infinity, for a second point in affine coordinates. *)
Lemma jac_add_ge_inf_l : forall P Q X1 Y1 Z1 x2 y2 inf2,
  gej_pt P X1 Y1 Z1 true -> ge_pt Q x2 y2 inf2 -> gej_pt (pt_add P Q) x2 y2 1 inf2.
Proof.
  intros P Q X1 Y1 Z1 x2 y2 inf2 HP HQ. apply ge_pt_gej_pt in HQ.
  exact (jac_add_inf_l P Q X1 Y1 Z1 x2 y2 1 inf2 HP HQ).
Qed.

Lemma jac_add_ge_inf_r : forall P Q X1 Y1 Z1 x2 y2 inf1,
  gej_pt P X1 Y1 Z1 inf1 -> ge_pt Q x2 y2 true -> gej_pt (pt_add P Q) X1 Y1 Z1 inf1.
Proof.
  intros P Q X1 Y1 Z1 x2 y2 inf1 HP HQ. apply ge_pt_gej_pt in HQ.
  exact (jac_add_inf_r P Q X1 Y1 Z1 x2 y2 1 inf1 HP HQ).
Qed.
