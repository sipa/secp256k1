(** The formulas of secp521r1_gej_add_ge: the unified addition of Brier and Joye, with the
    other slope where the unified one is 0/0, computes the sum of the points. *)
From Stdlib Require Import ZArith Lia Bool Ring Field Setoid Morphisms.
Require Import fv521.Fe fv521.fe_field fv521.curve.
Local Open Scope Z_scope.

Lemma feq_sqr_neq_0 : forall x, ~ feq x 0 -> ~ feq (x ^ 2) 0.
Proof.
  intros x H H2. destruct (feq_mul_0 x x) as [H0 | H0]; [|tauto..].
  rewrite <- H2. ring.
Qed.

Lemma feq_cube_neq_0 : forall x, ~ feq x 0 -> ~ feq (x ^ 3) 0.
Proof.
  intros x H H3. destruct (feq_mul_0 x (x ^ 2)) as [H0 | H0]; [|tauto|].
  - rewrite <- H3. ring.
  - exact (feq_sqr_neq_0 x H H0).
Qed.

Lemma feq_pow4_neq_0 : forall x, ~ feq x 0 -> ~ feq (x ^ 4) 0.
Proof.
  intros x H H4. destruct (feq_mul_0 x (x ^ 3)) as [H0 | H0]; [|tauto|].
  - rewrite <- H4. ring.
  - exact (feq_cube_neq_0 x H H0).
Qed.

Lemma feq_sub_0 : forall x y, feq (x - y) 0 -> feq x y.
Proof. intros x y H. transitivity (x - y + y); [ring|]. rewrite H. ring. Qed.

Lemma feq_sub_neq_0 : forall x y, ~ feq x y -> ~ feq (x - y) 0.
Proof. intros x y H H0. apply H. apply feq_sub_0. exact H0. Qed.

Lemma feq_add_0 : forall x y, feq (x + y) 0 -> feq y (- x).
Proof. intros x y H. transitivity (x + y - x); [ring|]. rewrite H. ring. Qed.

(** Fractions are equal if the cross products are. *)
Lemma fdiv_eq : forall a b c d,
  ~ feq b 0 -> ~ feq d 0 -> feq (a * d) (c * b) -> feq (fdiv a b) (fdiv c d).
Proof.
  intros a b c d Hb Hd H.
  symmetry. apply fdiv_intro; [exact Hb|].
  transitivity (fdiv (c * b) d); [field; exact Hd|].
  rewrite <- H. field. exact Hd.
Qed.

(** The slope of the chord through two points of the curve with different x is the slope of
    the unified formula, if that is defined. *)
Lemma chord_slope_unified : forall x1 y1 x2 y2,
  on_curve (Aff x1 y1) -> on_curve (Aff x2 y2) -> ~ feq x1 x2 -> ~ feq (y1 + y2) 0 ->
  feq (fdiv (y2 - y1) (x2 - x1)) (fdiv (x1 ^ 2 + x1 * x2 + x2 ^ 2 - 3) (y1 + y2)).
Proof.
  cbn [on_curve]. intros x1 y1 x2 y2 H1 H2 Hx Hy.
  apply fdiv_eq; [|exact Hy|].
  - apply feq_sub_neq_0. intro H. apply Hx. symmetry. exact H.
  - transitivity (y2 ^ 2 - y1 ^ 2); [ring|]. rewrite H1, H2. ring.
Qed.

(** The values that secp521r1_gej_impl_add_ge computes for a = (X1, Y1, Z1, inf1) and
    b = (x2, y2), which is not infinity: R and M are numerator and denominator of the unified
    slope, [d] is [degenerate], Ralt and Malt are those of the selected slope, Qv is q and N is
    n. The last three selections put b with z = 1 in place of the result if a is infinity. The
    flag of the result is whether Z3 is zero. *)
Theorem gej_add_ge_correct :
  forall P Q X1 Y1 Z1 inf1 x2 y2 (d : bool) M R Ralt Malt Qv N X3 Y3 Z3,
  gej_pt P X1 Y1 Z1 inf1 -> ge_pt Q x2 y2 false -> on_curve P -> on_curve Q ->
  feq M (Y1 + y2 * Z1 ^ 3) ->
  feq R ((X1 + x2 * Z1 ^ 2) ^ 2 - X1 * (x2 * Z1 ^ 2) - 3 * Z1 ^ 4) ->
  d = feqb M 0 ->
  feq Ralt (if negb d then R else 2 * Y1) ->
  feq Malt (if negb d then M else X1 - x2 * Z1 ^ 2) ->
  feq Qv (- (X1 + x2 * Z1 ^ 2) * Malt ^ 2) ->
  feq N (if d then M else Malt ^ 4) ->
  feq X3 (if inf1 then x2 else Ralt ^ 2 + Qv) ->
  feq Y3 (if inf1 then y2 else - (Ralt * (2 * (Ralt ^ 2 + Qv) + Qv) + N) * 2 ^ 520) ->
  feq Z3 (if inf1 then 1 else Z1 * Malt) ->
  gej_pt (pt_add P Q) X3 Y3 Z3 (feqb Z3 0).
Proof.
  intros [|x1 y1] [|qx qy] X1 Y1 Z1 inf1 x2 y2 d M R Ralt Malt Qv N X3 Y3 Z3;
    cbn [gej_pt ge_pt pt_add]; try (intros _ H; discriminate H).
  - (* a is infinity: the result is b with z = 1 *)
    intros -> (_ & Hx2 & Hy2) _ _ _ _ _ _ _ _ _ HX3 HY3 HZ3. cbn [gej_pt].
    assert (Hz : ~ feq Z3 0) by (rewrite HZ3; exact feq_1_neq_0).
    split; [apply feqb_false; exact Hz|]. split; [exact Hz|].
    split; [rewrite HX3, HZ3, Hx2; ring | rewrite HY3, HZ3, Hy2; ring].
  - intros (-> & Hz & HX1 & HY1) (_ & Hx2 & Hy2) HP HQ HM HR Hd HRalt HMalt HQv HN HX3 HY3 HZ3.
    assert (HM' : feq M ((y1 + qy) * Z1 ^ 3)) by (rewrite HM, HY1, Hy2; ring).
    assert (HT : feq (X1 + x2 * Z1 ^ 2) ((x1 + qx) * Z1 ^ 2)) by (rewrite HX1, Hx2; ring).
    pose proof (feq_cube_neq_0 _ Hz) as Hz3. pose proof (feq_pow4_neq_0 _ Hz) as Hz4.
    destruct d; cbn [negb] in *; symmetry in Hd.
    + (* y1 = -y2: the other slope, 2 y1 / (x1 - x2) *)
      apply feqb_true in Hd.
      assert (Hy : feq qy (- y1)).
      { apply feq_add_0. destruct (feq_mul_0 (y1 + qy) (Z1 ^ 3)) as [H | H];
          [rewrite <- HM'; exact Hd | exact H | tauto]. }
      assert (HRalt' : feq Ralt (2 * y1 * Z1 ^ 3)) by (rewrite HRalt, HY1; ring).
      assert (HMalt' : feq Malt ((x1 - qx) * Z1 ^ 2)) by (rewrite HMalt, HX1, Hx2; ring).
      assert (HN' : feq N 0) by (rewrite HN; exact Hd).
      assert (HZ3' : feq Z3 ((x1 - qx) * Z1 ^ 3)) by (rewrite HZ3, HMalt'; ring).
      rewrite HT, HMalt' in HQv. rewrite HRalt', HQv in HX3. rewrite HRalt', HQv, HN' in HY3.
      destruct (feq_dec x1 qx) as [Hx | Hx].
      * (* the same x: opposite points, or a point of order 2 and itself *)
        assert (Hinf : feqb Z3 0 = true) by (apply feqb_true; rewrite HZ3', Hx; ring).
        rewrite Hinf. apply feqb_true in Hx. rewrite Hx.
        destruct (feqb y1 qy) eqn:Hyy; cbn [pt_double gej_pt]; [|reflexivity].
        apply feqb_true in Hyy.
        assert (Hy0 : feqb y1 0 = true).
        { apply feqb_true.
          destruct (feq_mul_0 2 y1) as [H | H]; [|exfalso; exact (feq_2_neq_0 H) | exact H].
          transitivity (y1 - - y1); [ring|]. rewrite <- Hy, Hyy. ring. }
        rewrite Hy0. reflexivity.
      * (* the chord *)
        assert (Hz3n : ~ feq Z3 0).
        { rewrite HZ3'. apply feq_mul_neq_0; [apply feq_sub_neq_0; exact Hx | exact Hz3]. }
        assert (Hxn : ~ feq (qx - x1) 0).
        { apply feq_sub_neq_0. intro H. apply Hx. symmetry. exact H. }
        apply feqb_false in Hx. rewrite Hx. cbn [gej_pt].
        split; [apply feqb_false; exact Hz3n|]. split; [exact Hz3n|].
        rewrite HX3, HY3, HZ3', Hy.
        split; field; exact Hxn.
    + (* y1 <> -y2: the unified slope *)
      apply feqb_false in Hd.
      assert (Hys : ~ feq (y1 + qy) 0).
      { intro H. apply Hd. rewrite HM', H. ring. }
      assert (HRalt' : feq Ralt ((x1 ^ 2 + x1 * qx + qx ^ 2 - 3) * Z1 ^ 4))
        by (rewrite HRalt, HR, HX1, Hx2; ring).
      assert (HMalt' : feq Malt ((y1 + qy) * Z1 ^ 3)) by (rewrite HMalt; exact HM').
      assert (HN' : feq N (((y1 + qy) * Z1 ^ 3) ^ 4)) by (rewrite HN, HMalt'; reflexivity).
      assert (HZ3' : feq Z3 ((y1 + qy) * Z1 ^ 4)) by (rewrite HZ3, HMalt'; ring).
      rewrite HT, HMalt' in HQv.
      assert (Hz3n : ~ feq Z3 0).
      { rewrite HZ3'. apply feq_mul_neq_0; [exact Hys | exact Hz4]. }
      assert (Hinf : feqb Z3 0 = false) by (apply feqb_false; exact Hz3n).
      rewrite Hinf.
      destruct (feq_dec x1 qx) as [Hx | Hx].
      * (* the same point: the unified slope is that of the tangent *)
        assert (Hyy : feq y1 qy).
        { destruct (feq_dec y1 qy) as [H | H]; [exact H|]. exfalso. apply Hys.
          rewrite (same_x_opposite x1 y1 qx qy HP HQ Hx H). ring. }
        assert (Hy0 : ~ feq y1 0).
        { intro H. apply Hys. rewrite <- Hyy, H. ring. }
        rewrite HRalt', HQv in HX3. rewrite HRalt', HQv, HN' in HY3.
        rewrite <- Hx, <- Hyy in HX3, HY3. rewrite <- Hyy in HZ3'.
        apply feqb_true in Hx. rewrite Hx.
        apply feqb_true in Hyy. rewrite Hyy.
        cbn [pt_double]. apply feqb_false in Hy0. rewrite Hy0. apply feqb_false in Hy0.
        cbv zeta. cbn [gej_pt].
        split; [reflexivity|]. split; [exact Hz3n|].
        rewrite HX3, HY3, HZ3'.
        split; field; auto using feq_2_neq_0.
      * (* the chord: its slope is the unified one by the equation of the curve *)
        assert (Hxn : ~ feq (qx - x1) 0).
        { apply feq_sub_neq_0. intro H. apply Hx. symmetry. exact H. }
        assert (HRalt'' : feq Ralt (fdiv (qy - y1) (qx - x1) * (y1 + qy) * Z1 ^ 4)).
        { rewrite HRalt', (chord_slope_unified x1 y1 qx qy HP HQ Hx Hys). field. exact Hys. }
        rewrite HRalt'', HQv in HX3. rewrite HRalt'', HQv, HN' in HY3.
        apply feqb_false in Hx. rewrite Hx. cbn [gej_pt].
        split; [reflexivity|]. split; [exact Hz3n|].
        rewrite HX3, HY3, HZ3'.
        split; field; exact Hxn.
Qed.
