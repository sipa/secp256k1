(** Pure lemmas for the group functions that convert to affine coordinates, test the curve
    equation, compare points, and compute the point with a given x coordinate. *)
From Stdlib Require Import ZArith Lia Bool Zpow_facts Ring Field Setoid Morphisms.
Require Import fv521.Fe fv521.fe_field fv521.curve.
Local Open Scope Z_scope.

(** The candidate square root depends only on the residue class. *)
Lemma fsqrt_feq : forall a b, feq a b -> fsqrt a = fsqrt b.
Proof.
  intros a b H. unfold fsqrt, feq in *.
  rewrite (Zpower_mod a), (Zpower_mod b) by (pose proof p521_gt_1; lia).
  rewrite H. reflexivity.
Qed.

(** [finv] and [fsqrt] are powers with large exponents. They must stay folded: [ring] loops when
    it tries to unfold them in a term that it takes as an atom. *)
Opaque finv fsqrt.

(** ** The test for congruence *)

#[export] Instance feqb_Proper : Proper (feq ==> feq ==> eq) feqb.
Proof. intros x x' Hx y y' Hy. unfold feqb, feq in *. rewrite Hx, Hy. reflexivity. Qed.

(** The result of secp521r1_fe_equal, for congruent arguments. *)
Lemma feqb_mod : forall a b a' b', feq a a' -> feq b b' ->
  (a mod p521 =? b mod p521) = feqb a' b'.
Proof. intros a b a' b' Ha Hb. change (feqb a b = feqb a' b'). rewrite Ha, Hb. reflexivity. Qed.

(** ** Jacobian to affine coordinates *)

(** The formulas of secp521r1_ge_set_gej: (X / Z^2, Y / Z^3). The result is also the point in
    Jacobian coordinates with z = 1. *)
Lemma jac_to_affine : forall P X Y Zc inf x y,
  gej_pt P X Y Zc inf ->
  feq x (X * finv Zc ^ 2) -> feq y (Y * finv Zc ^ 3) ->
  ge_pt P x y inf /\ gej_pt P x y 1 inf.
Proof.
  intros [|px py] X Y Zc inf x y; cbn [gej_pt ge_pt]; [tauto|].
  intros (-> & Hz & HX & HY) Hx Hy.
  assert (Hx' : feq x px). { rewrite Hx, HX. field. exact Hz. }
  assert (Hy' : feq y py). { rewrite Hy, HY. field. exact Hz. }
  repeat split; auto.
  - exact feq_1_neq_0.
  - rewrite Hx'. ring.
  - rewrite Hy'. ring.
Qed.

(** A point with the flag infinity is the point at infinity, in any coordinates. *)
Lemma gej_pt_inf_true : forall P X Y Zc X' Y' Z',
  gej_pt P X Y Zc true -> ge_pt P 0 0 true /\ gej_pt P X' Y' Z' true.
Proof.
  intros [|px py] X Y Zc X' Y' Z'; cbn [gej_pt ge_pt]; [tauto|].
  intros (H & _). discriminate.
Qed.

(** ** Comparison of points in affine coordinates *)

(** What secp521r1_ge_eq_var returns. *)
Lemma ge_eq_correct : forall P Q x1 y1 inf1 x2 y2 inf2 e,
  e = (if Bool.eqb inf1 inf2
       then (if inf1 then true else andb (feqb x1 x2) (feqb y1 y2)) else false) ->
  ge_pt P x1 y1 inf1 -> ge_pt Q x2 y2 inf2 -> (e = true <-> pt_eq P Q).
Proof.
  intros [|px py] [|qx qy] x1 y1 inf1 x2 y2 inf2 e ->; cbn [ge_pt pt_eq].
  - intros -> ->. cbn [Bool.eqb]. tauto.
  - intros -> (-> & _). cbn [Bool.eqb]. split; [discriminate | tauto].
  - intros (-> & _) ->. cbn [Bool.eqb]. split; [discriminate | tauto].
  - intros (-> & Hx1 & Hy1) (-> & Hx2 & Hy2). cbn [Bool.eqb].
    rewrite andb_true_iff, !feqb_true. rewrite Hx1, Hy1, Hx2, Hy2. tauto.
Qed.

(** ** The point with a given x coordinate *)

(** What secp521r1_fe_sqrt returns. *)
Lemma fsqrt_ret : forall a c, feq a c ->
  ((fsqrt a * fsqrt a) mod p521 =? a mod p521) = feqb (fsqrt c ^ 2) c.
Proof.
  intros a c H. rewrite (fsqrt_feq a c H). apply feqb_mod; [ring | exact H].
Qed.

Lemma odd_p521 : Z.odd p521 = true.
Proof. reflexivity. Qed.

(** p is odd, so x and p - x have different parities. *)
Lemma odd_opp_mod : forall s, ~ feq s 0 -> Z.odd ((- s) mod p521) = negb (Z.odd (s mod p521)).
Proof.
  intros s Hs.
  assert (H : s mod p521 <> 0).
  { intro H. apply Hs. unfold feq. rewrite H. reflexivity. }
  rewrite Z.mod_opp_l_nz by (try assumption; pose proof p521_gt_1; lia).
  rewrite Z.odd_sub, odd_p521. reflexivity.
Qed.

(** The y coordinate of secp521r1_ge_set_xo_var: the candidate square root if it has the
    parity [odd], and its opposite if not. *)
Lemma set_xo_same : forall a c (odd : bool),
  feq a c -> Z.odd (fsqrt a mod p521) = odd ->
  feq (fsqrt a ^ 2) (fsqrt c ^ 2) /\ (~ feq (fsqrt a) 0 -> Z.odd (fsqrt a mod p521) = odd).
Proof.
  intros a c odd H Ho. rewrite (fsqrt_feq a c H) in *. split; [reflexivity | auto].
Qed.

Lemma set_xo_opp : forall a c (odd : bool),
  feq a c -> Z.odd (fsqrt a mod p521) <> odd ->
  feq ((- fsqrt a) ^ 2) (fsqrt c ^ 2) /\
  (~ feq (- fsqrt a) 0 -> Z.odd ((- fsqrt a) mod p521) = odd).
Proof.
  intros a c odd H Ho. rewrite (fsqrt_feq a c H) in *. split; [ring|].
  intros Hn. rewrite odd_opp_mod.
  - destruct (Z.odd (fsqrt c mod p521)), odd; try reflexivity; exfalso; apply Ho; reflexivity.
  - intro H0. apply Hn. rewrite H0. reflexivity.
Qed.

(** ** Comparison of points through the sum -P + Q *)

Lemma gej_pt_neg : forall P X Y Zc inf, gej_pt P X Y Zc inf -> gej_pt (pt_neg P) X (- Y) Zc inf.
Proof.
  intros [|px py] X Y Zc inf; cbn [gej_pt pt_neg]; [tauto|].
  intros (-> & Hz & HX & HY). repeat split; auto. rewrite HY. ring.
Qed.

Lemma pt_odd_neg : forall P, pt_odd P -> pt_odd (pt_neg P).
Proof.
  intros [|px py]; cbn [pt_odd pt_neg]; [tauto|].
  intros Hy H. apply Hy. transitivity (- - py); [ring|]. rewrite H. ring.
Qed.

(** For points of the curve, the sum of -P and Q is infinity exactly if P and Q are equal. *)
Lemma pt_add_neg_inf : forall P Q, on_curve P -> on_curve Q ->
  (pt_add (pt_neg P) Q = Inf <-> pt_eq P Q).
Proof.
  intros [|x1 y1] [|x2 y2]; cbn [on_curve pt_neg pt_add pt_eq]; intros H1 H2.
  - tauto.
  - split; [discriminate | tauto].
  - split; [discriminate | tauto].
  - destruct (feqb x1 x2) eqn:Ex.
    + apply feqb_true in Ex.
      destruct (feqb (- y1) y2) eqn:Ey.
      * apply feqb_true in Ey. cbn [pt_double].
        destruct (feqb (- y1) 0) eqn:E0.
        -- apply feqb_true in E0. split; [intros _ | reflexivity].
           split; [exact Ex|].
           rewrite <- Ey. transitivity (- - y1); [ring|]. rewrite E0. ring.
        -- apply feqb_false in E0. split; [discriminate|]. intros [_ Hy].
           exfalso. apply E0.
           assert (H0 : feq (2 * y1) 0).
           { transitivity (y1 - - y1); [ring|]. rewrite Ey, Hy. ring. }
           destruct (feq_mul_0 _ _ H0) as [H | H]; [exfalso; exact (feq_2_neq_0 H)|].
           rewrite H. ring.
      * apply feqb_false in Ey. split; [intros _ | reflexivity].
        split; [exact Ex|].
        assert (Hc : on_curve (Aff x1 (- y1))).
        { cbn [on_curve]. rewrite <- H1. ring. }
        pose proof (same_x_opposite x1 (- y1) x2 y2 Hc H2 Ex Ey) as H.
        transitivity (- - y1); [ring|]. rewrite H. ring.
    + apply feqb_false in Ex. split; [discriminate|]. intros [Hx _]. contradiction.
Qed.

Lemma gej_pt_inf_iff : forall P X Y Zc inf, gej_pt P X Y Zc inf -> (inf = true <-> P = Inf).
Proof.
  intros [|px py] X Y Zc inf; cbn [gej_pt].
  - intros ->. tauto.
  - intros (-> & _). split; discriminate.
Qed.

(** What secp521r1_gej_eq_var and secp521r1_gej_eq_ge_var return: the flag infinity of the
    sum -P + Q. *)
Lemma gej_eq_from_sum : forall P Q X3 Y3 Z3 inf3,
  on_curve P -> on_curve Q ->
  gej_pt (pt_add (pt_neg P) Q) X3 Y3 Z3 inf3 -> (inf3 = true <-> pt_eq P Q).
Proof.
  intros P Q X3 Y3 Z3 inf3 HP HQ H.
  rewrite (gej_pt_inf_iff _ _ _ _ _ H). apply pt_add_neg_inf; assumption.
Qed.
