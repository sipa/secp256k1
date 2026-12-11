(** The order of the group of secp521r1: the curve has exactly n points ([curve_card_n521]),
    n times a point of the curve is infinity ([on_curve_n_torsion]), and the points other
    than infinity have order n ([pt_mul_Inf_iff]).

    The points are a finite group with N <= 2 p + 1 < 3 n elements, and N times a point is
    infinity (co_group.v, with the Coqprime library). n G is infinity for the base point G
    (co_gorder.v, by computation) and n is prime (n521_prime.v), so G has order n and n
    divides N. So N is n or 2 n, and N is odd, because the curve has no point with y = 0
    (curve_order2.v). *)
From Stdlib Require Import ZArith Lia Znumtheory Setoid Morphisms.
Require Import fv521.Fe fv521.fe_field fv521.curve fv521.cg_group fv521.Sc fv521.Ecm.
Require Import fv521.generated.n521_prime.
Require Export fv521.co_gorder fv521.co_group.
Local Open Scope Z_scope.

(** ** Points P with n P = infinity *)

Lemma n_torsion_mul : forall P q, on_curve P -> n_torsion P ->
  pt_eq (pt_mul (q * n521) P) Inf.
Proof.
  intros P q HP HT. unfold n_torsion in HT.
  rewrite pt_mul_mul by exact HP. rewrite HT, pt_mul_Inf. reflexivity.
Qed.

(** Such a point, if it is not infinity, has order n: n is prime. *)
Theorem n_torsion_order : forall P k, on_curve P -> n_torsion P -> ~ pt_eq P Inf ->
  (pt_eq (pt_mul k P) Inf <-> (n521 | k)).
Proof.
  intros P k HP HT HP0. split.
  - intro Hk. destruct (Zdivide_dec n521 k) as [Hd | Hd]; [exact Hd|].
    exfalso. apply HP0.
    destruct (rel_prime_bezout _ _ (prime_rel_prime _ n521_prime _ Hd)) as [u v Huv].
    assert (E : pt_eq (pt_mul (u * n521 + v * k) P) Inf).
    { rewrite pt_mul_add by exact HP. rewrite n_torsion_mul by assumption.
      rewrite pt_mul_mul by exact HP. rewrite Hk, pt_mul_Inf. reflexivity. }
    rewrite Huv, pt_mul_1 in E. exact E.
  - intros [q ->]. apply n_torsion_mul; assumption.
Qed.

(** ** The base point *)

Lemma G521_not_Inf : ~ pt_eq G521 Inf.
Proof. intro H. exact H. Qed.

(** G has order n. *)
Theorem G521_mul_Inf : forall k, pt_eq (pt_mul k G521) Inf <-> (n521 | k).
Proof.
  intro k. apply n_torsion_order; [exact G521_on_curve | exact G521_order | exact G521_not_Inf].
Qed.

(** ** The number of points *)

Lemma p521_n521 : 2 * p521 + 1 < 3 * n521.
Proof. reflexivity. Qed.

Theorem curve_card_n521 : curve_card = n521.
Proof.
  assert (Hd : (n521 | curve_card)).
  { apply G521_mul_Inf. apply pt_mul_curve_card. exact G521_on_curve. }
  destruct Hd as [q Hq]. destruct curve_card_odd as [j Hj].
  pose proof curve_card_pos as H0. pose proof curve_card_le as H1.
  pose proof p521_n521 as H2. pose proof n521_pos as H3.
  assert (Hq0 : 0 < q) by nia. assert (Hq3 : q < 3) by nia.
  assert (Hq12 : q = 1 \/ q = 2) by lia. destruct Hq12 as [-> | ->]; lia.
Qed.

(** ** All points *)

(** n times a point of the curve is infinity. *)
Theorem on_curve_n_torsion : forall P, on_curve P -> n_torsion P.
Proof.
  intros P HP. pose proof (pt_mul_curve_card P HP) as H.
  rewrite curve_card_n521 in H. exact H.
Qed.

(** The points other than infinity have order n. *)
Corollary pt_mul_Inf_iff : forall P k, on_curve P -> ~ pt_eq P Inf ->
  (pt_eq (pt_mul k P) Inf <-> (n521 | k)).
Proof.
  intros P k HP HP0. apply n_torsion_order; [exact HP | exact (on_curve_n_torsion P HP) | exact HP0].
Qed.

(** Multiples of a point other than infinity are equal only for scalars that are congruent
    modulo n. *)
Corollary pt_mul_eq_iff : forall P a b, on_curve P -> ~ pt_eq P Inf ->
  (pt_eq (pt_mul a P) (pt_mul b P) <-> (n521 | a - b)).
Proof.
  intros P a b HP HP0. rewrite <- (pt_mul_Inf_iff P (a - b) HP HP0).
  rewrite pt_mul_sub by exact HP. split; intro H.
  - rewrite H. apply pt_add_neg_r.
  - apply (pt_add_cancel_r _ _ (pt_neg (pt_mul b P)));
      auto using pt_mul_on_curve, pt_neg_on_curve.
    rewrite H, pt_add_neg_r. reflexivity.
Qed.

(** A multiple of a point depends only on the scalar modulo n. *)
Corollary pt_mul_mod_n : forall k P, on_curve P ->
  pt_eq (pt_mul (k mod n521) P) (pt_mul k P).
Proof.
  intros k P HP.
  assert (E : k = k / n521 * n521 + k mod n521).
  { pose proof (Z.div_mod k n521) as H. pose proof n521_pos. lia. }
  transitivity (pt_mul (k / n521 * n521 + k mod n521) P); [|rewrite <- E; reflexivity].
  rewrite pt_mul_add by exact HP.
  rewrite n_torsion_mul by auto using on_curve_n_torsion. reflexivity.
Qed.
