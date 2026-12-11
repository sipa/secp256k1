(** The integers modulo p as a field, for the tactics [ring] and [field].

    The carrier is [Z] with the congruence [feq] as equality, and the inverse is [finv]
    (the power with exponent p - 2), so statements about the values of field elements, which
    are integers, need no translation. *)
From Stdlib Require Import ZArith Lia Znumtheory Zpow_facts Ring Field ZArithRing Setoid Morphisms.
From Coqprime Require Import Zp Euler.
Require Import fv521.Fe fv521.p521_prime.
Local Open Scope Z_scope.

Lemma p521_gt_1 : 1 < p521.
Proof. reflexivity. Qed.

Lemma feq_0_divide : forall x, feq x 0 <-> (p521 | x).
Proof.
  intros. unfold feq. rewrite Z.mod_0_l by (pose proof p521_gt_1; lia).
  split; intros H.
  - apply Z.mod_divide; [pose proof p521_gt_1; lia | exact H].
  - apply Z.mod_divide in H; [exact H | pose proof p521_gt_1; lia].
Qed.

(** Fermat's little theorem gives the inverse. *)
Lemma finv_l : forall x, ~ feq x 0 -> feq (finv x * x) 1.
Proof.
  intros x Hx. unfold finv, feq.
  rewrite Z.mul_mod_idemp_l by (pose proof p521_gt_1; lia).
  replace (x ^ (p521 - 2) * x) with (x ^ (p521 - 1)).
  - rewrite <- (prime_phi_n_minus_1 p521 p521_prime).
    rewrite phi_power_is_1; [reflexivity | exact p521_gt_1 |].
    apply rel_prime_sym. apply prime_rel_prime; [exact p521_prime |].
    intro Hd. apply Hx. apply feq_0_divide. exact Hd.
  - replace (p521 - 1) with (p521 - 2 + 1) by lia.
    rewrite Z.pow_add_r by (unfold p521; lia). rewrite Z.pow_1_r. reflexivity.
Qed.

Lemma feq_1_neq_0 : ~ feq 1 0.
Proof. unfold feq. discriminate. Qed.

(** A product is zero only if a factor is: p is prime. *)
Lemma feq_mul_0 : forall x y, feq (x * y) 0 -> feq x 0 \/ feq y 0.
Proof.
  intros x y H. rewrite !feq_0_divide in *.
  apply prime_mult; [exact p521_prime | exact H].
Qed.

Lemma feq_mul_neq_0 : forall x y, ~ feq x 0 -> ~ feq y 0 -> ~ feq (x * y) 0.
Proof. intros x y Hx Hy H. destruct (feq_mul_0 _ _ H); tauto. Qed.

Definition fdiv (x y : Z) : Z := x * finv y.

#[export] Instance finv_Proper : Proper (feq ==> feq) finv.
Proof.
  intros x y H. unfold finv, feq in *.
  rewrite !Z.mod_mod by (pose proof p521_gt_1; lia).
  rewrite (Zpower_mod x) by (pose proof p521_gt_1; lia).
  rewrite (Zpower_mod y) by (pose proof p521_gt_1; lia).
  rewrite H. reflexivity.
Qed.

#[export] Instance fdiv_Proper : Proper (feq ==> feq ==> feq) fdiv.
Proof. intros x x' Hx y y' Hy. unfold fdiv. rewrite Hx, Hy. reflexivity. Qed.

Lemma feq_ring_theory : ring_theory 0 1 Z.add Z.mul Z.sub Z.opp feq.
Proof.
  constructor; intros; apply feq_intro with (k := 0); ring.
Qed.

Lemma feq_ring_ext : ring_eq_ext Z.add Z.mul Z.opp feq.
Proof.
  constructor.
  - intros x x' Hx y y' Hy. rewrite Hx, Hy. reflexivity.
  - intros x x' Hx y y' Hy. rewrite Hx, Hy. reflexivity.
  - intros x x' Hx. rewrite Hx. reflexivity.
Qed.

Lemma feq_field_theory : field_theory 0 1 Z.add Z.mul Z.sub Z.opp fdiv finv feq.
Proof.
  constructor.
  - exact feq_ring_theory.
  - exact feq_1_neq_0.
  - intros. reflexivity.
  - exact finv_l.
Qed.

(** The coefficients of polynomials are integers that are compared modulo p, so that [ring]
    decides the identities that hold modulo p (for example 2 * 2^520 = 1). *)
Definition feqb (x y : Z) : bool := x mod p521 =? y mod p521.

Lemma feqb_true : forall x y, feqb x y = true <-> feq x y.
Proof. intros. unfold feqb, feq. apply Z.eqb_eq. Qed.

Lemma feqb_false : forall x y, feqb x y = false <-> ~ feq x y.
Proof. intros. unfold feqb, feq. apply Z.eqb_neq. Qed.

Lemma feq_morph :
  ring_morph 0 1 Z.add Z.mul Z.sub Z.opp feq 0 1 Z.add Z.mul Z.sub Z.opp feqb (fun x => x).
Proof.
  constructor; intros; try reflexivity.
  apply feqb_true. assumption.
Qed.

#[export] Instance feq_pow : Proper (feq ==> eq ==> feq) Z.pow.
Proof.
  intros x y H n n' <-. unfold feq in *.
  destruct (Z.lt_ge_cases n 0) as [Hn | Hn].
  - rewrite !Z.pow_neg_r by assumption. reflexivity.
  - rewrite (Zpower_mod x) by (pose proof p521_gt_1; lia).
    rewrite (Zpower_mod y) by (pose proof p521_gt_1; lia).
    rewrite H. reflexivity.
Qed.

Lemma feq_power : power_theory 1 Z.mul feq Z.of_N Z.pow.
Proof.
  constructor. intros r n. rewrite (rpow_pow_N Zpower_theory). reflexivity.
Qed.

Ltac feq_const t :=
  lazymatch t with
  | Z0 => constr:(t)
  | Zpos ?q => lazymatch isPcst q with true => constr:(t) | false => constr:(InitialRing.NotConstant) end
  | Zneg ?q => lazymatch isPcst q with true => constr:(t) | false => constr:(InitialRing.NotConstant) end
  | _ => constr:(InitialRing.NotConstant)
  end.

Ltac feq_pow_const t :=
  lazymatch t with
  | Z0 => constr:(N0)
  | Zpos ?q => lazymatch isPcst q with true => constr:(Npos q) | false => constr:(InitialRing.NotConstant) end
  | _ => constr:(InitialRing.NotConstant)
  end.

Add Field feq_field : feq_field_theory
  (setoid feq_equiv feq_ring_ext, morphism feq_morph, constants [feq_const],
   power_tac feq_power [feq_pow_const]).

Lemma feq_2_neq_0 : ~ feq 2 0.
Proof. unfold feq. discriminate. Qed.

Lemma feq_3_neq_0 : ~ feq 3 0.
Proof. unfold feq. discriminate. Qed.

Lemma feq_dec : forall x y, {feq x y} + {~ feq x y}.
Proof. intros. unfold feq. apply Z.eq_dec. Qed.

(** What the halving of field.h multiplies by is the inverse of 2. *)
Lemma feq_half : forall x, feq (x * 2 ^ 520) (fdiv x 2).
Proof. intros. field. exact feq_2_neq_0. Qed.

Lemma fdiv_intro : forall x y z, ~ feq y 0 -> feq (y * z) x -> feq z (fdiv x y).
Proof. intros x y z Hy H. rewrite <- H. field. exact Hy. Qed.

Goal forall x y z, feq ((x + y) * z) (z * y + x * z + p521 * 7).
Proof. intros. unfold p521. ring. Qed.

Goal forall x, feq (2 * (x * 2 ^ 520)) x.
Proof. intros. ring. Qed.

Goal forall x y, ~ feq y 0 -> feq (fdiv (x * y ^ 2) y) (x * y).
Proof. intros. field. assumption. Qed.
