(** The residues modulo p as a type with Leibniz equality, and secp521r1 as an instance of the
    elliptic curves y^2 = x^3 + A x + B of the Coqprime library (SMain.v), for [cg_group]. *)
From Stdlib Require Import ZArith Ring Field Setoid Morphisms Eqdep_dec.
From Coqprime Require Import SMain.
Require Import fv521.Fe fv521.fe_field fv521.curve.
Local Open Scope Z_scope.

(** A residue is an integer that is reduced modulo p. *)
Record Fp : Set := mkFp { fval : Z; fval_red : fval mod p521 = fval }.

Lemma Fp_ext : forall a b, fval a = fval b -> a = b.
Proof.
  intros [a Ha] [b Hb]. cbn [fval]. intros <-. f_equal. apply UIP_dec. exact Z.eq_dec.
Qed.

Lemma mod_mod_p521 : forall x, (x mod p521) mod p521 = x mod p521.
Proof. intro x. apply Z.mod_mod. unfold p521. discriminate. Qed.

(** The residue of an integer. It is opaque, so that unification does not compute with it. *)
Definition of_Z_sig (x : Z) : {a : Fp | fval a = x mod p521}.
Proof. exists (mkFp (x mod p521) (mod_mod_p521 x)). reflexivity. Qed.

Definition of_Z (x : Z) : Fp := proj1_sig (of_Z_sig x).

Lemma fval_of_Z_eq : forall x, fval (of_Z x) = x mod p521.
Proof. intro x. exact (proj2_sig (of_Z_sig x)). Qed.

Lemma fval_of_Z : forall x, feq (fval (of_Z x)) x.
Proof. intro x. rewrite fval_of_Z_eq. exact (feq_mod x). Qed.

Lemma of_Z_fval : forall a, of_Z (fval a) = a.
Proof. intro a. apply Fp_ext. rewrite fval_of_Z_eq. exact (fval_red a). Qed.

(** Residues are equal if and only if their values are congruent. *)
Lemma Fp_eq_iff : forall a b, a = b <-> feq (fval a) (fval b).
Proof.
  intros a b. split; [intros ->; reflexivity|]. intro H. apply Fp_ext.
  rewrite <- (fval_red a), <- (fval_red b). exact H.
Qed.

Lemma of_Z_eq_iff : forall x y, of_Z x = of_Z y <-> feq x y.
Proof. intros x y. rewrite Fp_eq_iff, !fval_of_Z. reflexivity. Qed.

(** ** The field operations *)

Definition F0 : Fp := of_Z 0.
Definition F1 : Fp := of_Z 1.
Definition Fadd (a b : Fp) : Fp := of_Z (fval a + fval b).
Definition Fmul (a b : Fp) : Fp := of_Z (fval a * fval b).
Definition Fsub (a b : Fp) : Fp := of_Z (fval a - fval b).
Definition Fopp (a : Fp) : Fp := of_Z (- fval a).
Definition Finv (a : Fp) : Fp := of_Z (finv (fval a)).
Definition Fdiv (a b : Fp) : Fp := of_Z (fdiv (fval a) (fval b)).
Definition Fis_zero (a : Fp) : bool := feqb (fval a) 0.

(** The coefficients of the curve. *)
Definition FA : Fp := of_Z (-3).
Definition FB : Fp := of_Z b521.

(** [fval] maps the operations to those of the integers, up to congruence. *)
Lemma fval_0 : feq (fval F0) 0.
Proof. exact (fval_of_Z _). Qed.
Lemma fval_1 : feq (fval F1) 1.
Proof. exact (fval_of_Z _). Qed.
Lemma fval_add : forall a b, feq (fval (Fadd a b)) (fval a + fval b).
Proof. intros. exact (fval_of_Z _). Qed.
Lemma fval_mul : forall a b, feq (fval (Fmul a b)) (fval a * fval b).
Proof. intros. exact (fval_of_Z _). Qed.
Lemma fval_sub : forall a b, feq (fval (Fsub a b)) (fval a - fval b).
Proof. intros. exact (fval_of_Z _). Qed.
Lemma fval_opp : forall a, feq (fval (Fopp a)) (- fval a).
Proof. intros. exact (fval_of_Z _). Qed.
Lemma fval_inv : forall a, feq (fval (Finv a)) (finv (fval a)).
Proof. intros. exact (fval_of_Z _). Qed.
Lemma fval_div : forall a b, feq (fval (Fdiv a b)) (fdiv (fval a) (fval b)).
Proof. intros. exact (fval_of_Z _). Qed.
Lemma fval_A : feq (fval FA) (-3).
Proof. exact (fval_of_Z _). Qed.
Lemma fval_B : feq (fval FB) b521.
Proof. exact (fval_of_Z _). Qed.

(** Moves [fval] to the leaves of a term. *)
Create Rewrite HintDb fval_hom.
#[export] Hint Rewrite fval_add fval_mul fval_sub fval_opp fval_inv fval_div fval_0 fval_1
  fval_A fval_B fval_of_Z : fval_hom.

Ltac fval_push := try rewrite_strat (topdown (hints fval_hom)).
Ltac fval_push_in H := try rewrite_strat (topdown (hints fval_hom)) in H.

Lemma Fp_neq_0 : forall a, a <> F0 <-> ~ feq (fval a) 0.
Proof. intro a. rewrite Fp_eq_iff, fval_0. reflexivity. Qed.

Lemma Fp_field : field_theory F0 F1 Fadd Fmul Fsub Fopp Fdiv Finv (@eq Fp).
Proof.
  constructor; [constructor|..].
  - intros. apply Fp_eq_iff. fval_push. ring.
  - intros. apply Fp_eq_iff. fval_push. ring.
  - intros. apply Fp_eq_iff. fval_push. ring.
  - intros. apply Fp_eq_iff. fval_push. ring.
  - intros. apply Fp_eq_iff. fval_push. ring.
  - intros. apply Fp_eq_iff. fval_push. ring.
  - intros. apply Fp_eq_iff. fval_push. ring.
  - intros. apply Fp_eq_iff. fval_push. ring.
  - intros. apply Fp_eq_iff. fval_push. ring.
  - intro H. apply Fp_eq_iff in H. fval_push_in H. exact (feq_1_neq_0 H).
  - intros. apply Fp_eq_iff. fval_push. reflexivity.
  - intros a H. apply Fp_neq_0 in H. apply Fp_eq_iff. fval_push. exact (finv_l _ H).
Qed.

(** The discriminant of x^3 - 3 x + b is not zero modulo p. *)
Lemma disc_neq_0 : ~ feq (4 * (-3) ^ 3 + 27 * b521 ^ 2) 0.
Proof. unfold feq. vm_compute. discriminate. Qed.

Theorem Fp_ell : ell_theory F0 F1 Fadd Fmul Fsub Fopp Finv Fdiv FA FB Fis_zero.
Proof.
  constructor.
  - exact Fp_field.
  - intro H. apply Fp_eq_iff in H. fval_push_in H. apply disc_neq_0. rewrite <- H. ring.
  - intro H. apply Fp_eq_iff in H. fval_push_in H. exact (feq_1_neq_0 H).
  - intro H. apply Fp_eq_iff in H. fval_push_in H. apply feq_2_neq_0. rewrite <- H. ring.
  - intro a. unfold Fis_zero. rewrite feqb_true, Fp_eq_iff, fval_0. reflexivity.
Qed.
