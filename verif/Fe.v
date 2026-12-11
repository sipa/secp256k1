(** The mathematical model of the field elements of src/secp521r1/field_9x58.h.

    A field element is a list of 9 limbs, each a nonnegative integer, in radix 2^58. It stands for
    the integer [feval] of the limbs modulo p = 2^521 - 1. The magnitude bounds the limbs. Nothing
    in this file depends on C or on Verifiable C. *)
From Stdlib Require Import ZArith List Lia Morphisms.
Import ListNotations.
Local Open Scope Z_scope.

Definition p521 : Z := 2^521 - 1.

Lemma p521_pos : 0 < p521.
Proof. unfold p521. reflexivity. Qed.

(** ** Congruence modulo p *)

Definition feq (x y : Z) : Prop := x mod p521 = y mod p521.

Declare Scope fe_scope.
Infix "==" := feq (at level 70, no associativity) : fe_scope.
Local Open Scope fe_scope.

#[export] Instance feq_equiv : Equivalence feq.
Proof.
  split; unfold feq; [intro; reflexivity | intros x y H; symmetry; exact H
                     | intros x y z H1 H2; rewrite H1; exact H2].
Qed.

#[export] Instance feq_add : Proper (feq ==> feq ==> feq) Z.add.
Proof.
  unfold feq; intros x x' Hx y y' Hy.
  rewrite (Z.add_mod x y), (Z.add_mod x' y') by (unfold p521; discriminate).
  rewrite Hx, Hy; reflexivity.
Qed.

#[export] Instance feq_mul : Proper (feq ==> feq ==> feq) Z.mul.
Proof.
  unfold feq; intros x x' Hx y y' Hy.
  rewrite (Z.mul_mod x y), (Z.mul_mod x' y') by (unfold p521; discriminate).
  rewrite Hx, Hy; reflexivity.
Qed.

#[export] Instance feq_opp : Proper (feq ==> feq) Z.opp.
Proof.
  intros x x' Hx. change (- x) with (-1 * x). change (- x') with (-1 * x').
  rewrite Hx; reflexivity.
Qed.

#[export] Instance feq_sub : Proper (feq ==> feq ==> feq) Z.sub.
Proof.
  intros x x' Hx y y' Hy. unfold Z.sub. rewrite Hx, Hy; reflexivity.
Qed.

Lemma feq_of_eq : forall x y, x = y -> x == y.
Proof. intros; subst; reflexivity. Qed.

(** [x == y] if and only if they differ by a multiple of p. *)
Lemma feq_iff : forall x y, x == y <-> exists k, x = y + k * p521.
Proof.
  intros x y; unfold feq; split.
  - intro H. exists (x / p521 - y / p521).
    pose proof (Z.div_mod x p521) as Hx. pose proof (Z.div_mod y p521) as Hy.
    assert (p521 <> 0) by (unfold p521; discriminate).
    specialize (Hx H0). specialize (Hy H0). nia.
  - intros [k ->]. apply Z.mod_add. unfold p521; discriminate.
Qed.

Lemma feq_intro : forall x y k, x = y + k * p521 -> x == y.
Proof. intros; apply feq_iff; eauto. Qed.

Lemma feq_mod : forall x, x mod p521 == x.
Proof. intro; unfold feq. apply Z.mod_mod. unfold p521; discriminate. Qed.

Lemma two_p521 : 2^521 == 1.
Proof. apply (feq_intro _ _ 1). unfold p521. reflexivity. Qed.

(** ** Limbs *)

(** The largest value of the limbs 0..7 and of limb 8 of an element of magnitude 1
    (SECP521R1_FE_LIMB_BOUND and SECP521R1_FE_LIMB8_BOUND in the C code). *)
Definition limb_bound : Z := 2^58 + 2^12.
Definition limb8_bound : Z := 2^57 + 2^12.

(** The integer that 9 limbs stand for. For lists of another length the value is irrelevant. *)
Definition feval (l : list Z) : Z :=
  match l with
  | [a0; a1; a2; a3; a4; a5; a6; a7; a8] =>
      a0 + 2^58 * a1 + 2^116 * a2 + 2^174 * a3 + 2^232 * a4 + 2^290 * a5 + 2^348 * a6
      + 2^406 * a7 + 2^464 * a8
  | _ => 0
  end.

(** Magnitude [m]: the bounds on the limbs that the comment in field_9x58.h states. The largest
    magnitude is 32, for which all limbs are below 2^64. *)
Definition fe_mag (m : Z) (l : list Z) : Prop :=
  0 <= m <= 32 /\
  exists a0 a1 a2 a3 a4 a5 a6 a7 a8, l = [a0; a1; a2; a3; a4; a5; a6; a7; a8] /\
    0 <= a0 <= m * limb_bound /\ 0 <= a1 <= m * limb_bound /\ 0 <= a2 <= m * limb_bound /\
    0 <= a3 <= m * limb_bound /\ 0 <= a4 <= m * limb_bound /\ 0 <= a5 <= m * limb_bound /\
    0 <= a6 <= m * limb_bound /\ 0 <= a7 <= m * limb_bound /\ 0 <= a8 <= m * limb8_bound.

(** Normalized: the limbs 0..7 are below 2^58 and the value is below p (so limb 8 is below
    2^57). The limbs are then determined by the value. *)
Definition fe_norm (l : list Z) : Prop :=
  exists a0 a1 a2 a3 a4 a5 a6 a7 a8, l = [a0; a1; a2; a3; a4; a5; a6; a7; a8] /\
    0 <= a0 < 2^58 /\ 0 <= a1 < 2^58 /\ 0 <= a2 < 2^58 /\ 0 <= a3 < 2^58 /\ 0 <= a4 < 2^58 /\
    0 <= a5 < 2^58 /\ 0 <= a6 < 2^58 /\ 0 <= a7 < 2^58 /\ 0 <= a8 /\ feval l < p521.

Lemma fe_mag_mono : forall m m' l, fe_mag m l -> m <= m' <= 32 -> fe_mag m' l.
Proof.
  intros m m' l (Hm & a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & -> & H) Hm'.
  split; [lia|]. exists a0, a1, a2, a3, a4, a5, a6, a7, a8. split; [reflexivity|].
  unfold limb_bound, limb8_bound in *. nia.
Qed.

Lemma fe_mag_limbs_range : forall m l, fe_mag m l -> Forall (fun a => 0 <= a < 2^64) l.
Proof.
  intros m l (Hm & a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & -> & H).
  unfold limb_bound, limb8_bound in *.
  repeat (apply Forall_cons; [lia|]). apply Forall_nil.
Qed.

Lemma fe_norm_mag : forall l, fe_norm l -> fe_mag 1 l.
Proof.
  intros l (a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & -> & H).
  split; [lia|]. exists a0, a1, a2, a3, a4, a5, a6, a7, a8. split; [reflexivity|].
  unfold limb_bound, limb8_bound, feval, p521 in *. lia.
Qed.

Lemma fe_norm_range : forall l, fe_norm l -> 0 <= feval l < p521.
Proof.
  intros l (a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & -> & H).
  unfold feval, p521 in *. lia.
Qed.

(** ** Values that the specifications refer to *)

(** The inverse of [x] modulo p, as the comment of secp521r1_fe_inv defines it: x^(p-2), which
    is 0 for 0. *)
Definition finv (x : Z) : Z := x ^ (p521 - 2) mod p521.

(** The square root candidate that secp521r1_fe_sqrt computes: x^((p+1)/4) = x^(2^519). *)
Definition fsqrt (x : Z) : Z := x ^ (2 ^ 519) mod p521.

(** The integer that a list of bytes stands for, most significant byte first. *)
Definition be_val (bs : list Z) : Z := fold_left (fun acc b => acc * 256 + b) bs 0.

(** The integer that the 9 words of a secp521r1_fe_storage stand for: radix 2^64, least
    significant word first. *)
Definition storage_val (w : list Z) : Z :=
  match w with
  | [w0; w1; w2; w3; w4; w5; w6; w7; w8] =>
      w0 + 2^64 * w1 + 2^128 * w2 + 2^192 * w3 + 2^256 * w4 + 2^320 * w5 + 2^384 * w6
      + 2^448 * w7 + 2^512 * w8
  | _ => 0
  end.

(** The integer that the 9 limbs of a secp256k1_modinv64_521_signed62 stand for: radix 2^62. *)
Definition signed62_val (v : list Z) : Z :=
  match v with
  | [v0; v1; v2; v3; v4; v5; v6; v7; v8] =>
      v0 + 2^62 * v1 + 2^124 * v2 + 2^186 * v3 + 2^248 * v4 + 2^310 * v5 + 2^372 * v6
      + 2^434 * v7 + 2^496 * v8
  | _ => 0
  end.
