(** What the specifications of the inverse, of the square root and of secp521r1_ge_set_xo_var
    give in the words of field.h and group.h. Not about code. *)
From Stdlib Require Import ZArith Lia Znumtheory Zpow_facts.
Require Import fv521.Fe fv521.p521_prime fv521.fe_field fv521.curve fv521.inv_sqrt_theory.
Local Open Scope Z_scope.

(** secp521r1_fe_inv and secp521r1_fe_inv_var give [finv x]: the inverse of a nonzero x
    ([finv_l] in fe_field.v), and 0 for 0. *)
Lemma finv_0 : forall x, feq x 0 -> finv x = 0.
Proof.
  intros x H. unfold finv. rewrite Zpower_mod by exact p521_pos.
  unfold feq in H. rewrite H.
  rewrite (Z.mod_0_l p521) by (pose proof p521_pos; lia).
  rewrite Z.pow_0_l by (apply Z.ltb_lt; vm_compute; reflexivity).
  apply Z.mod_0_l. pose proof p521_pos; lia.
Qed.

(** secp521r1_fe_sqrt gives [fsqrt x], which is a square itself. *)
Lemma fsqrt_is_square : forall x, is_square (fsqrt x).
Proof.
  intro x. exists (x ^ (2 ^ 518)). unfold fsqrt, feq.
  rewrite <- Z.pow_add_r by (apply Z.pow_nonneg; lia).
  replace (2 ^ 518 + 2 ^ 518) with (2 ^ 519) by reflexivity.
  rewrite Z.mod_mod by (pose proof p521_pos; lia). reflexivity.
Qed.

(** The value that secp521r1_ge_set_xo_var returns (see [ge_set_xo_var_funspec] in spec_group.v)
    is 1 exactly if the curve has a point with the x coordinate [x]. *)
Theorem xo_test : forall x,
  feqb (fsqrt (x ^ 3 - 3 * x + b521) ^ 2) (x ^ 3 - 3 * x + b521) = true <->
  exists y, on_curve (Aff x y).
Proof.
  intro x. rewrite feqb_true. split.
  - intro H. exists (fsqrt (x ^ 3 - 3 * x + b521)). exact H.
  - intros [y Hy]. cbn [on_curve] in Hy.
    assert (Hs : is_square (x ^ 3 - 3 * x + b521)).
    { exists y. rewrite <- Z.pow_2_r. exact Hy. }
    rewrite Z.pow_2_r. exact (fsqrt_square _ Hs).
Qed.

Print Assumptions finv_0.
Print Assumptions fsqrt_is_square.
Print Assumptions xo_test.
