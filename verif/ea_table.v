(** The tables of odd multiples of a point: the step from (2 i - 1) A to (2 i + 1) A, and the
    index of the entry for a digit. Nothing here is about memory. *)
From Stdlib Require Import ZArith Lia Bool List Setoid Morphisms.
Require Import fv521.Fe fv521.fe_field fv521.curve fv521.cg_group fv521.Ecm.
Local Open Scope Z_scope.

(** (2 i - 1) A + 2 A = (2 i + 1) A. *)
Lemma odd_multiple_step : forall i A, on_curve A ->
  pt_eq (pt_add (pt_mul (2 * (i - 1) + 1) A) (pt_double A)) (pt_mul (2 * i + 1) A).
Proof.
  intros i A HA. replace (2 * i + 1) with ((2 * (i - 1) + 1) + 2) by lia.
  rewrite (pt_mul_add (2 * (i - 1) + 1) 2) by assumption. rewrite pt_mul_2. reflexivity.
Qed.

(** The index (|n| - 1) / 2 of the entry for an odd digit n, as the C code computes it:
    (n - 1) / 2 for n > 0 and (- n - 1) / 2 otherwise, with the division of C. *)
Lemma tab_index_pos : forall n, 0 < n -> Z.quot (n - 1) 2 = (Z.abs n - 1) / 2.
Proof. intros. rewrite Z.quot_div_nonneg by lia. f_equal. lia. Qed.

Lemma tab_index_neg : forall n, n < 0 -> Z.quot (- n - 1) 2 = (Z.abs n - 1) / 2.
Proof. intros. rewrite Z.quot_div_nonneg by lia. f_equal. lia. Qed.

(** The index is not negative, and it is at most |n|; an odd n that is not positive is negative. *)
Lemma tab_index_range : forall n, Z.odd n = true -> 0 <= (Z.abs n - 1) / 2.
Proof.
  intros n Hn. apply Z.div_pos; [|lia].
  destruct (Z.eq_dec n 0) as [->|]; [discriminate | lia].
Qed.

Lemma tab_index_le : forall n, (Z.abs n - 1) / 2 <= Z.abs n.
Proof. intros. apply Z.div_le_upper_bound; lia. Qed.

Lemma odd_nonpos_neg : forall n, Z.odd n = true -> n <= 0 -> n < 0.
Proof. intros n Hn H. destruct (Z.eq_dec n 0) as [->|]; [discriminate | lia]. Qed.
