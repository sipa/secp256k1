(** Machine operations on int values, as the symbolic execution of secp521r1_ecmult_wnaf
    leaves them. *)
Require Import fv521.base.

Lemma shr_repr_nonneg : forall x k, 0 <= x <= Int.max_signed -> 0 <= k < 32 ->
  Int.shr (Int.repr x) (Int.repr k) = Int.repr (x / 2 ^ k).
Proof.
  intros. unfold Int.shr. rewrite Int.signed_repr by rep_lia.
  rewrite Int.unsigned_repr by rep_lia. rewrite Z.shiftr_div_pow2 by lia. reflexivity.
Qed.

Lemma and1_repr : forall x, Int.and (Int.repr x) (Int.repr 1) = Int.repr (x mod 2).
Proof.
  intros. rewrite and_repr. change 1 with (Z.ones 1). rewrite Z.land_ones by lia.
  reflexivity.
Qed.

Lemma shl_repr : forall x k, 0 <= k < 32 ->
  Int.shl (Int.repr x) (Int.repr k) = Int.repr (x * 2 ^ k).
Proof.
  intros. rewrite Int.shl_mul_two_p. rewrite Int.unsigned_repr by rep_lia.
  rewrite two_p_equiv. rewrite mul_repr. reflexivity.
Qed.

(** The cast to int8_t of a number that fits. *)
Lemma sign_ext8_repr : forall d, -128 <= d <= 127 ->
  Int.sign_ext 8 (Int.repr d) = Int.repr d.
Proof.
  intros. apply sign_ext_inrange. rewrite Int.signed_repr by rep_lia.
  change (two_p (8 - 1)) with 128. lia.
Qed.
