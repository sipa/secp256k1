(** secp256k1_rotr32 (src/util.h): the rotation of a 32-bit word to the right. *)
Require Import fv521.base fv521.spec_rotr32.

Definition Gprog : funspecs := [].

(** by & 31 and -by & 31 are less than 32, the number of bits of the shifts. *)
Lemma rotr32_shift_range : forall a,
  Int.unsigned (Int.repr (Z.land a 31)) < Int.unsigned Int.iwordsize.
Proof.
  intros. change 31 with (Z.ones 5). rewrite Z.land_ones by lia. change (2 ^ 5) with 32.
  pose proof (Z.mod_pos_bound a 32 ltac:(lia)).
  rewrite Int.unsigned_repr by rep_lia. change (Int.unsigned Int.iwordsize) with 32. lia.
Qed.

(** The value that the function returns, (x >> (by & 31)) | (x << (-by & 31)) in uint32_t, is
    [rotr32] of eg_rotr32.v. *)
Lemma rotr32_int : forall x n, 0 <= x < 2 ^ 32 -> 0 <= n < 2 ^ 32 ->
  Int.or (Int.shru (Int.repr x) (Int.repr (Z.land n 31)))
         (Int.shl (Int.repr x) (Int.repr (Z.land (- n) 31))) =
  Int.repr (rotr32 x n).
Proof.
  intros x n Hx Hn. change 31 with (Z.ones 5).
  rewrite !Z.land_ones by lia. change (2 ^ 5) with 32.
  pose proof (Z.mod_pos_bound n 32 ltac:(lia)). pose proof (Z.mod_pos_bound (- n) 32 ltac:(lia)).
  unfold Int.shru, Int.shl. rewrite !Int.unsigned_repr by rep_lia.
  rewrite or_repr. unfold rotr32.
  rewrite <- (or_repr _ (Z.shiftl x (- n mod 32) mod 2 ^ 32)), <- or_repr. f_equal.
  apply Int.eqm_samerepr. apply Zbits.eqmod_mod. reflexivity.
Qed.

Lemma body_rotr32 : semax_body Vprog Gprog f_secp256k1_rotr32 rotr32_spec.
Proof.
  start_function.
  forward.
  forward.
  - entailer!. split; apply rotr32_shift_range.
  - entailer!.
    change (Int64.unsigned (Int64.repr (8 * sizeof tuint - 1))) with 31.
    apply f_equal. apply rotr32_int; assumption.
Qed.
