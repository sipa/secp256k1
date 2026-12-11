(** 64-bit operations of secp256k1_modinv64_divsteps_62_var on values that stand for signed
    integers, as the symbolic execution leaves them. *)
Require Import fv521.base fv521.word_lemmas fv521.mi2_lemmas.
Local Open Scope Z_scope.

Lemma repr64_eqm : forall x y k, x = y + k * 2^64 -> Int64.repr x = Int64.repr y.
Proof.
  intros x y k ->. apply Int64.eqm_samerepr. exists k. change Int64.modulus with (2^64). ring.
Qed.

(** [g | (UINT64_MAX << i)] *)
Lemma sentinel_repr : forall cg i, 0 <= i < 64 ->
  Int64.or (Int64.repr cg) (Int64.shl (Int64.repr (-1)) (Int64.repr i)) =
  Int64.repr (Z.lor cg (2^64 - 2^i)).
Proof.
  intros. unfold Int64.shl. rewrite (Int64.unsigned_repr i) by rep_lia.
  change (Int64.unsigned (Int64.repr (-1))) with (2^64 - 1).
  rewrite Z.shiftl_mul_pow2 by lia.
  rewrite (repr64_eqm ((2^64 - 1) * 2^i) (2^64 - 2^i) (2^i - 1)) by ring.
  apply or64_repr.
Qed.

(** A left shift of any integer modulo 2^64. *)
Lemma shl64_repr : forall x n, 0 <= n < 64 ->
  Int64.shl' (Int64.repr x) (Int.repr n) = Int64.repr (x * 2^n).
Proof.
  intros. unfold Int64.shl'. rewrite Int.unsigned_repr by rep_lia.
  rewrite Z.shiftl_mul_pow2 by lia. apply Int64.eqm_samerepr.
  apply Int64.eqm_mult; [apply Int64.eqm_sym, Int64.eqm_unsigned_repr | apply Int64.eqm_refl].
Qed.

Lemma shl64_repr_int : forall x n, 0 <= n < 64 ->
  Int64.shl (Int64.repr x) (Int64.repr n) = Int64.repr (x * 2^n).
Proof.
  intros. unfold Int64.shl. rewrite (Int64.unsigned_repr n) by rep_lia.
  rewrite Z.shiftl_mul_pow2 by lia. apply Int64.eqm_samerepr.
  apply Int64.eqm_mult; [apply Int64.eqm_sym, Int64.eqm_unsigned_repr | apply Int64.eqm_refl].
Qed.

(** A logical right shift of a uint64_t. *)
Lemma shru64_repr_int : forall x n, is_u64 x -> 0 <= n < 64 ->
  Int64.shru (Int64.repr x) (Int64.repr n) = Int64.repr (x / 2^n).
Proof.
  unfold is_u64; intros. unfold Int64.shru. rewrite !Int64.unsigned_repr by rep_lia.
  rewrite Z.shiftr_div_pow2 by lia. reflexivity.
Qed.

Lemma Zmm64_small : forall x, 0 <= x < 2^64 -> Int64.Z_mod_modulus x = x.
Proof. intros. rewrite Int64.Z_mod_modulus_eq. apply Z.mod_small. assumption. Qed.

(** The masks m of the two branches, for [limit] = l. *)
Lemma mask63_repr : forall l, 1 <= l <= 62 ->
  Int64.and
    (Int64.shru (Int64.repr (-1))
       (Int64.repr (Int.unsigned (Int.sub (Int.repr 64) (Int.repr l)))))
    (Int64.repr (Int.unsigned (Int.repr 63))) = Int64.repr (2^(Z.min l 6) - 1).
Proof.
  intros. rewrite sub_repr, !Int.unsigned_repr by rep_lia.
  unfold Int64.shru. rewrite (Int64.unsigned_repr (64 - l)) by rep_lia.
  change (Int64.unsigned (Int64.repr (-1))) with (2^64 - 1).
  rewrite and64_repr. f_equal. apply mask63. assumption.
Qed.

Lemma mask15_repr : forall l, 1 <= l <= 62 ->
  Int64.and
    (Int64.shru (Int64.repr (-1))
       (Int64.repr (Int.unsigned (Int.sub (Int.repr 64) (Int.repr l)))))
    (Int64.repr (Int.unsigned (Int.repr 15))) = Int64.repr (2^(Z.min l 4) - 1).
Proof.
  intros. rewrite sub_repr, !Int.unsigned_repr by rep_lia.
  unfold Int64.shru. rewrite (Int64.unsigned_repr (64 - l)) by rep_lia.
  change (Int64.unsigned (Int64.repr (-1))) with (2^64 - 1).
  rewrite and64_repr. f_equal. apply mask15. assumption.
Qed.

(** [x & m] for a mask m of k bits, as a uint64_t. *)
Lemma and_mask_unsigned : forall x k, 0 <= k < 64 ->
  Int64.unsigned (Int64.and (Int64.repr x) (Int64.repr (2^k - 1))) = x mod 2^k.
Proof.
  intros. rewrite and64_repr, land_ones by lia.
  assert (0 < 2^k <= 2^63) by (split; [apply Z.pow_pos_nonneg; lia | apply Z.pow_le_mono_r; lia]).
  pose proof (Z.mod_pos_bound x (2^k) ltac:(lia)).
  apply Int64.unsigned_repr. rep_lia.
Qed.

(** [x << 1] *)
Lemma shl1_repr : forall x,
  Int64.shl (Int64.repr x) (Int64.repr (Int.unsigned (Int.repr 1))) = Int64.repr (2 * x).
Proof.
  intro. rewrite Int.unsigned_repr by rep_lia. rewrite shl64_repr_int by lia.
  f_equal. change (2^1) with 2. ring.
Qed.

(** [(-w * g) & m] for a uint32_t w that was assigned the uint64_t W. *)
Lemma w4_unsigned : forall W cg k, 0 <= k <= 32 ->
  Int64.unsigned
    (Int64.and
       (Int64.mul
          (Int64.repr (Int.unsigned (Int.neg (Int.repr (Int64.unsigned (Int64.repr W))))))
          (Int64.repr cg))
       (Int64.repr (2^k - 1))) = (- W * cg) mod 2^k.
Proof.
  intros. rewrite mul64_repr, and_mask_unsigned by lia.
  rewrite neg_repr, Int.unsigned_repr_eq, Int64.unsigned_repr_eq.
  change Int.modulus with (2^32). change Int64.modulus with (2^64).
  apply neg32_mul_mod. assumption.
Qed.
