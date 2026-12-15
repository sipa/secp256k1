(** The operations of the C code on the header byte of an encoding, on CompCert's machine
    integers: the left sides are the terms that the symbolic execution of

      ret = (seckey66[0] & 0xFB) == 16;  ret &= ...;     (secp521r1_seckey_parse)
      buf[0] = (seckey66[0] >> 2) & 1;
      seckey66[0] = 16 + (seckey66[0] << 2);             (secp521r1_seckey_serialize)
      out66[0] |= 8 | (secp521r1_fe_is_odd(&ge->y) << 1);  (secp521r1_point_serialize)
      if ((in66[0] & 0xFC) != 8)                         (secp521r1_point_parse_x)
      buf[0] &= 1;  *y_odd = (in66[0] >> 1) & 1;
      sig131[0] |= 16 | (buf[0] << 2);                   (secp521r1_schnorrsig_serialize)
      if ((sig131[0] & 0xF8) != 24)                      (secp521r1_schnorrsig_parse)
      r66[0] &= 11;  buf[0] = (sig131[0] >> 2) & 1;

    leaves, and the right sides are sums, remainders, quotients and the bitwise and of
    integers. The operands are unsigned char, which C promotes to int: the results are
    computed with 32 bits, and those that are stored in an unsigned char are reduced to 8
    bits. *)
From Stdlib Require Import ZArith Lia Bool.
Require Import compcert.lib.Integers.
Local Open Scope Z_scope.

(** The byte that an assignment of a 32-bit value to an unsigned char stores. *)
Lemma zero_ext8_repr : forall z, Int.zero_ext 8 (Int.repr z) = Int.repr (z mod 2 ^ 8).
Proof.
  intro z. rewrite <- (Int.repr_unsigned (Int.zero_ext 8 (Int.repr z))).
  rewrite Int.zero_ext_mod by (change Int.zwordsize with 32; lia).
  rewrite Int.unsigned_repr_eq. change (two_p 8) with (2 ^ 8). f_equal.
  apply Z.mod_mod_divide. exists (2 ^ 24). reflexivity.
Qed.

(** A number below 256 is not changed by the conversion to unsigned char. *)
Lemma zero_ext8_small : forall v, 0 <= v < 256 -> Int.zero_ext 8 (Int.repr v) = Int.repr v.
Proof.
  intros v Hv. rewrite zero_ext8_repr. f_equal. apply Z.mod_small. exact Hv.
Qed.

Lemma unsigned_repr_byte : forall v, 0 <= v < 256 -> Int.unsigned (Int.repr v) = v.
Proof.
  intros v Hv. apply Int.unsigned_repr. change Int.max_unsigned with 4294967295. lia.
Qed.

(** ** [a & m] *)

(** The bitwise and of a byte with any integer is a byte. *)
Lemma land_byte_range : forall a m, 0 <= a < 256 -> 0 <= Z.land a m < 256.
Proof.
  intros a m Ha.
  replace (Z.land a m) with (Z.land (Z.land a m) (Z.ones 8)).
  - rewrite Z.land_ones by lia. apply Z.mod_pos_bound. reflexivity.
  - rewrite (Z.land_comm a m), <- Z.land_assoc, (Z.land_ones a) by lia.
    rewrite (Z.mod_small a) by exact Ha. reflexivity.
Qed.

Lemma byte_and : forall a m, 0 <= a < 256 -> 0 <= m < 256 ->
  Int.and (Int.repr a) (Int.repr m) = Int.repr (Z.land a m).
Proof.
  intros a m Ha Hm. unfold Int.and. rewrite !unsigned_repr_byte by assumption. reflexivity.
Qed.

(** [a &= m], stored in an unsigned char. *)
Lemma byte_and_mask : forall a m, 0 <= a < 256 -> 0 <= m < 256 ->
  Int.zero_ext 8 (Int.and (Int.repr a) (Int.repr m)) = Int.repr (Z.land a m).
Proof.
  intros a m Ha Hm. rewrite byte_and by assumption.
  apply zero_ext8_small. apply land_byte_range. exact Ha.
Qed.

(** [a & 1] is the remainder of [a] modulo 2. *)
Lemma byte_and_1 : forall a, 0 <= a < 256 ->
  Int.zero_ext 8 (Int.and (Int.repr a) (Int.repr 1)) = Int.repr (a mod 2).
Proof.
  intros a Ha. rewrite byte_and_mask by lia. f_equal.
  change 1 with (Z.ones 1). apply Z.land_ones. lia.
Qed.

(** [(a & m) == c], the test of a header byte: as a condition, which is an equation between
    machine integers, and as a value. *)
Lemma byte_and_eq_iff : forall a m c, 0 <= a < 256 -> 0 <= m < 256 -> 0 <= c < 256 ->
  (Int.and (Int.repr a) (Int.repr m) = Int.repr c <-> Z.land a m = c).
Proof.
  intros a m c Ha Hm Hc. rewrite byte_and by assumption.
  pose proof (land_byte_range a m Ha) as Hr. split; [|intros ->; reflexivity].
  intro E. apply (f_equal Int.unsigned) in E.
  rewrite !unsigned_repr_byte in E by assumption. exact E.
Qed.

Lemma byte_and_eq : forall a m c, 0 <= a < 256 -> 0 <= m < 256 -> 0 <= c < 256 ->
  Int.eq (Int.and (Int.repr a) (Int.repr m)) (Int.repr c) = (Z.land a m =? c).
Proof.
  intros a m c Ha Hm Hc.
  pose proof (byte_and_eq_iff a m c Ha Hm Hc) as H.
  pose proof (Int.eq_spec (Int.and (Int.repr a) (Int.repr m)) (Int.repr c)) as S.
  destruct (Int.eq _ _), (Z.eqb_spec (Z.land a m) c); tauto.
Qed.

(** [r &= t] for two results of tests, the second one a function result that is 0 or 1. *)
Lemma bool_and : forall a b : bool,
  Int.and (Int.repr (Z.b2z a)) (Int.repr (if b then 1 else 0)) =
  Int.repr (if a && b then 1 else 0).
Proof. intros [|] [|]; reflexivity. Qed.

(** ** [(a >> k) & 1] *)

(** [a >> k] is the quotient of [a] by [2^k]. *)
Lemma byte_shr : forall a k, 0 <= a < 256 -> 0 <= k < 32 ->
  Int.shr (Int.repr a) (Int.repr k) = Int.repr (a / 2 ^ k).
Proof.
  intros a k Ha Hk. rewrite Int.shr_div_two_p.
  rewrite Int.signed_repr
    by (change Int.min_signed with (-2147483648); change Int.max_signed with 2147483647; lia).
  rewrite Int.unsigned_repr by (change Int.max_unsigned with 4294967295; lia).
  rewrite two_p_equiv. reflexivity.
Qed.

(** [(a >> k) & 1] is bit [k] of [a]. *)
Lemma byte_shr_and_1 : forall a k, 0 <= a < 256 -> 0 <= k < 32 ->
  Int.and (Int.shr (Int.repr a) (Int.repr k)) (Int.repr 1) = Int.repr ((a / 2 ^ k) mod 2).
Proof.
  intros a k Ha Hk. rewrite byte_shr by assumption.
  assert (Hp : 0 < 2 ^ k) by (apply Z.pow_pos_nonneg; lia).
  assert (Hq : 0 <= a / 2 ^ k < 256).
  { split; [apply Z.div_pos; lia|]. apply Z.div_lt_upper_bound; nia. }
  rewrite byte_and by lia. f_equal. change 1 with (Z.ones 1). apply Z.land_ones. lia.
Qed.

(** [*y_odd = (a >> 1) & 1], stored in an int. *)
Lemma byte_bit_1 : forall a, 0 <= a < 256 ->
  Int.and (Int.shr (Int.repr a) (Int.repr 1)) (Int.repr 1) = Int.repr ((a / 2) mod 2).
Proof. intros a Ha. exact (byte_shr_and_1 a 1 Ha ltac:(lia)). Qed.

(** [buf[0] = (a >> 2) & 1], stored in an unsigned char. *)
Lemma byte_bit_2 : forall a, 0 <= a < 256 ->
  Int.zero_ext 8 (Int.and (Int.shr (Int.repr a) (Int.repr 2)) (Int.repr 1)) =
  Int.repr ((a / 4) mod 2).
Proof.
  intros a Ha. rewrite (byte_shr_and_1 a 2 Ha ltac:(lia)). change (2 ^ 2) with 4.
  apply zero_ext8_small. pose proof (Z.mod_pos_bound (a / 4) 2 ltac:(lia)). lia.
Qed.

(** ** The header bytes that the C code puts together

    The bits that are combined are different bits, so that the bitwise or is the sum. The
    operands have few values: the lemmas are checked for each of them. *)

(** [a | (8 | (b << 1))], the header byte of a point: [a] is the top bit of the X
    coordinate and [b] the parity of the Y coordinate. *)
Lemma byte_or_8_shl_1 : forall a b, 0 <= a < 2 -> 0 <= b < 2 ->
  Int.zero_ext 8
    (Int.or (Int.repr a) (Int.or (Int.repr 8) (Int.shl (Int.repr b) (Int.repr 1)))) =
  Int.repr (8 + 2 * b + a).
Proof.
  intros a b Ha Hb.
  assert (A : a = 0 \/ a = 1) by lia. assert (B : b = 0 \/ b = 1) by lia.
  destruct A as [-> | ->], B as [-> | ->]; reflexivity.
Qed.

(** [a | (16 | (b << 2))], the header byte of a signature: [a] is the header byte of a
    point and [b] the top bit of the scalar. *)
Lemma byte_or_16_shl_2 : forall a b, 8 <= a <= 11 -> 0 <= b < 2 ->
  Int.zero_ext 8
    (Int.or (Int.repr a) (Int.or (Int.repr 16) (Int.shl (Int.repr b) (Int.repr 2)))) =
  Int.repr (a + 16 + 4 * b).
Proof.
  intros a b Ha Hb.
  assert (A : a = 8 \/ a = 9 \/ a = 10 \/ a = 11) by lia. assert (B : b = 0 \/ b = 1) by lia.
  destruct A as [-> | [-> | [-> | ->]]], B as [-> | ->]; reflexivity.
Qed.

(** [b << 2] for a byte [b], as a signed number: the addition in [16 + (b << 2)], which is
    one of int, does not overflow. *)
Lemma byte_shl_2_signed : forall b, 0 <= b < 256 ->
  Int.signed (Int.shl (Int.repr b) (Int.repr 2)) = 4 * b.
Proof.
  intros b Hb. rewrite Int.shl_mul_two_p. unfold Int.mul.
  rewrite unsigned_repr_byte by exact Hb.
  change (Int.unsigned (Int.repr (two_p (Int.unsigned (Int.repr 2))))) with 4.
  rewrite Int.signed_repr
    by (change Int.min_signed with (-2147483648); change Int.max_signed with 2147483647; lia).
  lia.
Qed.

(** [16 + (b << 2)], the header byte of a scalar: [b] is its top bit. *)
Lemma byte_add_16_shl_2 : forall b, 0 <= b < 2 ->
  Int.zero_ext 8 (Int.add (Int.repr 16) (Int.shl (Int.repr b) (Int.repr 2))) =
  Int.repr (16 + 4 * b).
Proof.
  intros b Hb. assert (B : b = 0 \/ b = 1) by lia. destruct B as [-> | ->]; reflexivity.
Qed.
