(** The 32-bit operations of secp256k1_sha256_transform_impl, on CompCert's machine integers, in
    terms of the functions of Sha256.v on integers.

    The C code writes Ch(x,y,z) as z ^ (x & (y ^ z)), Maj(x,y,z) as (x & y) | (z & (x | y)), and
    a rotation as (x >> n | x << (32 - n)). The lemmas of the second part have, on their left
    sides, the terms that the symbolic execution of the macros Sigma0, Sigma1, sigma0, sigma1,
    Ch, Maj and Round leaves. *)
From Stdlib Require Import ZArith Lia Bool.
Require Import compcert.lib.Integers.
Require Import fv521.Sha256 fv521.sha_model.
Local Open Scope Z_scope.

(** ** Ch and Maj as the C code computes them *)

Lemma Ch_alt : forall x y z, Z.lxor z (Z.land x (Z.lxor y z)) = Ch x y z.
Proof.
  intros x y z. unfold Ch. apply Z.bits_inj'. intros i Hi.
  rewrite !Z.lxor_spec, !Z.land_spec, Z.lxor_spec, Z.lnot_spec by exact Hi.
  destruct (Z.testbit x i), (Z.testbit y i), (Z.testbit z i); reflexivity.
Qed.

Lemma Maj_alt : forall x y z, Z.lor (Z.land x y) (Z.land z (Z.lor x y)) = Maj x y z.
Proof.
  intros x y z. unfold Maj. apply Z.bits_inj'. intros i Hi.
  rewrite !Z.lxor_spec, Z.lor_spec, !Z.land_spec, Z.lor_spec.
  destruct (Z.testbit x i), (Z.testbit y i), (Z.testbit z i); reflexivity.
Qed.

(** ** Machine integers *)

(** Two integers with the same low 32 bits are the same machine integer. *)
Lemma repr_bits : forall a b,
  (forall i, 0 <= i < 32 -> Z.testbit a i = Z.testbit b i) -> Int.repr a = Int.repr b.
Proof.
  intros a b H. apply Int.same_bits_eq. intros i Hi.
  rewrite !Int.testbit_repr by exact Hi. apply H. exact Hi.
Qed.

Lemma repr_eq_mod : forall a b, a mod 2 ^ 32 = b mod 2 ^ 32 -> Int.repr a = Int.repr b.
Proof.
  intros a b H. apply Int.eqm_samerepr. apply Zbits.eqmod_trans with (a mod 2 ^ 32).
  - apply Zbits.eqmod_mod. reflexivity.
  - rewrite H. apply Zbits.eqmod_sym. apply Zbits.eqmod_mod. reflexivity.
Qed.

Lemma int_xor : forall a b, Int.xor (Int.repr a) (Int.repr b) = Int.repr (Z.lxor a b).
Proof.
  intros. apply Int.same_bits_eq. intros i Hi.
  rewrite Int.bits_xor, !Int.testbit_repr, Z.lxor_spec by exact Hi. reflexivity.
Qed.

Lemma int_and : forall a b, Int.and (Int.repr a) (Int.repr b) = Int.repr (Z.land a b).
Proof.
  intros. apply Int.same_bits_eq. intros i Hi.
  rewrite Int.bits_and, !Int.testbit_repr, Z.land_spec by exact Hi. reflexivity.
Qed.

Lemma int_or : forall a b, Int.or (Int.repr a) (Int.repr b) = Int.repr (Z.lor a b).
Proof.
  intros. apply Int.same_bits_eq. intros i Hi.
  rewrite Int.bits_or, !Int.testbit_repr, Z.lor_spec by exact Hi. reflexivity.
Qed.

Lemma int_add : forall a b, Int.add (Int.repr a) (Int.repr b) = Int.repr (sha256_add a b).
Proof.
  intros. unfold sha256_add. rewrite Int.add_unsigned. apply Int.eqm_samerepr.
  apply Zbits.eqmod_trans with (a + b).
  - apply Int.eqm_add; apply Int.eqm_sym, Int.eqm_unsigned_repr.
  - apply Zbits.eqmod_mod. reflexivity.
Qed.

Lemma int_shru : forall x n, 0 <= x < 2 ^ 32 -> 0 <= n < 32 ->
  Int.shru (Int.repr x) (Int.repr n) = Int.repr (Z.shiftr x n).
Proof.
  intros x n Hx Hn. unfold Int.shru.
  rewrite !Int.unsigned_repr by (unfold Int.max_unsigned; cbn; lia). reflexivity.
Qed.

Lemma int_shl : forall x n, 0 <= n < 32 ->
  Int.shl (Int.repr x) (Int.repr n) = Int.repr (Z.shiftl x n).
Proof.
  intros x n Hn. unfold Int.shl.
  rewrite (Int.unsigned_repr n) by (unfold Int.max_unsigned; cbn; lia).
  rewrite Int.unsigned_repr_eq. change Int.modulus with (2 ^ 32).
  apply repr_bits. intros i Hi. rewrite !Z.shiftl_spec by lia.
  destruct (Z_lt_le_dec i n).
  - rewrite !Z.testbit_neg_r by lia. reflexivity.
  - rewrite Z.mod_pow2_bits_low by lia. reflexivity.
Qed.

(** A rotation to the right by [n] bits, written with two shifts. *)
Lemma int_rotr : forall x n m, 0 <= x < 2 ^ 32 -> 0 < n < 32 -> n + m = 32 ->
  Int.or (Int.shru (Int.repr x) (Int.repr n)) (Int.shl (Int.repr x) (Int.repr m)) =
  Int.repr (ROTR n x).
Proof.
  intros x n m Hx Hn Hm. rewrite int_shru, int_shl, int_or by lia.
  unfold ROTR. replace (32 - n) with m by lia.
  apply repr_bits. intros i Hi. rewrite !Z.lor_spec. f_equal.
  rewrite Z.mod_pow2_bits_low by lia. reflexivity.
Qed.

(** ** The macros of hash_impl.h *)

Lemma int_Sigma0 : forall x, 0 <= x < 2 ^ 32 ->
  Int.xor
    (Int.xor
       (Int.or (Int.shru (Int.repr x) (Int.repr 2)) (Int.shl (Int.repr x) (Int.repr 30)))
       (Int.or (Int.shru (Int.repr x) (Int.repr 13)) (Int.shl (Int.repr x) (Int.repr 19))))
    (Int.or (Int.shru (Int.repr x) (Int.repr 22)) (Int.shl (Int.repr x) (Int.repr 10))) =
  Int.repr (Sigma0 x).
Proof. intros x Hx. rewrite !(int_rotr x) by lia. rewrite !int_xor. reflexivity. Qed.

Lemma int_Sigma1 : forall x, 0 <= x < 2 ^ 32 ->
  Int.xor
    (Int.xor
       (Int.or (Int.shru (Int.repr x) (Int.repr 6)) (Int.shl (Int.repr x) (Int.repr 26)))
       (Int.or (Int.shru (Int.repr x) (Int.repr 11)) (Int.shl (Int.repr x) (Int.repr 21))))
    (Int.or (Int.shru (Int.repr x) (Int.repr 25)) (Int.shl (Int.repr x) (Int.repr 7))) =
  Int.repr (Sigma1 x).
Proof. intros x Hx. rewrite !(int_rotr x) by lia. rewrite !int_xor. reflexivity. Qed.

Lemma int_sigma0 : forall x, 0 <= x < 2 ^ 32 ->
  Int.xor
    (Int.xor
       (Int.or (Int.shru (Int.repr x) (Int.repr 7)) (Int.shl (Int.repr x) (Int.repr 25)))
       (Int.or (Int.shru (Int.repr x) (Int.repr 18)) (Int.shl (Int.repr x) (Int.repr 14))))
    (Int.shru (Int.repr x) (Int.repr 3)) =
  Int.repr (sigma0 x).
Proof.
  intros x Hx. rewrite !(int_rotr x) by lia. rewrite int_shru by lia. rewrite !int_xor.
  reflexivity.
Qed.

Lemma int_sigma1 : forall x, 0 <= x < 2 ^ 32 ->
  Int.xor
    (Int.xor
       (Int.or (Int.shru (Int.repr x) (Int.repr 17)) (Int.shl (Int.repr x) (Int.repr 15)))
       (Int.or (Int.shru (Int.repr x) (Int.repr 19)) (Int.shl (Int.repr x) (Int.repr 13))))
    (Int.shru (Int.repr x) (Int.repr 10)) =
  Int.repr (sigma1 x).
Proof.
  intros x Hx. rewrite !(int_rotr x) by lia. rewrite int_shru by lia. rewrite !int_xor.
  reflexivity.
Qed.

Lemma int_Ch : forall x y z,
  Int.xor (Int.repr z) (Int.and (Int.repr x) (Int.xor (Int.repr y) (Int.repr z))) =
  Int.repr (Ch x y z).
Proof. intros. rewrite int_xor, int_and, int_xor, Ch_alt. reflexivity. Qed.

Lemma int_Maj : forall x y z,
  Int.or (Int.and (Int.repr x) (Int.repr y))
         (Int.and (Int.repr z) (Int.or (Int.repr x) (Int.repr y))) =
  Int.repr (Maj x y z).
Proof. intros. rewrite int_and, int_or, int_and, int_or, Maj_alt. reflexivity. Qed.

(** t1 of the macro Round: h + Sigma1(e) + Ch(e, f, g) + k + w. The constant [k'] is as
    CompCert has it, which is negative for the constants from 2^31 on; [k] is the constant of
    the standard. *)
Lemma int_T1 : forall e f g h k k' w, 0 <= e < 2 ^ 32 -> k' mod 2 ^ 32 = k mod 2 ^ 32 ->
  Int.add
    (Int.add
       (Int.add
          (Int.add (Int.repr h)
             (Int.xor
                (Int.xor
                   (Int.or (Int.shru (Int.repr e) (Int.repr 6))
                           (Int.shl (Int.repr e) (Int.repr 26)))
                   (Int.or (Int.shru (Int.repr e) (Int.repr 11))
                           (Int.shl (Int.repr e) (Int.repr 21))))
                (Int.or (Int.shru (Int.repr e) (Int.repr 25))
                        (Int.shl (Int.repr e) (Int.repr 7)))))
          (Int.xor (Int.repr g) (Int.and (Int.repr e) (Int.xor (Int.repr f) (Int.repr g)))))
       (Int.repr k'))
    (Int.repr w) =
  Int.repr (sha_T1 e f g h k w).
Proof.
  intros e f g h k k' w He Hk.
  rewrite (int_Sigma1 e He), int_Ch, (repr_eq_mod k' k Hk), !int_add. reflexivity.
Qed.

(** t2 of the macro Round: Sigma0(a) + Maj(a, b, c). *)
Lemma int_T2 : forall a b c, 0 <= a < 2 ^ 32 ->
  Int.add
    (Int.xor
       (Int.xor
          (Int.or (Int.shru (Int.repr a) (Int.repr 2)) (Int.shl (Int.repr a) (Int.repr 30)))
          (Int.or (Int.shru (Int.repr a) (Int.repr 13)) (Int.shl (Int.repr a) (Int.repr 19))))
       (Int.or (Int.shru (Int.repr a) (Int.repr 22)) (Int.shl (Int.repr a) (Int.repr 10))))
    (Int.or (Int.and (Int.repr a) (Int.repr b))
            (Int.and (Int.repr c) (Int.or (Int.repr a) (Int.repr b)))) =
  Int.repr (sha_T2 a b c).
Proof. intros a b c Ha. rewrite (int_Sigma0 a Ha), int_Maj, int_add. reflexivity. Qed.

(** The next word of the message schedule, w0 += sigma1(w14) + w9 + sigma0(w1). *)
Lemma int_wnext : forall w0 w1 w9 w14, 0 <= w1 < 2 ^ 32 -> 0 <= w14 < 2 ^ 32 ->
  Int.add (Int.repr w0)
    (Int.add
       (Int.add
          (Int.xor
             (Int.xor
                (Int.or (Int.shru (Int.repr w14) (Int.repr 17))
                        (Int.shl (Int.repr w14) (Int.repr 15)))
                (Int.or (Int.shru (Int.repr w14) (Int.repr 19))
                        (Int.shl (Int.repr w14) (Int.repr 13))))
             (Int.shru (Int.repr w14) (Int.repr 10)))
          (Int.repr w9))
       (Int.xor
          (Int.xor
             (Int.or (Int.shru (Int.repr w1) (Int.repr 7))
                     (Int.shl (Int.repr w1) (Int.repr 25)))
             (Int.or (Int.shru (Int.repr w1) (Int.repr 18))
                     (Int.shl (Int.repr w1) (Int.repr 14))))
          (Int.shru (Int.repr w1) (Int.repr 3)))) =
  Int.repr (sha_wnext w0 w1 w9 w14).
Proof.
  intros w0 w1 w9 w14 H1 H14.
  rewrite (int_sigma1 w14 H14), (int_sigma0 w1 H1), !int_add.
  unfold sha_wnext. rewrite sha256_add_comm. reflexivity.
Qed.

(** The same as the last two rounds have it, w14 + sigma1(w12) + w7 + sigma0(w15). *)
Lemma int_wnext_last : forall w0 w1 w9 w14, 0 <= w1 < 2 ^ 32 -> 0 <= w14 < 2 ^ 32 ->
  Int.add
    (Int.add
       (Int.add (Int.repr w0)
          (Int.xor
             (Int.xor
                (Int.or (Int.shru (Int.repr w14) (Int.repr 17))
                        (Int.shl (Int.repr w14) (Int.repr 15)))
                (Int.or (Int.shru (Int.repr w14) (Int.repr 19))
                        (Int.shl (Int.repr w14) (Int.repr 13))))
             (Int.shru (Int.repr w14) (Int.repr 10))))
       (Int.repr w9))
    (Int.xor
       (Int.xor
          (Int.or (Int.shru (Int.repr w1) (Int.repr 7))
                  (Int.shl (Int.repr w1) (Int.repr 25)))
          (Int.or (Int.shru (Int.repr w1) (Int.repr 18))
                  (Int.shl (Int.repr w1) (Int.repr 14))))
       (Int.shru (Int.repr w1) (Int.repr 3))) =
  Int.repr (sha_wnext w0 w1 w9 w14).
Proof.
  intros w0 w1 w9 w14 H1 H14.
  rewrite (int_sigma1 w14 H14), (int_sigma0 w1 H1), !int_add.
  unfold sha_wnext. rewrite sha_wnext_assoc. reflexivity.
Qed.

(** ** Ranges *)

Lemma sha_wnext_range : forall w0 w1 w9 w14, 0 <= sha_wnext w0 w1 w9 w14 < 2 ^ 32.
Proof. intros. apply sha256_add_range. Qed.
