(** The arithmetic of the functions of int128_struct_impl.h on the emulated unsigned 128-bit
    integer: the 64x64->128 multiplication from 32-bit halves, the carries of the additions and
    the shift across the two 64-bit halves. *)
From Stdlib Require Import ZArith Lia Bool.
Require Import fv521.Word fv521.word_lemmas.
Local Open Scope Z_scope.

(* lia with division and remainder *)
Local Ltac Zify.zify_post_hook ::= Z.to_euclidean_division_equations.

(** The operations of Word.v on 128-bit values, unfolded. *)
Lemma u128_mul_eq : forall a b, u128_mul a b = a * b.
Proof. reflexivity. Qed.
Lemma u128_accum_mul_eq : forall c a b, u128_accum_mul c a b = (c + a * b) mod 2^128.
Proof. reflexivity. Qed.
Lemma u128_accum_u64_eq : forall c a, u128_accum_u64 c a = (c + a) mod 2^128.
Proof. reflexivity. Qed.
Lemma u128_rshift_eq : forall c n, u128_rshift c n = c / 2^n.
Proof. reflexivity. Qed.
Lemma u128_to_u64_eq : forall c, u128_to_u64 c = c mod 2^64.
Proof. reflexivity. Qed.

(** [(uint32_t)x], and the two members of a secp256k1_uint128 with value [c]. These have names
    of their own so that they can be opaque in the Verifiable C proofs, like the operations of
    Word.v (see i128_norm.v). *)
Definition lo32 (x : Z) : Z := x mod 2^32.
Definition lo64 (c : Z) : Z := c mod 2^64.
Definition hi64 (c : Z) : Z := c / 2^64.

Lemma lo32_eq : forall x, lo32 x = x mod 2^32.
Proof. reflexivity. Qed.
Lemma lo64_eq : forall c, lo64 c = c mod 2^64.
Proof. reflexivity. Qed.
Lemma hi64_eq : forall c, hi64 c = c / 2^64.
Proof. reflexivity. Qed.

Lemma lo32_range : forall x, 0 <= lo32 x < 2^64.
Proof. intro. unfold lo32. lia. Qed.
Lemma lo64_range : forall c, 0 <= lo64 c < 2^64.
Proof. intro. unfold lo64. lia. Qed.
Lemma hi64_range : forall c, 0 <= c < 2^128 -> 0 <= hi64 c < 2^64.
Proof. intros. unfold hi64. lia. Qed.

(** *** secp256k1_umul128 *)

(** The value that the function stores through [hi], and the value that it returns. *)
Definition umul128_hi (a b : Z) : Z :=
  let ll := u64_mul (lo32 a) (lo32 b) in
  let lh := u64_mul (lo32 a) (Z.shiftr b 32) in
  let hl := u64_mul (Z.shiftr a 32) (lo32 b) in
  let hh := u64_mul (Z.shiftr a 32) (Z.shiftr b 32) in
  let mid34 := u64_add (u64_add (Z.shiftr ll 32) (lo32 lh)) (lo32 hl) in
  u64_add (u64_add (u64_add hh (Z.shiftr lh 32)) (Z.shiftr hl 32)) (Z.shiftr mid34 32).

Definition umul128_lo (a b : Z) : Z :=
  let ll := u64_mul (lo32 a) (lo32 b) in
  let lh := u64_mul (lo32 a) (Z.shiftr b 32) in
  let hl := u64_mul (Z.shiftr a 32) (lo32 b) in
  let mid34 := u64_add (u64_add (Z.shiftr ll 32) (lo32 lh)) (lo32 hl) in
  u64_add (Z.shiftl mid34 32) (lo32 ll).

Lemma umul128_correct : forall a b, 0 <= a < 2^64 -> 0 <= b < 2^64 ->
  umul128_hi a b = (a * b) / 2^64 /\ umul128_lo a b = (a * b) mod 2^64.
Proof.
  intros a b Ha Hb. unfold umul128_hi, umul128_lo, lo32. cbv zeta.
  rewrite !shiftr_div, !shiftl_mul by lia.
  assert (Ea : a = a / 2^32 * 2^32 + a mod 2^32) by lia.
  assert (Eb : b = b / 2^32 * 2^32 + b mod 2^32) by lia.
  assert (Hal : 0 <= a mod 2^32 <= 2^32 - 1) by lia.
  assert (Hah : 0 <= a / 2^32 <= 2^32 - 1) by lia.
  assert (Hbl : 0 <= b mod 2^32 <= 2^32 - 1) by lia.
  assert (Hbh : 0 <= b / 2^32 <= 2^32 - 1) by lia.
  revert Ea Eb Hal Hah Hbl Hbh.
  generalize (a mod 2^32) (a / 2^32) (b mod 2^32) (b / 2^32). intros al ah bl bh Ea Eb Hal Hah Hbl Hbh.
  assert (Hll : 0 <= al * bl <= (2^32 - 1) * (2^32 - 1)) by nia.
  assert (Hlh : 0 <= al * bh <= (2^32 - 1) * (2^32 - 1)) by nia.
  assert (Hhl : 0 <= ah * bl <= (2^32 - 1) * (2^32 - 1)) by nia.
  assert (Hhh : 0 <= ah * bh <= (2^32 - 1) * (2^32 - 1)) by nia.
  assert (E : a * b = ah * bh * 2^64 + (al * bh + ah * bl) * 2^32 + al * bl) by (subst a b; ring).
  rewrite E. clear E Ea Eb Ha Hb a b.
  rewrite !u64_mul_small by lia.
  revert Hll Hlh Hhl Hhh. generalize (al * bl) (al * bh) (ah * bl) (ah * bh).
  clear. intros ll lh hl hh Hll Hlh Hhl Hhh.
  rewrite (u64_add_small (ll / 2^32)) by lia.
  rewrite (u64_add_small (ll / 2^32 + lh mod 2^32)) by lia.
  rewrite (u64_add_small hh) by lia.
  rewrite (u64_add_small (hh + lh / 2^32)) by lia.
  rewrite (u64_add_small (hh + lh / 2^32 + hl / 2^32)) by lia.
  rewrite u64_add_eq.
  split; lia.
Qed.

(** *** Additions with carry *)

(** [r->lo += lo; ... (r->lo < lo)]: the comparison gives the carry of the addition. *)
Lemma add_carry : forall x y, 0 <= x < 2^64 -> 0 <= y < 2^64 ->
  Z.b2z (u64_add x y <? y) = (x + y) / 2^64.
Proof.
  intros x y Hx Hy. rewrite u64_add_eq.
  destruct (Z.ltb_spec ((x + y) mod 2^64) y); cbn [Z.b2z]; lia.
Qed.

(** The two halves of [c + d], for [d] of 128 bits. *)
Lemma accum_lo : forall c d,
  u64_add (lo64 c) (d mod 2^64) = ((c + d) mod 2^128) mod 2^64.
Proof. intros. unfold lo64. rewrite u64_add_eq. lia. Qed.

Lemma accum_hi : forall c d, 0 <= c < 2^128 -> 0 <= d < 2^128 ->
  u64_add (hi64 c) (u64_add (d / 2^64) (Z.b2z (u64_add (lo64 c) (d mod 2^64) <? d mod 2^64)))
  = ((c + d) mod 2^128) / 2^64.
Proof.
  intros c d Hc Hd. unfold lo64, hi64. rewrite add_carry by lia. rewrite !u64_add_eq. lia.
Qed.

(** The same for [d] of 64 bits. *)
Lemma accum64_lo : forall c d, 0 <= d < 2^64 ->
  u64_add (lo64 c) d = ((c + d) mod 2^128) mod 2^64.
Proof. intros. unfold lo64. rewrite u64_add_eq. lia. Qed.

Lemma accum64_hi : forall c d, 0 <= c < 2^128 -> 0 <= d < 2^64 ->
  u64_add (hi64 c) (Z.b2z (u64_add (lo64 c) d <? d)) = ((c + d) mod 2^128) / 2^64.
Proof.
  intros c d Hc Hd. unfold lo64, hi64. rewrite add_carry by lia. rewrite !u64_add_eq. lia.
Qed.

(** secp256k1_u128_accum_mul and secp256k1_u128_accum_u64 in terms of the operations of Word.v. *)
Lemma accum_mul_lo : forall c a b,
  u64_add (lo64 c) (lo64 (a * b)) = u128_accum_mul c a b mod 2^64.
Proof. intros. apply accum_lo. Qed.

Lemma accum_mul_hi : forall c a b, 0 <= c < 2^128 -> 0 <= a < 2^64 -> 0 <= b < 2^64 ->
  u64_add (hi64 c)
    (u64_add (hi64 (a * b)) (Z.b2z (u64_add (lo64 c) (lo64 (a * b)) <? lo64 (a * b))))
  = u128_accum_mul c a b / 2^64.
Proof. intros. apply accum_hi; [assumption | nia]. Qed.

Lemma accum_u64_lo : forall c a, 0 <= a < 2^64 ->
  u64_add (lo64 c) a = u128_accum_u64 c a mod 2^64.
Proof. intros. apply accum64_lo. assumption. Qed.

Lemma accum_u64_hi : forall c a, 0 <= c < 2^128 -> 0 <= a < 2^64 ->
  u64_add (hi64 c) (Z.b2z (u64_add (lo64 c) a <? a)) = u128_accum_u64 c a / 2^64.
Proof. intros. apply accum64_hi; assumption. Qed.

(** *** secp256k1_u128_rshift *)

(** [n >= 64]: [r->lo = r->hi >> (n-64); r->hi = 0]. *)
Lemma rshift_ge64_lo : forall c n, 0 <= c < 2^128 -> 64 <= n < 128 ->
  Z.shiftr (hi64 c) (n - 64) = u128_rshift c n mod 2^64.
Proof.
  intros c n Hc Hn. unfold u128_rshift, hi64. rewrite shiftr_div by lia.
  rewrite Z.div_div by lia. rewrite <- Z.pow_add_r by lia.
  replace (64 + (n - 64)) with n by lia.
  symmetry. apply Z.mod_small. split; [apply Z.div_pos; lia|].
  apply Z.div_lt_upper_bound; [lia|].
  assert (2^64 <= 2^n) by (apply Z.pow_le_mono_r; lia). nia.
Qed.

Lemma rshift_ge64_hi : forall c n, 0 <= c < 2^128 -> 64 <= n < 128 ->
  0 = u128_rshift c n / 2^64.
Proof.
  intros c n Hc Hn. unfold u128_rshift. symmetry. apply Z.div_small.
  split; [apply Z.div_pos; lia|]. apply Z.div_lt_upper_bound; [lia|].
  assert (2^64 <= 2^n) by (apply Z.pow_le_mono_r; lia). nia.
Qed.

(** [0 < n < 64]: [r->lo = ((1U * r->hi) << (64-n)) | r->lo >> n; r->hi >>= n]. The shift to the
    left is not reduced modulo 2^64 here, so the low half is given modulo 2^64. *)
Lemma rshift_lt64_lo : forall c n, 0 <= c < 2^128 -> 0 < n < 64 ->
  (Z.lor (Z.shiftl (u64_mul 1 (hi64 c)) (64 - n)) (Z.shiftr (lo64 c) n)) mod 2^64
  = u128_rshift c n mod 2^64.
Proof.
  intros c n Hc Hn. unfold u128_rshift, lo64, hi64.
  assert (Hh : 0 <= c / 2^64 < 2^64) by lia.
  assert (Hl : 0 <= c mod 2^64 < 2^64) by lia.
  assert (Ec : c = c / 2^64 * 2^64 + c mod 2^64) by lia.
  revert Hh Hl Ec. generalize (c / 2^64) (c mod 2^64). intros h l Hh Hl Ec.
  rewrite u64_mul_small by lia. rewrite Z.mul_1_l.
  rewrite shiftl_mul, shiftr_div by lia.
  assert (Hp : 2^64 = 2^n * 2^(64 - n)) by (rewrite <- Z.pow_add_r by lia; f_equal; lia).
  assert (Hpn : 0 < 2^n) by (apply Z.pow_pos_nonneg; lia).
  assert (Hpm : 0 < 2^(64 - n)) by (apply Z.pow_pos_nonneg; lia).
  assert (Hln : 0 <= l / 2^n < 2^(64 - n)).
  { split; [apply Z.div_pos; lia|]. apply Z.div_lt_upper_bound; lia. }
  assert (Ediv : c / 2^n = h * 2^(64 - n) + l / 2^n).
  { rewrite Ec, Hp. replace (h * (2^n * 2^(64 - n)) + l) with (l + h * 2^(64 - n) * 2^n) by ring.
    rewrite Z.div_add by lia. ring. }
  rewrite Ediv.
  rewrite Z.lor_comm, lor_add_disjoint by (try apply Z.pow_pos_nonneg; lia).
  rewrite Z.add_comm. reflexivity.
Qed.

Lemma rshift_lt64_hi : forall c n, 0 <= c < 2^128 -> 0 < n < 64 ->
  Z.shiftr (hi64 c) n = u128_rshift c n / 2^64.
Proof.
  intros c n Hc Hn. unfold u128_rshift, hi64. rewrite shiftr_div by lia.
  rewrite !Z.div_div by (try apply Z.pow_pos_nonneg; lia). f_equal. apply Z.mul_comm.
Qed.

(** [n = 0]: nothing changes. *)
Lemma rshift_0 : forall c, u128_rshift c 0 = c.
Proof. intro. unfold u128_rshift. apply Z.div_1_r. Qed.
