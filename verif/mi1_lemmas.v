(** The arithmetic of the functions of int128_struct_impl.h on the emulated signed 128-bit
    integer: a value [c] in [-2^127, 2^127) is kept as its low 64 bits [lo64 c] (unsigned) and
    its high 64 bits [hi64 c] (signed), both rounded down. *)
From Stdlib Require Import ZArith Lia Bool.
Require Import fv521.Word fv521.word_lemmas fv521.i128_lemmas.
Local Open Scope Z_scope.

(* lia with division and remainder *)
Local Ltac Zify.zify_post_hook ::= Z.to_euclidean_division_equations.

(** The high half of a signed 128-bit value is the value of an int64_t. *)
Lemma hi64_signed_range : forall c, - 2^127 <= c < 2^127 -> - 2^63 <= hi64 c < 2^63.
Proof. intros. unfold hi64. lia. Qed.

(** An arithmetic shift to the right keeps a value in a symmetric range. *)
Lemma shiftr_signed_range : forall x n k, - k <= x < k -> 0 <= n -> - k <= Z.shiftr x n < k.
Proof.
  intros x n k Hx Hn. rewrite shiftr_div by lia.
  assert (0 < 2^n) by (apply Z.pow_pos_nonneg; lia). split.
  - apply Z.div_le_lower_bound; [lia|]. nia.
  - apply Z.div_lt_upper_bound; [lia|]. nia.
Qed.

(** *** secp256k1_i128_rshift *)

Lemma i128_rshift_range : forall c n, - 2^127 <= c < 2^127 -> 0 <= n ->
  - 2^127 <= c / 2^n < 2^127.
Proof. intros c n Hc Hn. rewrite <- shiftr_div by lia. apply shiftr_signed_range; lia. Qed.

(** [n >= 64]: [r->lo = (int64_t)r->hi >> (n-64); r->hi = (int64_t)r->hi >> 63]. *)
Lemma irshift_ge64_lo : forall c n, 64 <= n ->
  Z.shiftr (hi64 c) (n - 64) = c / 2^n.
Proof.
  intros c n Hn. unfold hi64. rewrite shiftr_div by lia.
  rewrite Z.div_div by (try apply Z.pow_pos_nonneg; lia). rewrite <- Z.pow_add_r by lia.
  f_equal. f_equal. lia.
Qed.

Lemma irshift_ge64_hi : forall c n, - 2^127 <= c < 2^127 -> 64 <= n ->
  Z.shiftr (hi64 c) 63 = (c / 2^n) / 2^64.
Proof.
  intros c n Hc Hn. unfold hi64. rewrite shiftr_div by lia.
  assert (Hp : 2^64 <= 2^n) by (apply Z.pow_le_mono_r; lia).
  assert (Hq : - 2^63 <= c / 2^n < 2^63).
  { split.
    - apply Z.div_le_lower_bound; [lia|]. nia.
    - apply Z.div_lt_upper_bound; [lia|]. nia. }
  destruct (Z.lt_ge_cases c 0) as [Hneg|Hpos].
  - assert (c / 2^n < 0) by (apply Z.div_lt_upper_bound; lia). lia.
  - assert (0 <= c / 2^n) by (apply Z.div_pos; lia). lia.
Qed.

(** [0 < n < 64]: [r->lo = ((1U * r->hi) << (64-n)) | r->lo >> n; r->hi = (int64_t)r->hi >> n].
    As for the unsigned shift, the low half is given modulo 2^64. *)
Lemma irshift_lt64_lo : forall c n, 0 < n < 64 ->
  (Z.lor (Z.shiftl (u64_mul 1 (hi64 c)) (64 - n)) (Z.shiftr (lo64 c) n)) mod 2^64
  = (c / 2^n) mod 2^64.
Proof.
  intros c n Hn.
  pose proof (rshift_lt64_lo (c mod 2^128) n ltac:(lia) Hn) as E.
  replace (lo64 (c mod 2^128)) with (lo64 c) in E by (unfold lo64; lia).
  replace (u64_mul 1 (hi64 (c mod 2^128))) with (u64_mul 1 (hi64 c)) in E
    by (unfold hi64; rewrite !u64_mul_eq; lia).
  rewrite E. unfold u128_rshift.
  assert (Hp : 2^128 = 2^(64 - n) * 2^64 * 2^n).
  { rewrite <- !Z.pow_add_r by lia. f_equal. lia. }
  assert (Hpn : 0 < 2^n) by (apply Z.pow_pos_nonneg; lia).
  assert (Ec : c mod 2^128 = c + (- (c / 2^128) * 2^(64 - n) * 2^64) * 2^n).
  { replace (- (c / 2^128) * 2^(64 - n) * 2^64 * 2^n)
      with (- (c / 2^128) * (2^(64 - n) * 2^64 * 2^n)) by ring.
    rewrite <- Hp. lia. }
  rewrite Ec, Z.div_add by lia.
  apply Z.mod_add. lia.
Qed.

Lemma irshift_lt64_hi : forall c n, 0 < n < 64 ->
  Z.shiftr (hi64 c) n = (c / 2^n) / 2^64.
Proof.
  intros c n Hn. unfold hi64. rewrite shiftr_div by lia.
  rewrite !Z.div_div by (try apply Z.pow_pos_nonneg; lia). f_equal. apply Z.mul_comm.
Qed.

(** [n = 0]: nothing changes. *)
Lemma irshift_0 : forall c, c / 2^0 = c.
Proof. intro. apply Z.div_1_r. Qed.

(** *** secp256k1_mul128 *)

(** The products of 32-bit halves: unsigned by signed, and signed by signed. *)
Lemma mul_us_range : forall x y, 0 <= x <= 2^32 - 1 -> - 2^31 <= y <= 2^31 - 1 ->
  - ((2^32 - 1) * 2^31) <= x * y <= (2^32 - 1) * (2^31 - 1).
Proof. intros x y Hx Hy. destruct (Z.le_gt_cases 0 y); nia. Qed.

Lemma mul_ss_range : forall x y, - 2^31 <= x <= 2^31 - 1 -> - 2^31 <= y <= 2^31 - 1 ->
  - (2^31 * (2^31 - 1)) <= x * y <= 2^31 * 2^31.
Proof. intros x y Hx Hy. destruct (Z.le_gt_cases 0 x), (Z.le_gt_cases 0 y); nia. Qed.

(** The 64x64->128 signed multiplication from the 32-bit halves of the operands, the low halves
    unsigned and the high halves signed: the ranges of the values that the function computes
    (no signed operation overflows), the value that it stores through [hi], and the value that
    it returns, modulo 2^64. *)
Lemma mul128_correct : forall a b, - 2^63 <= a < 2^63 -> - 2^63 <= b < 2^63 ->
  let ll := lo32 a * lo32 b in
  let lh := lo32 a * Z.shiftr b 32 in
  let hl := Z.shiftr a 32 * lo32 b in
  let hh := Z.shiftr a 32 * Z.shiftr b 32 in
  let mid34 := Z.shiftr ll 32 + lo32 lh + lo32 hl in
  (- 2^63 <= Z.shiftr a 32 < 2^63) /\ (- 2^63 <= Z.shiftr b 32 < 2^63) /\
  0 <= ll < 2^64 /\ - 2^63 <= lh < 2^63 /\ - 2^63 <= hl < 2^63 /\ - 2^63 <= hh < 2^63 /\
  0 <= mid34 < 2^64 /\
  - 2^63 <= hh + Z.shiftr lh 32 < 2^63 /\
  - 2^63 <= hh + Z.shiftr lh 32 + Z.shiftr hl 32 < 2^63 /\
  hh + Z.shiftr lh 32 + Z.shiftr hl 32 + Z.shiftr mid34 32 = (a * b) / 2^64 /\
  (Z.shiftl mid34 32 + lo32 ll) mod 2^64 = (a * b) mod 2^64.
Proof.
  intros a b Ha Hb. cbv zeta. unfold lo32.
  rewrite !shiftr_div, !shiftl_mul by lia.
  assert (Ea : a = a / 2^32 * 2^32 + a mod 2^32) by lia.
  assert (Eb : b = b / 2^32 * 2^32 + b mod 2^32) by lia.
  assert (Hal : 0 <= a mod 2^32 <= 2^32 - 1) by lia.
  assert (Hah : - 2^31 <= a / 2^32 <= 2^31 - 1) by lia.
  assert (Hbl : 0 <= b mod 2^32 <= 2^32 - 1) by lia.
  assert (Hbh : - 2^31 <= b / 2^32 <= 2^31 - 1) by lia.
  revert Ea Eb Hal Hah Hbl Hbh.
  generalize (a mod 2^32) (a / 2^32) (b mod 2^32) (b / 2^32).
  intros al ah bl bh Ea Eb Hal Hah Hbl Hbh.
  assert (Hll : 0 <= al * bl <= (2^32 - 1) * (2^32 - 1)) by (clear - Hal Hbl; nia).
  pose proof (mul_us_range al bh Hal Hbh) as Hlh.
  pose proof (mul_us_range bl ah Hbl Hah) as Hhl. rewrite (Z.mul_comm bl ah) in Hhl.
  pose proof (mul_ss_range ah bh Hah Hbh) as Hhh.
  assert (E : a * b = ah * bh * 2^64 + (al * bh + ah * bl) * 2^32 + al * bl) by (subst a b; ring).
  rewrite E. clear E Ea Eb Ha Hb a b.
  revert Hll Hlh Hhl Hhh. generalize (al * bl) (al * bh) (ah * bl) (ah * bh).
  intros ll lh hl hh Hll Hlh Hhl Hhh.
  repeat split; lia.
Qed.

(** *** secp256k1_i128_mul and secp256k1_i128_accum_mul *)

Lemma mul_i64_range : forall a b, - 2^63 <= a < 2^63 -> - 2^63 <= b < 2^63 ->
  - 2^126 <= a * b <= 2^126.
Proof. intros a b Ha Hb. destruct (Z.le_gt_cases 0 a), (Z.le_gt_cases 0 b); nia. Qed.

(** The high half of a product: one can add a carry to it as an int64_t. *)
Lemma mul_i64_hi_range : forall a b, - 2^63 <= a < 2^63 -> - 2^63 <= b < 2^63 ->
  - 2^62 <= hi64 (a * b) <= 2^62.
Proof. intros a b Ha Hb. pose proof (mul_i64_range a b Ha Hb). unfold hi64. lia. Qed.

(** The two halves of [c + d], modulo 2^64:
    [r->lo += lo; hi += r->lo < lo; r->hi += hi], where (hi, lo) are the halves of [d]. *)
Lemma iaccum_lo : forall c d, u64_add (lo64 c) (lo64 d) mod 2^64 = (c + d) mod 2^64.
Proof. intros. unfold lo64. rewrite u64_add_eq. lia. Qed.

Lemma iaccum_hi : forall c d,
  u64_add (hi64 c) (u64_add (hi64 d) (Z.b2z (u64_add (lo64 c) (lo64 d) <? lo64 d))) mod 2^64
  = ((c + d) / 2^64) mod 2^64.
Proof.
  intros c d. rewrite add_carry by apply lo64_range.
  unfold lo64, hi64. rewrite !u64_add_eq. lia.
Qed.
