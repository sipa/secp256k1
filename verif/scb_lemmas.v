(** Arithmetic of the tests, the comparisons and the bit extraction of the scalar code
    (scalar_9x64_impl.h): is_zero, eq, check_overflow, get_bits_limb32 and get_bits_var.
    Mathematics only; no C code here. *)
From Stdlib Require Import ZArith Lia List Bool.
Require Import fv521.Sc fv521.word_lemmas.
Import ListNotations.
Local Open Scope Z_scope.

(** A limb. *)
Abbreviation limb a := (0 <= a < 2^64).

(** ** The bitwise or of limbs: is_zero, eq *)

Lemma lor_limb : forall x y, limb x -> limb y -> limb (Z.lor x y).
Proof.
  intros x y Hx Hy.
  destruct (Z.eq_dec x 0) as [->|Hx0]; [rewrite Z.lor_0_l; assumption|].
  destruct (Z.eq_dec y 0) as [->|Hy0]; [rewrite Z.lor_0_r; assumption|].
  assert (0 <= Z.lor x y) by (apply Z.lor_nonneg; lia).
  split; [assumption|].
  assert (Z.lor x y <> 0) by (intro E; apply Z.lor_eq_0_iff in E; lia).
  apply Z.log2_lt_pow2; [lia|].
  rewrite Z.log2_lor by lia.
  apply Z.max_lub_lt; apply Z.log2_lt_pow2; lia.
Qed.

Lemma lxor_limb : forall x y, limb x -> limb y -> limb (Z.lxor x y).
Proof.
  intros x y Hx Hy.
  assert (0 <= Z.lxor x y) by (apply Z.lxor_nonneg; lia).
  split; [assumption|].
  destruct (Z.eq_dec (Z.lxor x y) 0) as [->|Hn]; [reflexivity|].
  apply Z.log2_lt_pow2; [lia|].
  eapply Z.le_lt_trans; [apply Z.log2_lxor; lia|].
  destruct (Z.eq_dec x 0) as [->|Hx0]; destruct (Z.eq_dec y 0) as [->|Hy0];
    apply Z.max_lub_lt; try (apply Z.log2_lt_pow2; lia); reflexivity.
Qed.

Lemma limbs_val_nonneg : forall l, Forall (fun a => limb a) l -> 0 <= limbs_val l.
Proof. intros l Hl. apply limbs_val_range in Hl. lia. Qed.

Lemma fold_lor_limb : forall l b, Forall (fun a => limb a) l -> limb b ->
  limb (fold_left Z.lor l b).
Proof.
  induction l as [|a l IH]; intros b Hl Hb; cbn [fold_left]; [assumption|].
  inversion Hl; subst. apply IH; [assumption|]. apply lor_limb; assumption.
Qed.

(** The bitwise or of limbs is 0 if and only if their value is. *)
Lemma fold_lor_zero : forall l b, Forall (fun a => limb a) l ->
  (fold_left Z.lor l b = 0 <-> b = 0 /\ limbs_val l = 0).
Proof.
  induction l as [|a l IH]; intros b Hl; cbn [fold_left limbs_val]; [tauto|].
  inversion Hl as [|? ? Ha Hl']; subst.
  rewrite IH by assumption. rewrite Z.lor_eq_0_iff.
  pose proof (limbs_val_nonneg l Hl'). lia.
Qed.

(** secp521r1_scalar_is_zero *)
Lemma limbs_is_zero : forall l, Forall (fun a => limb a) l ->
  limb (fold_left Z.lor l 0) /\ (fold_left Z.lor l 0 =? 0) = (limbs_val l =? 0).
Proof.
  intros l Hl. split; [apply fold_lor_limb; [assumption | lia]|].
  apply eq_true_iff_eq. rewrite !Z.eqb_eq, fold_lor_zero by assumption. tauto.
Qed.

(** The bitwise or of the limbs of [a ^ b], for pairs of limbs. *)
Definition xor_or (acc : Z) (p : Z * Z) : Z := Z.lor acc (Z.lxor (fst p) (snd p)).

Lemma fold_xor_or_limb : forall la lb b,
  Forall (fun a => limb a) la -> Forall (fun a => limb a) lb -> limb b ->
  limb (fold_left xor_or (combine la lb) b).
Proof.
  induction la as [|a la IH]; intros lb b Ha Hb Hacc; cbn [combine fold_left]; [assumption|].
  destruct lb as [|b' lb]; cbn [combine fold_left]; [assumption|].
  inversion Ha; inversion Hb; subst. apply IH; try assumption.
  unfold xor_or; cbn [fst snd]. apply lor_limb; [assumption|]. apply lxor_limb; assumption.
Qed.

Lemma fold_xor_or_zero : forall la lb b, length la = length lb ->
  (fold_left xor_or (combine la lb) b = 0 <-> b = 0 /\ la = lb).
Proof.
  induction la as [|a la IH]; intros [|b' lb] b Hlen; try discriminate Hlen;
    cbn [combine fold_left]; [tauto|].
  injection Hlen as Hlen. rewrite IH by assumption.
  unfold xor_or; cbn [fst snd]. rewrite Z.lor_eq_0_iff, Z.lxor_eq_0_iff.
  split.
  - intros ((-> & ->) & ->). auto.
  - intros (-> & E). injection E as -> ->. auto.
Qed.

(** secp521r1_scalar_eq *)
Lemma limbs_eq : forall la lb, length la = length lb ->
  Forall (fun a => limb a) la -> Forall (fun a => limb a) lb ->
  limb (fold_left xor_or (combine la lb) 0) /\
  (fold_left xor_or (combine la lb) 0 =? 0) = (limbs_val la =? limbs_val lb).
Proof.
  intros la lb Hlen Ha Hb. split; [apply fold_xor_or_limb; try assumption; lia|].
  apply eq_true_iff_eq. rewrite !Z.eqb_eq, fold_xor_or_zero by assumption.
  split.
  - intros (_ & ->). reflexivity.
  - intro E. split; [reflexivity|]. apply limbs_val_inj; assumption.
Qed.

(** ** Comparison from the most significant limb: check_overflow *)

(** The flag of the comparison of [a :: la] with [b :: lb], from the flags of the comparison
    of the more significant limbs [la] with [lb] and the comparison of [a] with [b]. *)
Lemma limbs_lt_cons : forall a b la lb, limb a -> limb b ->
  (limbs_val (a :: la) <? limbs_val (b :: lb)) =
  (limbs_val la <? limbs_val lb) || ((a <? b) && negb (limbs_val lb <? limbs_val la)).
Proof.
  intros a b la lb Ha Hb. cbn [limbs_val].
  set (A := limbs_val la). set (B := limbs_val lb).
  destruct (Z.ltb_spec A B), (Z.ltb_spec a b), (Z.ltb_spec B A); cbn [orb andb negb];
    try (apply Z.ltb_lt; lia); try (apply Z.ltb_ge; lia).
Qed.

(** The same, with the new flag of the opposite comparison: the second flag of the loop. *)
Lemma limbs_lt_cons' : forall a b la lb, limb a -> limb b ->
  (limbs_val (a :: la) <? limbs_val (b :: lb)) =
  (limbs_val la <? limbs_val lb) ||
  ((a <? b) && negb (limbs_val (b :: lb) <? limbs_val (a :: la))).
Proof.
  intros a b la lb Ha Hb. cbn [limbs_val].
  set (A := limbs_val la). set (B := limbs_val lb).
  destruct (Z.ltb_spec A B), (Z.ltb_spec a b),
    (Z.ltb_spec (b + 2^64 * B) (a + 2^64 * A)); cbn [orb andb negb];
    try (apply Z.ltb_lt; lia); try (apply Z.ltb_ge; lia).
Qed.

(** ** Bits: get_bits_limb32, get_bits_var *)

(** [count] bits from bit [offset] that are in one limb. *)
Lemma get_bits_one : forall x offset count,
  0 <= offset -> 0 <= count -> offset mod 64 + count <= 64 ->
  Z.land (Z.shiftr ((x / 2^(64 * (offset / 64))) mod 2^64) (offset mod 64)) (2^count - 1) =
  (x / 2^offset) mod 2^count.
Proof.
  intros x offset count Ho Hc Hs.
  rewrite land_ones by assumption.
  pose proof (Z.div_mod offset 64 ltac:(lia)) as Hqs.
  pose proof (Z.mod_pos_bound offset 64 ltac:(lia)) as Hsr.
  assert (Hq : 0 <= offset / 64) by (apply Z.div_pos; lia).
  set (q := offset / 64) in *. set (s := offset mod 64) in *.
  apply Z.bits_inj'. intros n Hn.
  rewrite !Z.testbit_mod_pow2 by lia.
  destruct (Z.ltb_spec n count); cbn [andb]; [|reflexivity].
  rewrite Z.shiftr_spec by assumption.
  rewrite Z.testbit_mod_pow2 by lia.
  rewrite !Z.div_pow2_bits by lia.
  replace (n + s <? 64) with true by (symmetry; apply Z.ltb_lt; lia). cbn [andb].
  f_equal. lia.
Qed.

(** [count] bits from bit [offset] that are in two limbs, or in the first of them. *)
Lemma get_bits_two : forall x offset count,
  0 <= offset -> 0 <= count <= 64 -> 0 < offset mod 64 ->
  Z.land (Z.lor (Z.shiftr ((x / 2^(64 * (offset / 64))) mod 2^64) (offset mod 64))
                (Z.shiftl ((x / 2^(64 * (offset / 64 + 1))) mod 2^64) (64 - offset mod 64)))
         (2^count - 1) =
  (x / 2^offset) mod 2^count.
Proof.
  intros x offset count Ho Hc Hs.
  rewrite land_ones by lia.
  pose proof (Z.div_mod offset 64 ltac:(lia)) as Hqs.
  pose proof (Z.mod_pos_bound offset 64 ltac:(lia)) as Hsr.
  assert (Hq : 0 <= offset / 64) by (apply Z.div_pos; lia).
  set (q := offset / 64) in *. set (s := offset mod 64) in *.
  apply Z.bits_inj'. intros n Hn.
  rewrite !Z.testbit_mod_pow2 by lia.
  destruct (Z.ltb_spec n count); cbn [andb]; [|reflexivity].
  rewrite Z.lor_spec, Z.shiftr_spec, Z.shiftl_spec by assumption.
  rewrite !Z.testbit_mod_pow2 by lia.
  rewrite (Z.div_pow2_bits x offset) by lia.
  destruct (Z.ltb_spec (n + s) 64); cbn [andb orb].
  - rewrite (Z.testbit_neg_r _ (n - (64 - s))) by lia.
    rewrite andb_false_r, orb_false_r.
    rewrite Z.div_pow2_bits by lia. f_equal. lia.
  - replace (n - (64 - s) <? 64) with true by (symmetry; apply Z.ltb_lt; lia). cbn [andb].
    rewrite Z.div_pow2_bits by lia. f_equal. lia.
Qed.

(** The same values with the reductions modulo 2^64 of the machine operations. *)
Lemma bits_one_mod : forall l s count, 0 <= count <= 32 ->
  (Z.land ((Z.shiftr l s) mod 2^64) (2^count - 1)) mod 2^64 =
  Z.land (Z.shiftr l s) (2^count - 1).
Proof.
  intros l s count Hc. rewrite !land_ones by lia.
  apply Z.bits_inj'. intros n Hn.
  rewrite !Z.testbit_mod_pow2 by lia.
  destruct (Z.ltb_spec n 64), (Z.ltb_spec n count); cbn [andb]; try reflexivity; lia.
Qed.

Lemma bits_two_mod : forall l0 l1 s count, 0 <= count <= 32 ->
  (Z.land ((Z.lor ((Z.shiftr l0 s) mod 2^64) ((Z.shiftl l1 (64 - s)) mod 2^64)) mod 2^64)
          (2^count - 1)) mod 2^64 =
  Z.land (Z.lor (Z.shiftr l0 s) (Z.shiftl l1 (64 - s))) (2^count - 1).
Proof.
  intros l0 l1 s count Hc. rewrite !land_ones by lia.
  apply Z.bits_inj'. intros n Hn.
  rewrite !Z.testbit_mod_pow2 by lia. rewrite !Z.lor_spec.
  rewrite !Z.testbit_mod_pow2 by lia.
  destruct (Z.ltb_spec n 64), (Z.ltb_spec n count); cbn [andb]; try reflexivity; lia.
Qed.

(** The mask [0xFFFFFFFF >> (32 - count)]. *)
Lemma mask32_shiftr : forall count, 0 <= count <= 32 ->
  Z.shiftr (2^32 - 1) (32 - count) = 2^count - 1.
Proof.
  intros count Hc.
  change (2^32 - 1) with (Z.ones 32).
  replace (2^count - 1) with (Z.ones count) by (rewrite Z.ones_equiv; lia).
  apply Z.bits_inj'. intros n Hn.
  rewrite Z.shiftr_spec by assumption.
  rewrite !Z.testbit_ones_nonneg by lia.
  destruct (Z.ltb_spec (n + (32 - count)) 32), (Z.ltb_spec n count); try reflexivity; lia.
Qed.

Lemma mask_range : forall count, 0 <= count <= 32 -> 0 <= 2^count - 1 < 2^32.
Proof.
  intros count Hc.
  assert (0 < 2^count) by (apply Z.pow_pos_nonneg; lia).
  assert (2^count <= 2^32) by (apply Z.pow_le_mono_r; lia).
  lia.
Qed.

(** Where the bits are: in one limb if they are in one 32-bit part, or if the first and the
    last of them are in the same limb; in two limbs otherwise. *)
Lemma bits_limb32_one : forall offset count, 0 <= offset -> 1 <= count ->
  (offset + count - 1) / 32 = offset / 32 -> offset mod 64 + count <= 64.
Proof. intros offset count Ho Hc H. Z.div_mod_to_equations. lia. Qed.

Lemma bits_var_one : forall offset count, 0 <= offset -> 1 <= count ->
  (offset + count - 1) / 64 = offset / 64 -> offset mod 64 + count <= 64.
Proof. intros offset count Ho Hc H. Z.div_mod_to_equations. lia. Qed.

Lemma bits_var_two : forall offset count, 0 <= offset -> 1 <= count <= 32 ->
  offset + count <= 576 -> (offset + count - 1) / 64 <> offset / 64 ->
  32 < offset mod 64 < 64 /\ offset / 64 + 1 < 9.
Proof. intros offset count Ho Hc Hb H. Z.div_mod_to_equations. lia. Qed.

Lemma offset_limb : forall offset, 0 <= offset < 576 -> 0 <= offset / 64 < 9.
Proof. intros offset Ho. Z.div_mod_to_equations. lia. Qed.
