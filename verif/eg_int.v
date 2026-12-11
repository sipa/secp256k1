(** Machine operations on unsigned int values, as the symbolic execution of
    secp521r1_ecmult_gen_gej leaves them, in terms of the integers of eg_model.v and
    eg_bits.v. *)
Require Import fv521.base fv521.spec_fe fv521.eg_model fv521.eg_rotr32 fv521.eg_bits.

(** Shifts of an unsigned value by less than 32 bits. *)
Lemma shru_repr : forall x s, 0 <= x < 2 ^ 32 -> 0 <= s < 32 ->
  Int.shru (Int.repr x) (Int.repr s) = Int.repr (Z.shiftr x s).
Proof.
  intros. unfold Int.shru. rewrite !Int.unsigned_repr by rep_lia. reflexivity.
Qed.

Lemma shlu_repr : forall x s, 0 <= x < 2 ^ 32 -> 0 <= s < 32 ->
  Int.shl (Int.repr x) (Int.repr s) = Int.repr (Z.shiftl x s).
Proof.
  intros. unfold Int.shl. rewrite !Int.unsigned_repr by rep_lia. reflexivity.
Qed.

Lemma repr32_mod : forall x, Int.repr (x mod 2 ^ 32) = Int.repr x.
Proof.
  intro. apply Int.eqm_samerepr, Int.eqm_sym. apply Zbits.eqmod_mod. reflexivity.
Qed.

(** Exclusive or and complement. *)
Lemma xor_repr : forall a b, Int.xor (Int.repr a) (Int.repr b) = Int.repr (Z.lxor a b).
Proof.
  intros. apply Int.same_bits_eq. intros i Hi.
  rewrite Int.bits_xor, !Int.testbit_repr, Z.lxor_spec by exact Hi. reflexivity.
Qed.

Lemma not_repr : forall a, Int.not (Int.repr a) = Int.repr (Z.lnot a).
Proof.
  intro. unfold Int.not. change Int.mone with (Int.repr (-1)).
  rewrite xor_repr, Z.lxor_m1_r. reflexivity.
Qed.

(** ** The loop over the teeth *)

(** bit_pos >> 5 and bit_pos & 0x1f. *)
Lemma eg_pos_shru : forall pos, 0 <= pos < 528 ->
  Int.shru (Int.repr pos) (Int.repr 5) = Int.repr (Z.shiftr pos 5).
Proof. intros. apply shru_repr; [change (2 ^ 32) with 4294967296|]; lia. Qed.

(** bits &= ~(1 << tooth); bits ^= bitdata << tooth. *)
Lemma eg_bits_next_int : forall bits bitdata tooth, 0 <= bitdata < 2 ^ 32 -> 0 <= tooth < 32 ->
  Int.xor (Int.and (Int.repr bits) (Int.not (Int.shl (Int.repr 1) (Int.repr tooth))))
          (Int.shl (Int.repr bitdata) (Int.repr tooth)) =
  Int.repr (eg_bits_next bits bitdata tooth).
Proof.
  intros bits bitdata tooth Hb Ht. unfold eg_bits_next.
  rewrite <- xor_repr, <- and_repr, !repr32_mod, <- not_repr.
  rewrite <- (shlu_repr 1 tooth) by lia. rewrite <- (shlu_repr bitdata tooth) by lia.
  reflexivity.
Qed.

(** ** sign and abs *)

(** sign = (bits >> 5) & 1 and abs = (bits ^ -sign) & 31, as [eg_lookup] has them. *)
Lemma eg_sign_int : forall bits, 0 <= bits < 2 ^ 32 ->
  Int.and (Int.shru (Int.repr bits) (Int.repr 5)) (Int.repr 1) =
  Int.repr (Z.land (Z.shiftr bits 5) 1).
Proof. intros. rewrite shru_repr by lia. apply and_repr. Qed.

Lemma eg_abs_int : forall bits sign,
  Int.and (Int.xor (Int.repr bits) (Int.neg (Int.repr sign))) (Int.repr 31) =
  Int.repr (Z.land (Z.lxor bits ((- sign) mod 2 ^ 32)) 31).
Proof. intros. rewrite neg_repr, <- (repr32_mod (- sign)), xor_repr, and_repr. reflexivity. Qed.

(** index == abs. *)
Lemma eg_index_eq_int : forall index abs, 0 <= index < 32 -> 0 <= abs < 32 ->
  bool2val (Int.eq (Int.repr index) (Int.repr abs)) = bool_int (index =? abs).
Proof.
  intros index abs Hi Ha. unfold bool_int. destruct (Z.eqb_spec index abs) as [-> | Hne].
  - rewrite Int.eq_true. reflexivity.
  - rewrite Int.eq_false; [reflexivity|].
    intro E. apply repr_inj_unsigned in E; rep_lia.
Qed.

(** sign, which is 0 or 1, as the flag of secp521r1_fe_cmov. *)
Lemma eg_sign_bool_int : forall sign, sign = 0 \/ sign = 1 ->
  Vint (Int.repr sign) = bool_int (sign =? 1).
Proof. intros sign [-> | ->]; reflexivity. Qed.
