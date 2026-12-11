(** Common definitions of the proofs of the tests, the comparisons and the bit extraction of
    the scalar code: the function context and the machine operations that base.v does not
    cover. *)
Require Export fv521.base fv521.Sc fv521.spec_fe fv521.spec_int128 fv521.spec_scalar
  fv521.sc_lemmas fv521.ops_base fv521.word_lemmas fv521.scb_lemmas.

Definition Gprog : funspecs := int128_specs ++ sc_helper_specs ++ scalar_specs.

Lemma xor64_u64 : forall x y, Int64.xor (Int64.repr x) (Int64.repr y) = Int64.repr (Z.lxor x y).
Proof.
  intros. apply Int64.same_bits_eq. intros i Hi.
  rewrite Int64.bits_xor by assumption. rewrite !Int64.testbit_repr by assumption.
  rewrite Z.lxor_spec. reflexivity.
Qed.

(** The comparisons of two uint64_t, as the symbolic execution leaves them. *)
Lemma cmpu64_gt : forall x y, is_u64 x -> is_u64 y ->
  Int64.cmpu Cgt (Int64.repr x) (Int64.repr y) = (y <? x).
Proof. intros. unfold Int64.cmpu. apply ltu64_repr; assumption. Qed.

Lemma cmpu64_lt : forall x y, is_u64 x -> is_u64 y ->
  Int64.cmpu Clt (Int64.repr x) (Int64.repr y) = (x <? y).
Proof. intros. unfold Int64.cmpu. apply ltu64_repr; assumption. Qed.

(** [y |= g & ~n] for the flags of the comparison loops. *)
Lemma flag_step : forall y g n : bool,
  Int.or (Int.repr (if y then 1 else 0))
    (Int.and (Int.repr (Z.b2z g)) (Int.not (Int.repr (if n then 1 else 0)))) =
  Int.repr (if (y || (g && negb n))%bool then 1 else 0).
Proof. intros [] [] []; reflexivity. Qed.

(** The parts of the bit extraction: the limb [offset >> 6], the shift [offset & 0x3F] and
    the mask [0xFFFFFFFF >> (32 - count)]. *)
Lemma offset_shr6 : forall offset, 0 <= offset <= Int.max_unsigned ->
  Int.shru (Int.repr offset) (Int.repr 6) = Int.repr (offset / 64).
Proof.
  intros. unfold Int.shru. rewrite !Int.unsigned_repr by rep_lia.
  rewrite (shiftr_div offset 6) by lia. reflexivity.
Qed.

Lemma offset_land63 : forall offset, Z.land offset 63 = offset mod 64.
Proof. intro. apply (land_ones offset 6). lia. Qed.

Lemma mask32 : forall count, 1 <= count <= 32 ->
  Int.shru (Int.repr (-1)) (Int.sub (Int.repr 32) (Int.repr count)) = Int.repr (2^count - 1).
Proof.
  intros. rewrite sub_repr. unfold Int.shru. rewrite (Int.unsigned_repr (32 - count)) by rep_lia.
  change (Int.unsigned (Int.repr (-1))) with (2^32 - 1).
  rewrite mask32_shiftr by lia. reflexivity.
Qed.

Lemma mm64 : forall z, Int64.Z_mod_modulus z = z mod 2^64.
Proof. intro. rewrite Int64.Z_mod_modulus_eq. reflexivity. Qed.

(** The conditions of the shifts. *)
Lemma shift_tc : forall offset,
  Int.unsigned (Int.repr (Z.land offset 63)) < Int.unsigned Int64.iwordsize'.
Proof.
  intro. rewrite offset_land63. pose proof (Z.mod_pos_bound offset 64 ltac:(lia)).
  rewrite Int.unsigned_repr by rep_lia. change (Int.unsigned Int64.iwordsize') with 64. lia.
Qed.

Lemma shift_tc2 : forall offset, 0 < offset mod 64 ->
  Int.unsigned (Int.repr (64 - Z.land offset 63)) < Int.unsigned Int64.iwordsize'.
Proof.
  intros offset H. rewrite offset_land63. pose proof (Z.mod_pos_bound offset 64 ltac:(lia)).
  rewrite Int.unsigned_repr by rep_lia. change (Int.unsigned Int64.iwordsize') with 64. lia.
Qed.

Lemma mask_tc : forall count, 1 <= count <= 32 -> 32 - count < Int.unsigned Int.iwordsize.
Proof. intros. change (Int.unsigned Int.iwordsize) with 32. lia. Qed.

(** The value that secp521r1_scalar_get_bits_limb32 and the first branch of
    secp521r1_scalar_get_bits_var return, as the symbolic execution leaves it. *)
Lemma get_bits_one_ret : forall x offset count,
  0 <= offset < 576 -> 1 <= count <= 32 -> offset mod 64 + count <= 64 ->
  Int.repr
    (Int64.Z_mod_modulus
       (Z.land
          (Int64.Z_mod_modulus
             (Z.shiftr
                (Int64.unsigned
                   (Int64.repr (Znth (Int.unsigned (Int.repr (offset / 64))) (sc_limbs x))))
                (Int64.Z_mod_modulus (Int.unsigned (Int.repr (Z.land offset 63))))))
          (Int64.Z_mod_modulus (Int.unsigned (Int.repr (2 ^ count - 1)))))) =
  Int.repr ((x / 2 ^ offset) mod 2 ^ count).
Proof.
  intros x offset count Ho Hc Hs.
  pose proof (offset_limb offset Ho) as Hq.
  pose proof (Z.mod_pos_bound offset 64 ltac:(lia)) as Hsr.
  pose proof (mask_range count ltac:(lia)) as Hm.
  assert (Uq : is_u64 (Znth (offset / 64) (sc_limbs x)))
    by (apply sublist.Forall_Znth; [rewrite sc_limbs_Zlength; lia | apply sc_limbs_is_u64]).
  unfold is_u64 in Uq.
  rewrite offset_land63, !mm64.
  rewrite !Int.unsigned_repr by rep_lia. rewrite Int64.unsigned_repr by rep_lia.
  rewrite (Z.mod_small (offset mod 64)), (Z.mod_small (2 ^ count - 1)) by lia.
  rewrite bits_one_mod by lia.
  rewrite Znth_sc_limbs by lia. rewrite get_bits_one by lia. reflexivity.
Qed.

(** The value that the second branch of secp521r1_scalar_get_bits_var returns. *)
Lemma get_bits_two_ret : forall x offset count,
  0 <= offset -> offset / 64 + 1 < 9 -> 1 <= count <= 32 -> 0 < offset mod 64 ->
  Int.repr
    (Int64.Z_mod_modulus
       (Z.land
          (Int64.Z_mod_modulus
             (Z.lor
                (Int64.Z_mod_modulus
                   (Z.shiftr
                      (Int64.unsigned
                         (Int64.repr (Znth (Int.unsigned (Int.repr (offset / 64))) (sc_limbs x))))
                      (Int64.Z_mod_modulus (Int.unsigned (Int.repr (Z.land offset 63))))))
                (Int64.Z_mod_modulus
                   (Z.shiftl
                      (Int64.unsigned
                         (Int64.repr
                            (Znth (Int.unsigned (Int.repr (offset / 64 + 1))) (sc_limbs x))))
                      (Int64.Z_mod_modulus
                         (Int.unsigned (Int.repr (64 - Z.land offset 63))))))))
          (Int64.Z_mod_modulus (Int.unsigned (Int.repr (2 ^ count - 1)))))) =
  Int.repr ((x / 2 ^ offset) mod 2 ^ count).
Proof.
  intros x offset count Ho Hq1 Hc Hs.
  assert (Hq : 0 <= offset / 64) by (apply Z.div_pos; lia).
  pose proof (Z.mod_pos_bound offset 64 ltac:(lia)) as Hsr.
  pose proof (mask_range count ltac:(lia)) as Hm.
  assert (Uq : is_u64 (Znth (offset / 64) (sc_limbs x)))
    by (apply sublist.Forall_Znth; [rewrite sc_limbs_Zlength; lia | apply sc_limbs_is_u64]).
  assert (Uq1 : is_u64 (Znth (offset / 64 + 1) (sc_limbs x)))
    by (apply sublist.Forall_Znth; [rewrite sc_limbs_Zlength; lia | apply sc_limbs_is_u64]).
  unfold is_u64 in Uq, Uq1.
  rewrite offset_land63, !mm64.
  rewrite !Int.unsigned_repr by rep_lia. rewrite !Int64.unsigned_repr by rep_lia.
  rewrite (Z.mod_small (offset mod 64)), (Z.mod_small (64 - offset mod 64)),
    (Z.mod_small (2 ^ count - 1)) by lia.
  rewrite bits_two_mod by lia.
  rewrite !Znth_sc_limbs by lia. rewrite get_bits_two by lia. reflexivity.
Qed.
