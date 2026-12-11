(** secp521r1_scalar_get_bits_var satisfies its specification. *)
Require Import fv521.scb_base.

Lemma body_scalar_get_bits_var : semax_body Vprog Gprog f_secp521r1_scalar_get_bits_var scalar_get_bits_var_spec.
Proof.
  start_function.
  rename H into Ho, H0 into Hc, H1 into Hb.
  unfold scalar_rep, sc_at. Intros.
  assert (Hq : 0 <= offset / 64 < 9) by (apply offset_limb; lia).
  assert (Hq' : 0 <= (offset + count - 1) / 64 < 9) by (apply offset_limb; lia).
  pose proof (offset_shr6 offset ltac:(rep_lia)) as Eq.
  pose proof (mask32 count Hc) as Em.
  unfold u64s.
  forward_call a.
  assert_PROP (0 <= Int.unsigned (Int.shru (Int.repr offset) (Int.repr 6)) <
               Zlength (map Int64.repr (sc_limbs x))).
  { entailer!. rewrite Eq, Int.unsigned_repr by rep_lia.
    rewrite Zlength_map, sc_limbs_Zlength. lia. }
  forward_if.
  - (* the bits are in one limb *)
    match goal with E : Int.shru (Int.sub _ _) _ = _ |- _ => rename E into Hbr end.
    rewrite add_repr, sub_repr in Hbr. rewrite !offset_shr6 in Hbr by rep_lia.
    apply repr_inj_unsigned in Hbr; [| rep_lia | rep_lia].
    pose proof (bits_var_one offset count Ho ltac:(lia) Hbr) as Hone.
    forward.
    forward.
    + apply prop_right. split; [apply shift_tc | apply mask_tc; assumption].
    + rewrite Eq, Em. rewrite get_bits_one_ret by lia.
      unfold scalar_rep, sc_at, u64s.
      entailer!.
  - (* the bits are in two limbs *)
    match goal with E : Int.shru (Int.sub _ _) _ <> _ |- _ => rename E into Hbr end.
    rewrite add_repr, sub_repr in Hbr. rewrite !offset_shr6 in Hbr by rep_lia.
    assert (Hne : (offset + count - 1) / 64 <> offset / 64) by congruence.
    destruct (bits_var_two offset count Ho Hc Hb Hne) as (Hs2 & Hq2).
    assert_PROP (0 <= Int.unsigned (Int.add (Int.shru (Int.repr offset) (Int.repr 6))
                                      (Int.repr 1)) <
                 Zlength (map Int64.repr (sc_limbs x))).
    { entailer!. rewrite Eq, add_repr, Int.unsigned_repr by rep_lia.
      rewrite Zlength_map, sc_limbs_Zlength. lia. }
    forward.
    forward.
    forward.
    + apply prop_right.
      split; [apply mask_tc; assumption |]. split; [apply shift_tc | apply shift_tc2; lia].
    + rewrite Eq, Em, add_repr. rewrite get_bits_two_ret by lia.
      unfold scalar_rep, sc_at, u64s.
      entailer!.
Qed.
