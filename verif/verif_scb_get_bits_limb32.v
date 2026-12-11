(** secp521r1_scalar_get_bits_limb32 satisfies its specification. *)
Require Import fv521.scb_base.

Lemma body_scalar_get_bits_limb32 : semax_body Vprog Gprog f_secp521r1_scalar_get_bits_limb32 scalar_get_bits_limb32_spec.
Proof.
  start_function.
  rename H into Ho, H0 into Hc, H1 into Hb, H2 into H32.
  unfold scalar_rep, sc_at. Intros.
  assert (Hq : 0 <= offset / 64 < 9) by (apply offset_limb; lia).
  pose proof (bits_limb32_one offset count Ho ltac:(lia) H32) as Hone.
  pose proof (offset_shr6 offset ltac:(rep_lia)) as Eq.
  pose proof (mask32 count Hc) as Em.
  unfold u64s.
  forward_call a.
  assert_PROP (0 <= Int.unsigned (Int.shru (Int.repr offset) (Int.repr 6)) <
               Zlength (map Int64.repr (sc_limbs x))).
  { entailer!. rewrite Eq, Int.unsigned_repr by rep_lia.
    rewrite Zlength_map, sc_limbs_Zlength. lia. }
  forward.
  forward.
  - apply prop_right. split; [apply shift_tc | apply mask_tc; assumption].
  - rewrite Eq, Em. rewrite get_bits_one_ret by lia.
    unfold scalar_rep, sc_at, u64s.
    entailer!.
Qed.
