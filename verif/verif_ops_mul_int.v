(** secp521r1_fe_mul_int_unchecked satisfies its specification. *)
Require Import fv521.base fv521.spec_fe fv521.ops_lemmas fv521.ops_base.

Lemma body_fe_mul_int :
  semax_body Vprog fe_specs f_secp521r1_fe_impl_mul_int_unchecked fe_mul_int_spec.
Proof.
  start_function.
  unfold fe_rep, fe_at. Intros l.
  rename H1 into Hl, H2 into Hln, H3 into Hlv.
  pose proof (fe_mag_is_u64 _ _ Hl) as Ul.
  destruct (fe_mul_int_limbs m a l Hl ltac:(lia) ltac:(lia))
    as (a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & -> & Hmag & Hval).
  assert (Hv : feq (feval [u64_mul a0 a; u64_mul a1 a; u64_mul a2 a; u64_mul a3 a;
                           u64_mul a4 a; u64_mul a5 a; u64_mul a6 a; u64_mul a7 a;
                           u64_mul a8 a]) (x * a))
    by (rewrite Hval, Hlv; reflexivity).
  split_Forall. unfold u64s; simpl map.
  repeat fwdu.
  unfold fe_rep, fe_at.
  Exists [u64_mul a0 a; u64_mul a1 a; u64_mul a2 a; u64_mul a3 a; u64_mul a4 a;
          u64_mul a5 a; u64_mul a6 a; u64_mul a7 a; u64_mul a8 a].
  unfold u64s; simpl map.
  entailer!.
Qed.
