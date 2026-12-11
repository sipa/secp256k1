(** secp521r1_fe_half satisfies its specification. *)
Require Import fv521.base fv521.spec_fe fv521.ops_lemmas fv521.ops_base.

Lemma body_fe_half : semax_body Vprog fe_specs f_secp521r1_fe_impl_half fe_half_spec.
Proof.
  start_function.
  unfold fe_rep, fe_at. Intros l.
  rename H0 into Hl, H1 into Hln, H2 into Hlv.
  pose proof (fe_mag_is_u64 _ _ Hl) as Ul.
  destruct (fe_half_limbs m l Hl)
    as (a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & -> & Hmag & Hval).
  cbv zeta in Hmag, Hval.
  set (l' := [u64_add (Z.shiftr (u64_sub a0 (Z.land a0 1)) 1) (Z.shiftl (Z.land a1 1) 57);
              u64_add (Z.shiftr a1 1) (Z.shiftl (Z.land a2 1) 57);
              u64_add (Z.shiftr a2 1) (Z.shiftl (Z.land a3 1) 57);
              u64_add (Z.shiftr a3 1) (Z.shiftl (Z.land a4 1) 57);
              u64_add (Z.shiftr a4 1) (Z.shiftl (Z.land a5 1) 57);
              u64_add (Z.shiftr a5 1) (Z.shiftl (Z.land a6 1) 57);
              u64_add (Z.shiftr a6 1) (Z.shiftl (Z.land a7 1) 57);
              u64_add (Z.shiftr a7 1) (Z.shiftl (Z.land a8 1) 57);
              u64_add (Z.shiftr a8 1) (Z.shiftl (Z.land a0 1) 56)]) in *.
  assert (Hv : feq (feval l') (x * 2 ^ 520)) by (rewrite Hval, Hlv; reflexivity).
  split_Forall. unfold u64s; simpl map.
  repeat fwds.
  unfold fe_rep, fe_at.
  Exists l'. subst l'.
  unfold u64s; simpl map.
  entailer!.
Qed.
