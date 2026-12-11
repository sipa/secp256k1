(** secp521r1_fe_add satisfies its specification. *)
Require Import fv521.base fv521.spec_fe fv521.fe_add_lemmas.

Lemma body_fe_add : semax_body Vprog fe_specs f_secp521r1_fe_impl_add fe_add_spec.
Proof.
  start_function.
  unfold fe_rep, fe_at. Intros lr la.
  rename H0 into Hr, H1 into Hrn, H2 into Hrv, H3 into Ha, H4 into Han, H5 into Hav.
  pose proof (fe_mag_is_u64 _ _ Hr) as Ur. pose proof (fe_mag_is_u64 _ _ Ha) as Ua.
  destruct (fe_add_limbs mr ma lr la Hr Ha ltac:(lia))
    as (r0 & r1 & r2 & r3 & r4 & r5 & r6 & r7 & r8 & a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8
        & -> & -> & Hmag & Hval).
  assert (Hv : feq (feval [u64_add r0 a0; u64_add r1 a1; u64_add r2 a2; u64_add r3 a3;
                           u64_add r4 a4; u64_add r5 a5; u64_add r6 a6; u64_add r7 a7;
                           u64_add r8 a8]) (xr + xa))
    by (rewrite Hval, Hrv, Hav; reflexivity).
  split_Forall. unfold u64s; simpl map.
  repeat fwd.
  unfold fe_rep, fe_at.
  Exists [u64_add r0 a0; u64_add r1 a1; u64_add r2 a2; u64_add r3 a3; u64_add r4 a4;
          u64_add r5 a5; u64_add r6 a6; u64_add r7 a7; u64_add r8 a8]
         [a0; a1; a2; a3; a4; a5; a6; a7; a8].
  unfold u64s; simpl map.
  entailer!.
Qed.
