(** secp521r1_fe_impl_normalize_weak satisfies its specification. *)
Require Import fv521.base fv521.spec_fe fv521.norm_base fv521.norm_model fv521.norm_lemmas.

Lemma body_fe_normalize_weak :
  semax_body Vprog fe_specs f_secp521r1_fe_impl_normalize_weak fe_normalize_weak_spec.
Proof.
  start_function.
  unfold fe_rep, fe_at. Intros l.
  rename H into Hmag, H0 into Hn, H1 into Hv.
  pose proof (fe_mag_is_u64 _ _ Hmag) as U.
  destruct (normalize_weak_correct m n x l Hmag Hn Hv)
    as (a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & r0 & r1 & r2 & r3 & r4 & r5 & r6 & r7 & r8
        & -> & Hmodel & Hmag' & Hn' & Hv').
  unfold weak_model, carry_pass, N57, N58 in Hmodel; cbv zeta in Hmodel.
  injection Hmodel as E0 E1 E2 E3 E4 E5 E6 E7 E8.
  split_Forall. unfold u64s; simpl map.
  repeat fwd'.
  rewrite E0, E1, E2, E3, E4, E5, E6, E7, E8.
  unfold fe_rep, fe_at.
  Exists [r0; r1; r2; r3; r4; r5; r6; r7; r8].
  unfold u64s; simpl map.
  entailer!.
Qed.
