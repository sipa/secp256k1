(** secp521r1_fe_impl_normalizes_to_zero and secp521r1_fe_impl_normalizes_to_zero_var satisfy
    their specifications. *)
Require Import fv521.base fv521.spec_fe fv521.norm_base fv521.norm_model fv521.norm_lemmas.

Lemma body_fe_normalizes_to_zero :
  semax_body Vprog fe_specs f_secp521r1_fe_impl_normalizes_to_zero fe_normalizes_to_zero_spec.
Proof.
  start_function.
  unfold fe_rep, fe_at. Intros l.
  rename H into Hmag, H0 into Hn, H1 into Hv.
  pose proof (fe_mag_is_u64 _ _ Hmag) as U.
  destruct (normalizes_to_zero_correct m x l Hmag Hv)
    as (a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & r0 & r1 & r2 & r3 & r4 & r5 & r6 & r7 & r8
        & El & Hmodel & Hz0 & Hz1 & Hres & Hr0 & Hearly).
  subst l.
  unfold weak_model, carry_pass, N57, N58 in Hmodel; cbv zeta in Hmodel.
  injection Hmodel as E0 E1 E2 E3 E4 E5 E6 E7 E8.
  split_Forall. unfold u64s; simpl map.
  fwd_seq.
  forward.
  apply andp_right; [apply prop_right|].
  - rewrite !eq64_u64 by first [exact Hz0 | exact Hz1 | apply is_u64_const; reflexivity].
    rewrite b2z_lor, <- Hres. reflexivity.
  - unfold fe_rep, fe_at. Exists [a0; a1; a2; a3; a4; a5; a6; a7; a8].
    unfold u64s; simpl map. entailer!.
Qed.

Lemma body_fe_normalizes_to_zero_var :
  semax_body Vprog fe_specs f_secp521r1_fe_impl_normalizes_to_zero_var
    fe_normalizes_to_zero_var_spec.
Proof.
  start_function.
  unfold fe_rep, fe_at. Intros l.
  rename H into Hmag, H0 into Hn, H1 into Hv.
  pose proof (fe_mag_is_u64 _ _ Hmag) as U.
  destruct (normalizes_to_zero_correct m x l Hmag Hv)
    as (a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & r0 & r1 & r2 & r3 & r4 & r5 & r6 & r7 & r8
        & El & Hmodel & Hz0 & Hz1 & Hres & Hr0 & Hearly).
  subst l.
  unfold weak_model, carry_pass, N57, N58 in Hmodel; cbv zeta in Hmodel.
  injection Hmodel as E0 E1 E2 E3 E4 E5 E6 E7 E8.
  split_Forall. unfold u64s; simpl map.
  do 6 fwd'.
  forward_if.
  - (* limb 0 is neither 0 nor 0x3FFFFFFFFFFFFFF *)
    match goal with H : Int.and _ _ <> Int.zero |- _ => rename H into Hc end.
    rewrite E0 in Hc. apply and_b2z_nonzero in Hc. destruct Hc as [N0 N1].
    rewrite eq64_u64 in N0, N1 by first [exact Hr0 | apply is_u64_const; reflexivity].
    apply negb_true_iff, Z.eqb_neq in N0. apply negb_true_iff, Z.eqb_neq in N1.
    specialize (Hearly N0 N1).
    forward.
    apply andp_right; [apply prop_right|].
    + rewrite Hearly. reflexivity.
    + unfold fe_rep, fe_at. Exists [a0; a1; a2; a3; a4; a5; a6; a7; a8].
      unfold u64s; simpl map. entailer!.
  - fwd_seq.
    forward.
    apply andp_right; [apply prop_right|].
    + rewrite !eq64_u64 by first [exact Hz0 | exact Hz1 | apply is_u64_const; reflexivity].
      rewrite b2z_lor, <- Hres. reflexivity.
    + unfold fe_rep, fe_at. Exists [a0; a1; a2; a3; a4; a5; a6; a7; a8].
      unfold u64s; simpl map. entailer!.
Qed.
