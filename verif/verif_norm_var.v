(** secp521r1_fe_impl_normalize_var satisfies its specification. *)
Require Import fv521.base fv521.spec_fe fv521.norm_base fv521.norm_model fv521.norm_lemmas.

Lemma body_fe_normalize_var :
  semax_body Vprog fe_specs f_secp521r1_fe_impl_normalize_var fe_normalize_var_spec.
Proof.
  start_function.
  unfold fe_rep, fe_at. Intros l.
  rename H into Hmag, H0 into Hn, H1 into Hv.
  pose proof (fe_mag_is_u64 _ _ Hmag) as U.
  destruct (normalize_var_correct m x l Hmag Hv)
    as (a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & r0 & r1 & r2 & r3 & r4 & r5 & r6 & r7 & r8
        & f0 & f1 & f2 & f3 & f4 & f5 & f6 & f7 & f8
        & El & Hmodel & Hr8 & Hall & Hxm & Hx0 & Hx1 & Hnorm & Hfv).
  subst l.
  unfold weak_model, carry_pass, N57, N58 in Hmodel; cbv zeta in Hmodel.
  injection Hmodel as E0 E1 E2 E3 E4 E5 E6 E7 E8.
  split_Forall. unfold u64s; simpl map.
  do 37 fwd'.
  rewrite E0, E1, E2, E3, E4, E5, E6, E7, E8.
  fwd'.
  rewrite signed_and_b2z. norm_eq64.
  rewrite eq64_u64 by first [exact Hall | apply is_u64_const; reflexivity].
  match goal with |- context [Z.lor (Z.shiftr r8 57) ?b] =>
    change (Z.lor (Z.shiftr r8 57) b) with (x_model r0 r1 r2 r3 r4 r5 r6 r7 r8) end.
  forward_if (PROP ()
              LOCAL (temp _t0 (u64 f0); temp _t1 (u64 f1); temp _t2 (u64 f2); temp _t3 (u64 f3);
                     temp _t4 (u64 f4); temp _t5 (u64 f5); temp _t6 (u64 f6); temp _t7 (u64 f7);
                     temp _t8 (u64 f8); temp _r r)
              SEP (data_at sh t_fe
                     [u64 a0; u64 a1; u64 a2; u64 a3; u64 a4; u64 a5; u64 a6; u64 a7; u64 a8] r)).
  - (* the value is at least p *)
    match goal with H : Int64.repr _ <> Int64.zero |- _ => rename H into Hc end.
    assert (Hnz : x_model r0 r1 r2 r3 r4 r5 r6 r7 r8 <> 0)
      by (intro Hz; apply Hc; rewrite Hz; reflexivity).
    specialize (Hx1 Hnz).
    unfold final_pass, carry_pass, N57, N58 in Hx1; cbv beta iota zeta in Hx1.
    injection Hx1 as F0 F1 F2 F3 F4 F5 F6 F7 F8.
    do 18 fwd'.
    rewrite F0, F1, F2, F3, F4, F5, F6, F7, F8.
    entailer!.
  - (* the value is below p *)
    match goal with H : Int64.repr _ = Int64.zero |- _ => rename H into Hc end.
    specialize (Hx0 (repr64_zero _ Hxm Hc)).
    injection Hx0 as <- <- <- <- <- <- <- <- <-.
    forward.
    entailer!.
  - repeat fwd'.
    pose proof (fe_norm_mag _ Hnorm) as Hfmag.
    unfold fe_rep, fe_at.
    Exists [f0; f1; f2; f3; f4; f5; f6; f7; f8].
    unfold u64s; simpl map.
    entailer!.
Qed.
