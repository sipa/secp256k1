(** secp521r1_fe_to_storage, secp521r1_fe_from_storage and secp521r1_fe_storage_cmov satisfy
    their specifications. *)
Require Import fv521.base fv521.spec_fe fv521.conv_base fv521.conv_storage_lemmas.

Definition Gprog : funspecs := fe_specs.

Lemma body_fe_to_storage :
  semax_body Vprog Gprog f_secp521r1_fe_impl_to_storage fe_to_storage_spec.
Proof.
  start_function.
  unfold fe_rep, fe_at. Intros l.
  rename H into Hm, H0 into Hn, H1 into Hv.
  pose proof (Hn eq_refl) as Hn'.
  pose proof (fe_mag_is_u64 _ _ Hm) as Ul.
  destruct (to_storage_words l Hn')
    as (a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & w0 & w1 & w2 & w3 & w4 & w5 & w6 & w7 & w8
        & -> & E0 & E1 & E2 & E3 & E4 & E5 & E6 & E7 & E8 & Uw & Hw).
  assert (Hx : storage_val [w0; w1; w2; w3; w4; w5; w6; w7; w8] = x mod p521).
  { rewrite Hw, <- Hv. symmetry. apply Z.mod_small, fe_norm_range. assumption. }
  apply repr64_of_mod in E0, E1, E2, E3, E4, E5, E6, E7, E8.
  split_Forall. unfold u64s; simpl map.
  repeat fwd.
  cnorm64.
  rewrite E0, E1, E2, E3, E4, E5, E6, E7, E8.
  assert (Forall is_u64 [w0; w1; w2; w3; w4; w5; w6; w7; w8]) by prove_Forall.
  unfold fe_storage_rep, fe_rep, fe_at.
  Exists [w0; w1; w2; w3; w4; w5; w6; w7; w8] [a0; a1; a2; a3; a4; a5; a6; a7; a8].
  unfold u64s; simpl map.
  entailer!.
Qed.

Lemma body_fe_from_storage :
  semax_body Vprog Gprog f_secp521r1_fe_impl_from_storage fe_from_storage_spec.
Proof.
  start_function.
  unfold fe_storage_rep. Intros w.
  rename H into Lw, H0 into Uw, H1 into Hw.
  destruct_list9 w.
  rename z into w0, z0 into w1, z1 into w2, z2 into w3, z3 into w4, z4 into w5, z5 into w6,
    z6 into w7, z7 into w8.
  assert (Hlt : storage_val [w0; w1; w2; w3; w4; w5; w6; w7; w8] < p521)
    by (rewrite Hw; apply Z.mod_pos_bound; apply p521_pos).
  destruct (from_storage_limbs w0 w1 w2 w3 w4 w5 w6 w7 w8 Uw Hlt)
    as (r0 & r1 & r2 & r3 & r4 & r5 & r6 & r7 & r8
        & E0 & E1 & E2 & E3 & E4 & E5 & E6 & E7 & E8 & Hn & Hv).
  assert (Hm : fe_mag 1 [r0; r1; r2; r3; r4; r5; r6; r7; r8]) by (apply fe_norm_mag; assumption).
  assert (Hx : feq (feval [r0; r1; r2; r3; r4; r5; r6; r7; r8]) x)
    by (rewrite Hv, Hw; apply feq_mod).
  split_Forall. unfold u64s; simpl map.
  repeat fwd.
  cnorm64.
  rewrite <- E0, <- E1, <- E2, <- E3, <- E4, <- E5, <- E6, <- E7, <- E8.
  assert (Forall is_u64 [w0; w1; w2; w3; w4; w5; w6; w7; w8]) by prove_Forall.
  unfold fe_storage_rep, fe_rep, fe_at.
  Exists [r0; r1; r2; r3; r4; r5; r6; r7; r8] [w0; w1; w2; w3; w4; w5; w6; w7; w8].
  unfold u64s; simpl map.
  entailer!.
Qed.

(** Replaces the value of the 64-bit variable [id], which has no variables, by [v]. *)
Ltac set_temp64 id v :=
  lazymatch goal with
  | |- context [temp id (Vlong ?e)] =>
      replace e with (Int64.repr v) by (symmetry; apply Int64.same_if_eq; vm_compute; reflexivity)
  end.

Lemma body_fe_storage_cmov :
  semax_body Vprog Gprog f_secp521r1_fe_storage_cmov fe_storage_cmov_spec.
Proof.
  start_function.
  unfold fe_storage_rep. Intros wr wa.
  rename H into Lr, H0 into Ur, H1 into Hr, H2 into La, H3 into Ua, H4 into Ha.
  destruct_list9 wr. destruct_list9 wa.
  split_Forall.
  assert (Forall is_u64 [z; z0; z1; z2; z3; z4; z5; z6; z7]) by prove_Forall.
  assert (Forall is_u64 [z8; z9; z10; z11; z12; z13; z14; z15; z16]) by prove_Forall.
  unfold u64s; simpl map.
  forward.
  do_while0.
  destruct flag.
  - forward. set_temp64 _mask0 0.
    forward. set_temp64 _mask1 (-1).
    repeat fwd.
    rewrite !cmov_take.
    unfold fe_storage_rep.
    Exists [z8; z9; z10; z11; z12; z13; z14; z15; z16] [z8; z9; z10; z11; z12; z13; z14; z15; z16].
    unfold u64s; simpl map.
    entailer!.
  - forward. set_temp64 _mask0 (-1).
    forward. set_temp64 _mask1 0.
    repeat fwd.
    rewrite !cmov_keep.
    unfold fe_storage_rep.
    Exists [z; z0; z1; z2; z3; z4; z5; z6; z7] [z8; z9; z10; z11; z12; z13; z14; z15; z16].
    unfold u64s; simpl map.
    entailer!.
Qed.
