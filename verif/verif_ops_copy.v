(** secp521r1_fe_copy satisfies its specification. *)
Require Import fv521.base fv521.spec_fe fv521.ops_base.

Lemma body_fe_copy : semax_body Vprog fe_specs f_secp521r1_fe_copy fe_copy_spec.
Proof.
  start_function.
  unfold fe_rep, fe_at. Intros l.
  rename H into Halias, H0 into Hl, H1 into Hln, H2 into Hlv.
  pose proof (fe_mag_is_u64 _ _ Hl) as Ul.
  pose proof Hl as Hl'. destruct_fe_mag Hl'.
  split_Forall. unfold u64s; simpl map.
  destruct alias.
  - rewrite (Halias eq_refl) in *.
    repeat fwdu.
    unfold fe_rep, fe_at.
    Exists [a0; a1; a2; a3; a4; a5; a6; a7; a8].
    unfold u64s; simpl map.
    entailer!.
  - rewrite fe_uninit_eq.
    repeat fwdu.
    unfold fe_rep, fe_at.
    Exists [a0; a1; a2; a3; a4; a5; a6; a7; a8] [a0; a1; a2; a3; a4; a5; a6; a7; a8].
    unfold u64s; simpl map.
    entailer!.
Qed.
