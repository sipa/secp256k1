(** secp521r1_fe_negate_unchecked satisfies its specification. *)
Require Import fv521.base fv521.spec_fe fv521.ops_lemmas fv521.ops_base.

Lemma body_fe_negate :
  semax_body Vprog fe_specs f_secp521r1_fe_impl_negate_unchecked fe_negate_spec.
Proof.
  start_function.
  unfold fe_rep, fe_at. Intros la.
  rename H1 into Halias, H2 into Ha, H3 into Han, H4 into Hav.
  pose proof (fe_mag_is_u64 _ _ Ha) as Ua.
  destruct (fe_negate_limbs ma m la Ha ltac:(lia) ltac:(lia))
    as (a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & -> & Hmag & Hval).
  set (c := u64_mul 288230376151711743 (m + 1)) in *.
  set (c8 := u64_mul 144115188075855871 (m + 1)) in *.
  assert (Hv : feq (feval [u64_sub c a0; u64_sub c a1; u64_sub c a2; u64_sub c a3;
                           u64_sub c a4; u64_sub c a5; u64_sub c a6; u64_sub c a7;
                           u64_sub c8 a8]) (- x))
    by (rewrite Hval, Hav; reflexivity).
  split_Forall. unfold u64s; simpl map.
  forward. rewrite add_repr. norm64. fold c.
  forward. rewrite add_repr. norm64. fold c8.
  destruct alias.
  - rewrite (Halias eq_refl) in *.
    repeat fwdu.
    unfold fe_rep, fe_at.
    Exists [u64_sub c a0; u64_sub c a1; u64_sub c a2; u64_sub c a3; u64_sub c a4;
            u64_sub c a5; u64_sub c a6; u64_sub c a7; u64_sub c8 a8].
    unfold u64s; simpl map.
    entailer!.
  - rewrite fe_uninit_eq.
    repeat fwdu.
    unfold fe_rep, fe_at.
    Exists [u64_sub c a0; u64_sub c a1; u64_sub c a2; u64_sub c a3; u64_sub c a4;
            u64_sub c a5; u64_sub c a6; u64_sub c a7; u64_sub c8 a8]
           [a0; a1; a2; a3; a4; a5; a6; a7; a8].
    unfold u64s; simpl map.
    entailer!.
Qed.
