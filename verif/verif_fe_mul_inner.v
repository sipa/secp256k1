(** secp521r1_fe_mul_inner satisfies its specification. *)
Require Import fv521.base fv521.spec_int128 fv521.spec_fe_inner.
Require Import fv521.generated.mul_model fv521.mul_proof.

Definition Gprog : funspecs := int128_specs ++ fe_inner_specs.

Lemma body_fe_mul_inner :
  semax_body Vprog Gprog f_secp521r1_fe_mul_inner fe_mul_inner_spec.
Proof.
  start_function.
  rename H into Hla, H0 into Hlb, H1 into Halias.
  pose proof (fe_mag_is_u64 _ _ Hla) as Ua. pose proof (fe_mag_is_u64 _ _ Hlb) as Ub.
  destruct_fe_mag Hla. destruct_fe_mag Hlb.
  split_Forall.
  unfold limb_bound, limb8_bound in *.
  destruct (mul_model_correct a0 a1 a2 a3 a4 a5 a6 a7 a8 a9 a10 a11 a12 a13 a14 a15 a16 a17
              ltac:(lia) ltac:(lia) ltac:(lia) ltac:(lia) ltac:(lia) ltac:(lia) ltac:(lia)
              ltac:(lia) ltac:(lia) ltac:(lia) ltac:(lia) ltac:(lia) ltac:(lia) ltac:(lia)
              ltac:(lia) ltac:(lia) ltac:(lia) ltac:(lia))
    as (r0 & r1 & r2 & r3 & r4 & r5 & r6 & r7 & r8 & Hmodel & Hr0 & Hr1 & Hr2 & Hr3 & Hr4 & Hr5
        & Hr6 & Hr7 & Hr8 & Hval).
  assert (Hmag : fe_mag 1 [r0; r1; r2; r3; r4; r5; r6; r7; r8]).
  { split; [lia|]. exists r0, r1, r2, r3, r4, r5, r6, r7, r8. split; [reflexivity|].
    unfold limb_bound, limb8_bound. lia. }
  (* The limbs of the result, as the symbolic execution will leave them. *)
  unfold mul_model, M57, M58 in Hmodel; cbv zeta in Hmodel.
  injection Hmodel as E0 E1 E2 E3 E4 E5 E6 E7 E8.
  unfold u64s; simpl map.
  destruct alias; [rewrite (Halias eq_refl) in * |]; clear Halias.
  - repeat step128. fwd_last.
    rewrite E0, E1, E2, E3, E4, E5, E6, E7, E8.
    Exists [r0; r1; r2; r3; r4; r5; r6; r7; r8].
    unfold u64s; simpl map.
    entailer!.
    apply u128_at_data_at_.
  - repeat step128. fwd_last.
    rewrite E0, E1, E2, E3, E4, E5, E6, E7, E8.
    Exists [r0; r1; r2; r3; r4; r5; r6; r7; r8].
    unfold u64s; simpl map.
    entailer!.
    apply u128_at_data_at_.
Qed.
