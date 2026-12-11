(** The functions of int128_struct_impl.h on the emulated unsigned 128-bit integer satisfy the
    specifications of spec_int128.v, which the proofs of the field code assume. *)
Require Import fv521.base fv521.spec_int128.
Require Import fv521.i128_lemmas fv521.i128_norm fv521.i128_spec.

Definition Gprog : funspecs := [umul128_spec] ++ int128_specs.

Lemma body_umul128 : semax_body Vprog Gprog f_secp256k1_umul128 umul128_spec.
Proof.
  start_function.
  rename H into Ha, H0 into Hb.
  destruct (umul128_correct a b Ha Hb) as [Ehi Elo].
  unfold umul128_hi, umul128_lo in Ehi, Elo. cbv zeta in Ehi, Elo.
  do 7 fwd128.
  rewrite Ehi, Elo. entailer!.
Qed.

Lemma body_u128_mul : semax_body Vprog Gprog f_secp256k1_u128_mul u128_mul_spec.
Proof.
  start_function.
  rename H into Ha, H0 into Hb.
  pose proof (u128_mul_range a b Ha Hb) as Hab.
  assert_PROP (field_compatible t_u128 [] r) as FC by entailer!.
  (* &r->hi points to a uint64_t *)
  rewrite u128_uninit_fields. Intros.
  forward_call (a, b, field_address t_u128 [StructField _hi] r, sh).
  change ((a * b) mod 2^64) with (lo64 (u128_mul a b)).
  change (a * b / 2^64) with (hi64 (u128_mul a b)).
  forward.
  entailer!.
  apply u128_at_fields_intro; [assumption | apply lo64_eq | apply hi64_eq].
Qed.

Lemma body_u128_accum_mul :
  semax_body Vprog Gprog f_secp256k1_u128_accum_mul u128_accum_mul_spec.
Proof.
  start_function.
  rename H into Ha, H0 into Hb.
  rewrite u128_at_eq. Intros. rename H into Hc.
  pose proof (u128_mul_range a b Ha Hb) as Hab. rewrite u128_mul_eq in Hab.
  forward_call (a, b, v_hi, Tsh).
  change ((a * b) mod 2^64) with (lo64 (a * b)).
  change (a * b / 2^64) with (hi64 (a * b)).
  do 6 fwd128.
  entailer!.
  apply u128_at_intro.
  - apply u128_accum_mul_range.
  - apply accum_mul_lo.
  - apply accum_mul_hi; assumption.
Qed.

Lemma body_u128_accum_u64 :
  semax_body Vprog Gprog f_secp256k1_u128_accum_u64 u128_accum_u64_spec.
Proof.
  start_function.
  rename H into Ha.
  rewrite u128_at_eq. Intros. rename H into Hc.
  do 5 fwd128.
  entailer!.
  apply u128_at_intro.
  - apply u128_accum_u64_range.
  - apply accum_u64_lo. assumption.
  - apply accum_u64_hi; assumption.
Qed.

Lemma body_u128_rshift : semax_body Vprog Gprog f_secp256k1_u128_rshift u128_rshift_spec.
Proof.
  start_function.
  rename H into Hn.
  rewrite u128_at_eq. Intros. rename H into Hc.
  forward_if.
  - (* n >= 64 *)
    forward. forward.
    { (* the shift count n - 64 is below 64 *)
      entailer!. change (Int.unsigned Int64.iwordsize') with 64. lia. }
    fwd128.
    entailer!.
    apply u128_at_intro.
    + apply u128_rshift_range; lia.
    + apply rshift_ge64_lo; lia.
    + apply rshift_ge64_hi; lia.
  - forward_if.
    + (* 0 < n < 64 *)
      forward. forward. forward.
      { (* the shift counts 64 - n and n are below 64 *)
        entailer!. change (Int.unsigned Int64.iwordsize') with 64. lia. }
      forward. fwd128.
      entailer!.
      apply u128_at_intro_mod.
      * apply u128_rshift_range; lia.
      * apply rshift_lt64_lo; lia.
      * apply rshift_lt64_hi; lia.
    + (* n = 0 *)
      forward.
      assert (n = 0) by lia. subst n. rewrite rshift_0.
      entailer!.
      apply u128_at_intro; [assumption | apply lo64_eq | apply hi64_eq].
Qed.

Lemma body_u128_to_u64 : semax_body Vprog Gprog f_secp256k1_u128_to_u64 u128_to_u64_spec.
Proof.
  start_function.
  rewrite u128_at_eq. Intros. rename H into Hc.
  forward. forward.
  apply u128_at_intro; [assumption | apply lo64_eq | apply hi64_eq].
Qed.
