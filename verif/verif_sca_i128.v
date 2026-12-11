(** secp256k1_u128_from_u64 and secp256k1_u128_hi_u64 satisfy their specifications. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_scalar.

Definition Gprog : funspecs := sc_helper_specs.

Lemma body_u128_from_u64 : semax_body Vprog Gprog f_secp256k1_u128_from_u64 u128_from_u64_spec.
Proof.
  start_function.
  rename H into Ha. unfold is_u64 in Ha.
  forward. forward.
  unfold u128_at.
  rewrite Z.mod_small, Z.div_small by assumption.
  entailer!.
Qed.

Lemma body_u128_hi_u64 : semax_body Vprog Gprog f_secp256k1_u128_hi_u64 u128_hi_u64_spec.
Proof.
  start_function.
  unfold u128_at. Intros. rename H into Hc.
  forward. forward.
  unfold u128_at. entailer!.
Qed.
