(** secp256k1_i128_mul (src/int128_struct_impl.h) satisfies its specification. *)
Require Import fv521.base fv521.spec_modinv_inner.
Require Import fv521.i128_lemmas fv521.i128_norm fv521.mi1_lemmas fv521.mi1_norm.

Definition Gprog : funspecs := i128s_specs.

Lemma body_i128_mul : semax_body Vprog Gprog f_secp256k1_i128_mul i128_mul_spec.
Proof.
  start_function.
  rename H into Ha, H0 into Hb.
  pose proof (mul_i64_range a b Ha Hb) as Hab.
  forward_call (a, b, v_hi, Tsh).
  change (a * b / 2^64) with (hi64 (a * b)).
  forward. forward. forward.
  entailer!.
  apply i128_at_intro_mod; [lia | reflexivity | apply hi64_eq].
Qed.
