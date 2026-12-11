(** secp256k1_i128_accum_mul (src/int128_struct_impl.h) satisfies its specification. *)
Require Import fv521.base fv521.spec_modinv_inner.
Require Import fv521.i128_lemmas fv521.i128_norm fv521.mi1_lemmas fv521.mi1_norm.

Definition Gprog : funspecs := i128s_specs.

Lemma body_i128_accum_mul :
  semax_body Vprog Gprog f_secp256k1_i128_accum_mul i128_accum_mul_spec.
Proof.
  start_function.
  rename H into Ha, H0 into Hb, H1 into Hr.
  rewrite i128_at_eq. Intros. rename H into Hc.
  (* with this range, [forward] proves that the signed hi + (r->lo < lo) does not overflow *)
  pose proof (mul_i64_hi_range a b Ha Hb) as Hh.
  forward_call (a, b, v_hi, Tsh).
  (* the two halves of the product *)
  change (a * b / 2^64) with (hi64 (a * b)).
  rewrite <- (repr64_mod (a * b)). change ((a * b) mod 2^64) with (lo64 (a * b)).
  do 8 fwd128.
  entailer!.
  apply i128_at_intro_mod2; [assumption | apply iaccum_lo | apply iaccum_hi].
Qed.
