(** secp256k1_i128_to_u64 and secp256k1_i128_to_i64 (src/int128_struct_impl.h) satisfy their
    specifications. *)
Require Import fv521.base fv521.spec_modinv_inner.

Definition Gprog : funspecs := i128s_specs.

Lemma body_i128_to_u64 : semax_body Vprog Gprog f_secp256k1_i128_to_u64 i128_to_u64_spec.
Proof.
  start_function.
  unfold i128_at. Intros.
  forward. forward.
  unfold i128_at. entailer!.
Qed.

Lemma body_i128_to_i64 : semax_body Vprog Gprog f_secp256k1_i128_to_i64 i128_to_i64_spec.
Proof.
  start_function.
  forward_call (a, sh, c).
  forward.
  rewrite repr64_mod. entailer!.
Qed.
