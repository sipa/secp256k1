(** secp256k1_mul128 (src/int128_struct_impl.h, the definition that emulates the 64x64->128
    multiplication with 32x32->64 multiplications) satisfies its specification. *)
Require Import fv521.base fv521.spec_modinv_inner.
Require Import fv521.i128_lemmas fv521.i128_norm fv521.mi1_lemmas fv521.mi1_norm.

Definition Gprog : funspecs := i128s_specs.

(* The symbolic execution does not compute with the arithmetic shifts. *)
Local Opaque Int64.shr Int64.shr'.

Lemma body_mul128 : semax_body Vprog Gprog f_secp256k1_mul128 mul128_spec.
Proof.
  start_function.
  rename H into Ha, H0 into Hb.
  destruct (mul128_correct a b Ha Hb)
    as (Hah & Hbh & Hll & Hlh & Hhl & Hhh & Hmid & Hs1 & Hs2 & Ehi & Elo).
  forward. normp. name_temp _ll ll.
  forward; [tc_i64 |]. normp. name_temp _lh lh.
  forward; [tc_i64 |]. normp. name_temp _hl hl.
  forward; [tc_i64 |]. normp. name_temp _hh hh.
  forward. normp. name_temp _mid34 mid34.
  forward; [tc_i64 |]. normp. rewrite Ehi.
  forward. normp.
  apply prop_right.
  apply (f_equal Vlong), repr64_eq_mod. exact Elo.
Qed.
