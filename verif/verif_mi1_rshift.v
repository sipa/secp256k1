(** secp256k1_i128_rshift (src/int128_struct_impl.h) satisfies its specification. *)
Require Import fv521.base fv521.spec_modinv_inner.
Require Import fv521.i128_lemmas fv521.i128_norm fv521.mi1_lemmas fv521.mi1_norm.

Definition Gprog : funspecs := i128s_specs.

Lemma body_i128_rshift : semax_body Vprog Gprog f_secp256k1_i128_rshift i128_rshift_spec.
Proof.
  start_function.
  rename H into Hn.
  rewrite i128_at_eq. Intros. rename H into Hc.
  pose proof (is_i64_hi64 c Hc) as Hh.
  forward_if.
  - (* n >= 64 *)
    forward. forward.
    { (* the shift count n - 64 is below 64 *)
      entailer!. change (Int.unsigned Int64.iwordsize') with 64. lia. }
    forward. forward.
    normi128.
    entailer!.
    apply i128_at_intro_mod.
    + apply i128_rshift_range; lia.
    + rewrite irshift_ge64_lo by lia. reflexivity.
    + apply irshift_ge64_hi; lia.
  - forward_if.
    + (* 0 < n < 64 *)
      forward. forward. forward.
      { (* the shift counts 64 - n and n are below 64 *)
        entailer!. change (Int.unsigned Int64.iwordsize') with 64. lia. }
      forward. forward.
      normi128.
      entailer!.
      apply i128_at_intro_mod.
      * apply i128_rshift_range; lia.
      * apply irshift_lt64_lo; lia.
      * apply irshift_lt64_hi; lia.
    + (* n = 0 *)
      forward.
      assert (n = 0) by lia. subst n. rewrite irshift_0.
      rewrite i128_at_eq. entailer!.
Qed.
