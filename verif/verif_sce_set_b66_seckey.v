(** secp521r1_scalar_set_b66_seckey (src/secp521r1/scalar_impl.h) satisfies
    [scalar_set_b66_seckey_spec], given the specifications of secp521r1_scalar_set_b66,
    secp521r1_scalar_verify and secp521r1_scalar_is_zero. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_int128 fv521.spec_scalar
  fv521.sc_lemmas fv521.conv_base fv521.conv_b66_lemmas fv521.sce_b66.

Definition Gprog : funspecs := scalar_specs.

Lemma body_scalar_set_b66_seckey : semax_body Vprog Gprog f_secp521r1_scalar_set_b66_seckey scalar_set_b66_seckey_spec.
Proof.
  start_function.
  rename H into Lbs, H0 into Hbs.
  forward_call (r, b66, v_overflow, shr, shb, Tsh, bs, true, gv).
  forward_call r.
  forward_call (r, shr, be_val bs mod n521).
  forward.                                 (* overflow *)
  forward.                                 (* return (!overflow) & (!is_zero) *)
  pose proof (be_val_66_range bs Lbs Hbs) as Hv.
  entailer!.
  rewrite seckey_flag by lia.
  destruct (n521 <=? be_val bs); destruct (be_val bs mod n521 =? 0); reflexivity.
Qed.
