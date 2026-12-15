(** secp521r1_keypair_seckey_load (src/modules/secp521r1/main_impl.h) satisfies
    [keypair_seckey_load_spec]: the 66 bytes scalar_to_bytes(d) of a keypair are a secret key for
    which PubKey of the document succeeds, so the result is 1 and the argument check does not
    fail, and the scalar is d. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_scalar fv521.sc_lemmas.
Require Import fv521.mem_bytes fv521.spec_schnorr fv521.sk_keys fv521.sk_mem.
Require fv521.sp_enc.

Definition Gprog : funspecs := [seckey_parse_spec; declassify_spec].

Lemma body_keypair_seckey_load :
  semax_body Vprog Gprog f_secp521r1_keypair_seckey_load keypair_seckey_load_spec.
Proof.
  start_function.
  unfold keypair_at. Intros. rename H into Hd.
  assert_PROP (isptr keypair) as Hp by entailer!.
  (* ret = secp521r1_seckey_parse(sk, &keypair->data[0]) *)
  forward_call (sk, keypair, shs, shk, Schnorr.scalar_to_bytes d, gv).
  { apply sp_enc.scalar_to_bytes_range. }
  rewrite (keypair_seckey_some d Hd), (keypair_seckey_val d Hd).
  forward.
  (* secp256k1_declassify(ctx, &ret, sizeof(ret)) *)
  forward_call (ctx, v_ret, 4, shc).
  (* ARG_CHECK(ret) *)
  match goal with |- semax _ ?Pre _ _ => forward_loop Pre continue: Pre break: Pre end.
  { entailer!. }
  { forward. forward_if.
    - inversion H.
    - forward. entailer!. }
  { forward. entailer!. }
  forward.
  forward.
  unfold keypair_at. entailer!.
Qed.
