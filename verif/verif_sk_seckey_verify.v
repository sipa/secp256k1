(** secp521r1_ec_seckey_verify (src/modules/secp521r1/main_impl.h) satisfies
    [ec_seckey_verify_spec]: the result is whether PubKey of the document succeeds, which is
    the result of secp521r1_seckey_parse. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_scalar fv521.sc_lemmas.
Require Import fv521.mem_bytes fv521.spec_schnorr fv521.sk_keys fv521.sk_mem.

Definition Gprog : funspecs := [seckey_parse_spec; scalar_clear_spec].

Lemma body_ec_seckey_verify :
  semax_body Vprog Gprog f_secp521r1_ec_seckey_verify ec_seckey_verify_spec.
Proof.
  start_function.
  rename H into Hl, H0 into Hb.
  assert_PROP (isptr seckey) as Hp by entailer!.
  (* ARG_CHECK(seckey66 != NULL) *)
  match goal with |- semax _ ?Pre _ _ => forward_loop Pre continue: Pre break: Pre end.
  { entailer!. }
  { forward_if.
    - sk_dead.
    - forward. entailer!. }
  { forward. entailer!. }
  (* ret = secp521r1_seckey_parse(&sec, seckey66) *)
  forward_call (v_sec, seckey, Tsh, shk, sk, gv).
  (* secp521r1_scalar_clear(&sec) *)
  sep_apply (scalar_rep_data_at_ Tsh (seckey_val sk mod n521) v_sec).
  forward_call (v_sec, Tsh).
  forward.
  entailer!.
Qed.
