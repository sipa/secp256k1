(** secp521r1_ec_pubkey_create_helper (src/modules/secp521r1/main_impl.h) satisfies
    [ec_pubkey_create_helper_spec]: the scalar scalar_from_bytes_nonzero_checked(sk) and its
    point for a secret key for which PubKey of the document succeeds, and the scalar 1 and the
    point G for any other. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_group fv521.spec_scalar.
Require Import fv521.sc_lemmas fv521.mem_bytes fv521.spec_ecmult_gen fv521.spec_schnorr.
Require Import fv521.sk_keys fv521.sk_mem.

Definition Gprog : funspecs :=
  [seckey_parse_spec; scalar_cmov_spec; ecmult_gen_ge_spec].

Lemma body_ec_pubkey_create_helper :
  semax_body Vprog Gprog f_secp521r1_ec_pubkey_create_helper ec_pubkey_create_helper_spec.
Proof.
  start_function.
  rename H into Hl, H0 into Hb.
  unfold schnorr_consts. Intros.
  (* ret = secp521r1_seckey_parse(seckey_scalar, seckey66) *)
  forward_call (sc, seckey, shs, shk, sk, gv).
  (* secp521r1_scalar_cmov(seckey_scalar, &secp521r1_scalar_one, !ret) *)
  unfold sc_one_at, scalar_rep. Intros.
  forward_call (sc, gv _secp521r1_scalar_one, shs, Ers, sc_limbs (seckey_val sk mod n521),
                sc_limbs 1, negb (is_some (Schnorr.PubKey sk))).
  { entailer!. destruct (is_some _); reflexivity. }
  { repeat split; auto using sc_limbs_Zlength, sc_limbs_is_u64. }
  sep_apply (sc_at_cmov_rep shs (negb (is_some (Schnorr.PubKey sk))) 1
               (seckey_val sk mod n521) sc).
  rewrite (seckey_cmov_eq sk Hl Hb).
  (* secp521r1_ecmult_gen_ge(ecmult_gen_ctx, p, seckey_scalar) *)
  forward_call (egctx, p, sc, shc, shp, shs,
                if is_some (Schnorr.PubKey sk) then seckey_d sk else 1, gv).
  { unfold ecmult_gen_consts. cancel. }
  Intros xy. destruct xy as [x y]. cbn [fst snd] in *.
  rewrite (seckey_cmov_nonzero sk Hl Hb) in *.
  forward.
  Exists x y.
  unfold schnorr_consts, ecmult_gen_consts, sc_one_at, scalar_rep.
  entailer!.
Qed.
