(** secp521r1_keypair_create (src/modules/secp521r1/main_impl.h) satisfies
    [keypair_create_spec]: the keypair of a secret key for which PubKey of the document
    succeeds, and the zero keypair for any other. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.fe_lemmas fv521.spec_group.
Require Import fv521.spec_scalar fv521.sc_lemmas fv521.by_spec fv521.mem_bytes.
Require Import fv521.spec_ecmult_gen fv521.spec_schnorr fv521.sk_keys fv521.sk_mem.
Require fv521.sp_enc.

Definition Gprog : funspecs :=
  [memset_spec; ecmult_gen_context_is_built_spec; ec_pubkey_create_helper_spec;
   fe_set_int_spec; fe_cmov_spec; keypair_save_spec; memczero_spec; scalar_clear_spec].

Lemma body_keypair_create :
  semax_body Vprog Gprog f_secp521r1_keypair_create keypair_create_spec.
Proof.
  start_function.
  rename H into Hl, H0 into Hb.
  assert_PROP (isptr keypair) as Hpk by entailer!.
  assert_PROP (isptr seckey) as Hps by entailer!.
  (* ret = 0 *)
  forward.
  (* ARG_CHECK(keypair != NULL) *)
  match goal with |- semax _ ?Pre _ _ => forward_loop Pre continue: Pre break: Pre end.
  { entailer!. }
  { forward_if.
    - sk_dead.
    - forward. entailer!. }
  { forward. entailer!. }
  (* memset(keypair, 0, sizeof( *keypair)) *)
  sep_apply (keypair_data_at__memory_block shk keypair).
  forward_call (keypair, shk, 0, 210).
  (* ARG_CHECK(secp521r1_ecmult_gen_context_is_built(&ctx->secp521r1_ecmult_gen_ctx)) *)
  unfold ctx_at, ctx_base_at. Intros dc. rename H into FCctx.
  match goal with |- semax _ ?Pre _ _ => forward_loop Pre continue: Pre break: Pre end.
  { entailer!. }
  { forward_call (field_address t_ctx [StructField _secp521r1_ecmult_gen_ctx] ctx, shc).
    forward_if.
    - sk_dead.
    - forward. entailer!. }
  { forward. entailer!. }
  (* ARG_CHECK(seckey66 != NULL) *)
  match goal with |- semax _ ?Pre _ _ => forward_loop Pre continue: Pre break: Pre end.
  { entailer!. }
  { forward_if.
    - sk_dead.
    - forward. entailer!. }
  { forward. entailer!. }
  (* ret = secp521r1_ec_pubkey_create_helper(&ctx->secp521r1_ecmult_gen_ctx, &sk, &pk,
                                             seckey66) *)
  forward_call (field_address t_ctx [StructField _secp521r1_ecmult_gen_ctx] ctx, v_sk, v_pk,
                seckey, shc, Tsh, Tsh, shs, sk, gv).
  Intros xy. destruct xy as [x y]. cbn [fst snd] in *.
  rename H into HP.
  (* secp521r1_fe_set_int(&zero, 0) *)
  forward_call (v_zero, Tsh, 0).
  (* secp521r1_fe_cmov(&pk.x, &zero, !ret); secp521r1_fe_cmov(&pk.y, &zero, !ret) *)
  change (if 0 =? 0 then 0 else 1) with 0.
  unfold ge_rep_m. Intros.
  assert_PROP (isptr v_pk) as Hppk by entailer!.
  assert_PROP (isptr v_zero) as Hpz by entailer!.
  forward_call (offset_val 0 v_pk, v_zero, Tsh, Tsh, 1, false, x, 0, true, 0,
                negb (is_some (Schnorr.PubKey sk))).
  { apply prop_right. destruct v_pk; try contradiction. destruct v_zero; try contradiction.
    destruct (is_some _); reflexivity. }
  forward_call (offset_val 72 v_pk, v_zero, Tsh, Tsh, 1, false, y, 0, true, 0,
                negb (is_some (Schnorr.PubKey sk))).
  { apply prop_right. destruct v_pk; try contradiction. destruct v_zero; try contradiction.
    destruct (is_some _); reflexivity. }
  (* secp521r1_keypair_save(keypair, &sk, &pk) *)
  sep_apply (bytes_at_memory_block shk (Zrepeat 0 210) keypair).
  rewrite Zlength_Zrepeat by lia.
  forward_call (keypair, v_sk, v_pk, shk, Tsh, Tsh,
                if is_some (Schnorr.PubKey sk) then seckey_d sk else 1,
                Z.max 1 0, andb false true, Z.max 1 0, andb false true,
                if negb (is_some (Schnorr.PubKey sk)) then 0 else x,
                if negb (is_some (Schnorr.PubKey sk)) then 0 else y, false).
  { unfold ge_rep_m. cancel. }
  (* secp256k1_memczero(&keypair->data[0], 66, !ret) *)
  forward_call (keypair, shk, 66,
                Schnorr.scalar_to_bytes (if is_some (Schnorr.PubKey sk) then seckey_d sk else 1),
                negb (is_some (Schnorr.PubKey sk))).
  { entailer!. destruct keypair; try contradiction.
    destruct (is_some _); reflexivity. }
  { apply sp_enc.scalar_to_bytes_range. }
  (* secp521r1_scalar_clear(&sk) *)
  sep_apply (scalar_rep_data_at_ Tsh).
  forward_call (v_sk, Tsh).
  forward.
  sep_apply (ge_rep_m_forget Tsh). sep_apply (fe_rep_forget Tsh).
  unfold ctx_at, ctx_base_at. Exists dc.
  destruct (is_some (Schnorr.PubKey sk)) eqn:Hval; cbn [negb].
  - (* PubKey succeeds *)
    pose proof (seckey_d_range sk Hl Hb Hval) as Hd.
    unfold keypair_at.
    sep_apply (pubkey_at_intro shk (pt_mul (seckey_d sk) G521) x y (offset_val 66 keypair)
                 HP (pt_mul_G521_on_curve (seckey_d sk))).
    entailer!.
  - (* PubKey fails *)
    unfold keypair_zero. entailer!.
Qed.
