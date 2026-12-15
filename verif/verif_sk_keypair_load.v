(** secp521r1_keypair_load (src/modules/secp521r1/main_impl.h) satisfies [keypair_load_spec]:
    the public key and the secret key of a keypair are valid, so both loads succeed and the
    branch that would replace them by the generator and 1 is not taken. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_group fv521.spec_scalar.
Require Import fv521.sc_lemmas fv521.by_spec fv521.mem_bytes fv521.spec_schnorr.
Require Import fv521.sk_keys fv521.sk_mem.

Definition Gprog : funspecs :=
  [declassify_spec; pubkey_load_spec; keypair_seckey_load_spec].

(** The precondition of [keypair_load_spec] names the global variables only if sk is not
    NULL: the two cases are told apart before the precondition is read. *)
Lemma body_keypair_load :
  semax_body Vprog Gprog f_secp521r1_keypair_load keypair_load_spec.
Proof.
  start_function1.
  destruct has_sk.
  - (* sk is not NULL *)
    change (if true then [gv] else @nil globals) with [gv].
    start_function2. start_function3.
    Intros.
    assert_PROP (0 < d < n521) as Hd by (sep_apply keypair_at_range; entailer!).
    assert_PROP (isptr keypair) as Hp by entailer!.
    assert_PROP (isptr sk) as Hps by entailer!.
    (* pubkey = &keypair->data[66] *)
    forward.
    rewrite (keypair_data_66 keypair Hp).
    (* secp256k1_declassify(ctx, pubkey, 144) *)
    forward_call (ctx, offset_val 66 keypair, 144, shc).
    (* ret = secp521r1_pubkey_load(ctx, pk, pubkey) *)
    unfold keypair_at. Intros.
    forward_call (ctx, pk, offset_val 66 keypair, shc, shg, shk, pt_mul d G521).
    Intros xy. destruct xy as [x y]. cbn [fst snd] in *.
    (* if (sk != NULL) ret = ret && secp521r1_keypair_seckey_load(ctx, sk, keypair) *)
    forward_if
      (PROP ( )
       LOCAL (temp _ret (Vint (Int.repr 1)); temp _pubkey (offset_val 66 keypair); gvars gv;
              temp _ctx ctx; temp _sk sk; temp _pk pk; temp _keypair keypair)
       SEP (ctx_base_at shc ctx; ge_rep_m shg 1 true 1 true x y false pk; scalar_rep shs d sk;
            keypair_at shk d keypair; sc_order_at gv; sc_order_c_at gv)).
    + forward_if
        (PROP ( )
         LOCAL (temp _t'2 (Vint (Int.repr 1)); temp _ret (Vint (Int.repr 1));
                temp _pubkey (offset_val 66 keypair); gvars gv;
                temp _ctx ctx; temp _sk sk; temp _pk pk; temp _keypair keypair)
         SEP (ctx_base_at shc ctx; ge_rep_m shg 1 true 1 true x y false pk; scalar_rep shs d sk;
              keypair_at shk d keypair; sc_order_at gv; sc_order_c_at gv)).
      * forward_call (ctx, sk, keypair, shc, shs, shk, d, gv).
        { unfold keypair_at. entailer!. }
        forward. entailer!.
      * sk_dead.
      * forward. entailer!.
    + sk_dead.
    + (* if (!ret) *)
      match goal with |- semax _ ?Pre _ _ => forward_if Pre end.
      { sk_dead. }
      { forward. entailer!. }
      forward. Exists x y. entailer!.
  - (* sk is NULL *)
    change (if false then [gv] else @nil globals) with (@nil globals).
    start_function2. start_function3.
    rename H into Hsk. specialize (Hsk eq_refl). subst sk.
    assert_PROP (0 < d < n521) as Hd by (sep_apply keypair_at_range; entailer!).
    assert_PROP (isptr keypair) as Hp by entailer!.
    (* pubkey = &keypair->data[66] *)
    forward.
    rewrite (keypair_data_66 keypair Hp).
    (* secp256k1_declassify(ctx, pubkey, 144) *)
    forward_call (ctx, offset_val 66 keypair, 144, shc).
    (* ret = secp521r1_pubkey_load(ctx, pk, pubkey) *)
    unfold keypair_at. Intros.
    forward_call (ctx, pk, offset_val 66 keypair, shc, shg, shk, pt_mul d G521).
    Intros xy. destruct xy as [x y]. cbn [fst snd] in *.
    (* if (sk != NULL): it is NULL *)
    match goal with |- semax _ ?Pre _ _ => forward_if Pre end.
    + sk_dead.
    + forward. entailer!.
    + (* if (!ret) *)
      match goal with |- semax _ ?Pre _ _ => forward_if Pre end.
      { sk_dead. }
      { forward. entailer!. }
      forward. Exists x y. unfold keypair_at. entailer!.
Qed.
