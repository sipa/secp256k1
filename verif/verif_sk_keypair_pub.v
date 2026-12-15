(** secp521r1_keypair_pub (src/modules/secp521r1/main_impl.h) satisfies [keypair_pub_spec]:
    the public key object for d G. The call of secp521r1_keypair_load is with sk = NULL, for
    which [keypair_load_spec] needs no global variable. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_group fv521.by_spec.
Require Import fv521.mem_bytes fv521.spec_schnorr fv521.sk_keys fv521.sk_mem.

Definition Gprog : funspecs := [memset_spec; keypair_load_spec; pubkey_save_spec].

Lemma body_keypair_pub : semax_body Vprog Gprog f_secp521r1_keypair_pub keypair_pub_spec.
Proof.
  start_function.
  assert_PROP (isptr pubkey) as Hpp by entailer!.
  assert_PROP (isptr keypair) as Hpk by entailer!.
  (* ARG_CHECK(pubkey != NULL) *)
  match goal with |- semax _ ?Pre _ _ => forward_loop Pre continue: Pre break: Pre end.
  { entailer!. }
  { forward_if.
    - sk_dead.
    - forward. entailer!. }
  { forward. entailer!. }
  (* memset(pubkey, 0, sizeof( *pubkey)) *)
  sep_apply (pubkey_data_at__memory_block shp pubkey).
  forward_call (pubkey, shp, 0, 144).
  (* ARG_CHECK(keypair != NULL) *)
  match goal with |- semax _ ?Pre _ _ => forward_loop Pre continue: Pre break: Pre end.
  { entailer!. }
  { forward_if.
    - sk_dead.
    - forward. entailer!. }
  { forward. entailer!. }
  (* if (!secp521r1_keypair_load(ctx, NULL, &pk, keypair)) return 0 *)
  forward_call (ctx, nullval, v_pk, keypair, shc, Tsh, Tsh, shk, d, false, no_globals).
  { cancel. }
  Intros xy. destruct xy as [x y]. cbn [fst snd] in *. rename H into HP.
  forward_if.
  { sk_dead. }
  (* secp521r1_pubkey_save(pubkey->data, &pk) *)
  sep_apply (bytes_at_memory_block shp (Zrepeat 0 144) pubkey).
  rewrite Zlength_Zrepeat by lia.
  forward_call (pubkey, v_pk, shp, Tsh, 1, true, 1, true, x, y, false).
  forward.
  sep_apply (pubkey_at_intro shp (pt_mul d G521) x y pubkey HP (pt_mul_G521_on_curve d)).
  sep_apply (ge_rep_m_forget Tsh 1 true 1 true x y false v_pk).
  entailer!.
Qed.
