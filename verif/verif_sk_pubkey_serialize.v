(** secp521r1_ec_pubkey_serialize (src/modules/secp521r1/main_impl.h) satisfies
    [ec_pubkey_serialize_spec]: the output is point_to_bytes(P) for the point P of the public key
    object. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_group fv521.by_spec.
Require Import fv521.mem_bytes fv521.spec_schnorr fv521.sk_keys fv521.sk_mem.

Definition Gprog : funspecs := [memset_spec; pubkey_load_spec; point_serialize_spec].

Lemma body_ec_pubkey_serialize :
  semax_body Vprog Gprog f_secp521r1_ec_pubkey_serialize ec_pubkey_serialize_spec.
Proof.
  start_function.
  assert_PROP (isptr out) as Hpo by entailer!.
  assert_PROP (isptr pubkey) as Hpp by entailer!.
  (* ARG_CHECK(output66 != NULL) *)
  match goal with |- semax _ ?Pre _ _ => forward_loop Pre continue: Pre break: Pre end.
  { entailer!. }
  { forward_if.
    - sk_dead.
    - forward. entailer!. }
  { forward. entailer!. }
  (* memset(output66, 0, 66) *)
  rewrite (uchars_memory_block sho 66 out) by lia.
  forward_call (out, sho, 0, 66).
  (* ARG_CHECK(pubkey != NULL) *)
  match goal with |- semax _ ?Pre _ _ => forward_loop Pre continue: Pre break: Pre end.
  { entailer!. }
  { forward_if.
    - sk_dead.
    - forward. entailer!. }
  { forward. entailer!. }
  (* if (!secp521r1_pubkey_load(ctx, &pk, pubkey->data)) return 0 *)
  forward_call (ctx, v_pk, pubkey, shc, Tsh, shp, P).
  Intros xy. destruct xy as [x y]. cbn [fst snd] in *. rename H into HP.
  forward_if.
  { sk_dead. }
  (* secp521r1_point_serialize(output66, &pk) *)
  sep_apply (bytes_at_data_at_ sho (Zrepeat 0 66) out).
  rewrite Zlength_Zrepeat by lia.
  forward_call (out, v_pk, sho, Tsh, 1, 1, x, y).
  forward.
  rewrite (ge_pt_point_to_bytes P x y HP).
  sep_apply (ge_rep_m_forget Tsh 1 true 1 true x y false v_pk).
  entailer!.
Qed.
