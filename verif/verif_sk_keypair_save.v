(** secp521r1_keypair_save (src/modules/secp521r1/main_impl.h) satisfies [keypair_save_spec]:
    the 66 bytes scalar_to_bytes(d) of the scalar, and then the stored form of the group
    element. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_group fv521.spec_scalar.
Require Import fv521.by_spec fv521.mem_bytes fv521.spec_schnorr fv521.sk_keys fv521.sk_mem.

Definition Gprog : funspecs := [seckey_serialize_spec; pubkey_save_spec].

Lemma body_keypair_save :
  semax_body Vprog Gprog f_secp521r1_keypair_save keypair_save_spec.
Proof.
  start_function.
  rename H into Hmx, H0 into Hmy.
  assert_PROP (isptr keypair) as Hp by entailer!.
  change 210 with (66 + 144).
  rewrite (memory_block_split_at shk 66 144 keypair) by lia.
  rewrite <- (uchars_memory_block shk 66 keypair) by lia.
  (* secp521r1_seckey_serialize(&keypair->data[0], sk) *)
  forward_call (keypair, sk, shk, shs, d).
  { cancel. }
  (* secp521r1_pubkey_save(&keypair->data[66], pk) *)
  forward_call (offset_val 66 keypair, pk, shk, shg, mx, nx, my, ny, x, y, inf).
  entailer!.
Qed.
