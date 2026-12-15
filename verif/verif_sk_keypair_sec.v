(** secp521r1_keypair_sec (src/modules/secp521r1/main_impl.h) satisfies [keypair_sec_spec]:
    the output is the first 66 bytes of the keypair, scalar_to_bytes(d). *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.by_memvals fv521.mem_bytes.
Require Import fv521.spec_schnorr fv521.sk_keys fv521.sk_mem.
Require fv521.sp_enc.

Definition Gprog : funspecs := [memcpy_memvals_spec; memset_spec].

Lemma body_keypair_sec : semax_body Vprog Gprog f_secp521r1_keypair_sec keypair_sec_spec.
Proof.
  start_function.
  unfold keypair_at. Intros. rename H into Hd.
  pose proof (sp_enc.Zlength_scalar_to_bytes d) as Hl.
  assert (Hb : is_bytes (Schnorr.scalar_to_bytes d)) by apply sp_enc.scalar_to_bytes_range.
  assert_PROP (isptr out) as Hpo by entailer!.
  assert_PROP (isptr keypair) as Hpk by entailer!.
  (* ARG_CHECK(seckey66 != NULL) *)
  match goal with |- semax _ ?Pre _ _ => forward_loop Pre continue: Pre break: Pre end.
  { entailer!. }
  { forward_if.
    - sk_dead.
    - forward. entailer!. }
  { forward. entailer!. }
  (* memset(seckey66, 0, 66) *)
  rewrite (uchars_memory_block sho 66 out) by lia.
  forward_call (out, sho, 0, 66).
  (* ARG_CHECK(keypair != NULL) *)
  match goal with |- semax _ ?Pre _ _ => forward_loop Pre continue: Pre break: Pre end.
  { entailer!. }
  { forward_if.
    - sk_dead.
    - forward. entailer!. }
  { forward. entailer!. }
  (* memcpy(seckey66, &keypair->data[0], 66) *)
  sep_apply (bytes_at_memory_block sho (Zrepeat 0 66) out).
  rewrite Zlength_Zrepeat by lia.
  forward_call memcpy_bytes_sub (out, keypair, sho, shk, Schnorr.scalar_to_bytes d).
  forward.
  unfold keypair_at. entailer!.
Qed.
