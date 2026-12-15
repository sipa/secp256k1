(** secp256k1_sha256_initialize_tagged satisfies its specification: the object is afterwards in
    the state for the 64 bytes SHA256(tag) || SHA256(tag). *)
Require Import fv521.base fv521.spec_fe fv521.Sha256 fv521.spec_hash.
Require Import fv521.conv_base fv521.mem_bytes.

Definition Gprog : funspecs :=
  [sha256_initialize_spec; sha256_write_spec; sha256_finalize_spec].

Lemma body_sha256_initialize_tagged :
  semax_body Vprog Gprog f_secp256k1_sha256_initialize_tagged sha256_initialize_tagged_spec.
Proof.
  start_function.
  rename H into Btag, H0 into Ltag.
  pose proof (Zlength_nonneg tag) as Ltag0.
  pose proof (sha256_length tag) as Ld.
  (* buf = SHA256(tag) *)
  forward_call (hash, shh).
  forward_call (hash_ctx, hash, tagp, shc, shh, sht, @nil Z, tag).
  { change (Zlength (@nil Z)) with 0. lia. }
  change ([] ++ tag) with tag.
  forward_call (hash_ctx, hash, v_buf, shc, shh, Tsh, tag, gv).
  (* The object after buf || buf. *)
  forward_call (hash, shh).
  sep_apply (bytes_at_bytes_at0 Tsh (sha256 tag) v_buf).
  forward_call (hash_ctx, hash, v_buf, shc, shh, Tsh, @nil Z, sha256 tag).
  { rewrite Ld. entailer!. }
  { split; [apply sha256_bytes | rewrite Ld; change (Zlength (@nil Z)) with 0; lia]. }
  forward_call (hash_ctx, hash, v_buf, shc, shh, Tsh, [] ++ sha256 tag, sha256 tag).
  { rewrite Ld. entailer!. }
  { split; [apply sha256_bytes | rewrite Zlength_app, Ld; change (Zlength (@nil Z)) with 0; lia]. }
  sep_apply (bytes_at0_bytes_at Tsh (sha256 tag) v_buf); [lia|].
  sep_apply (bytes_at_data_at_ Tsh (sha256 tag) v_buf). rewrite Ld.
  change ([] ++ sha256 tag) with (sha256 tag).
  entailer!.
Qed.
