(** secp256k1_sha256_initialize_midstate satisfies its specification: the object is afterwards
    in the state for the bytes whose SHA256 state and length the function is given. The eight
    words of the state are copied with memcpy, which is called through its specification for
    arrays of uint32_t ([memcpy_u32s_sub] of by_u32.v). *)
Require Import fv521.base fv521.spec_fe fv521.Sha256 fv521.spec_hash.
Require Import fv521.by_bytes fv521.by_memvals fv521.by_u32.
Require Import fv521.sha_lemmas fv521.sha_mem.

Definition Gprog : funspecs := [memcpy_memvals_spec].

Lemma body_sha256_initialize_midstate :
  semax_body Vprog Gprog f_secp256k1_sha256_initialize_midstate
    sha256_initialize_midstate_spec.
Proof.
  start_function.
  rename H into Bdata, H0 into Lmod.
  assert (Lws : Zlength (sha256_blocks sha256_H0 data) = 8)
    by (rewrite sha256_blocks_length; reflexivity).
  assert_PROP (field_compatible t_sha256 [] hash) as FC by entailer!.
  assert_PROP (isptr hash) as Ph by entailer!.
  (* The object in parts: the words, the buffer and the counter. *)
  change (data_at_ shh t_sha256 hash)
    with (data_at shh t_sha256 (Zrepeat Vundef 8, (Zrepeat Vundef 64, Vundef)) hash).
  rewrite (sha256_obj_eq shh _ _ _ hash FC). Intros.
  assert_PROP (field_compatible (tarray tuint 8) [] hash) as FCs by entailer!.
  sep_apply (data_at_data_at_ shh (tarray tuint 8) (Zrepeat Vundef 8) hash).
  assert (H8 : 0 <= 8) by lia.
  sep_apply (u32s_memory_block shh 8 hash H8).
  unfold u32s.
  forward_call memcpy_u32s_sub (hash, state, shh, shs, sha256_blocks sha256_H0 data).
  { rewrite Lws. entailer!.
    destruct hash; try contradiction. simpl. rewrite Ptrofs.add_zero. reflexivity. }
  { rewrite Lws. cancel. }
  rewrite Lws.
  forward.
  unfold sha256_at. Exists (Zrepeat Vundef 64).
  rewrite sha256_buffered_whole by exact Lmod. cbn [map app].
  rewrite (sha256_obj_eq shh _ _ _ hash FC). unfold u32s.
  entailer!.
  rewrite Lmod. reflexivity.
Qed.
