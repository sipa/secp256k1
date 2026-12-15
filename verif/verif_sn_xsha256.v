(** secp521r1_xsha256_finalize satisfies its specification ([xsha256_finalize_spec]):
    out66 holds the 66 bytes [xsha256_out] for the bytes that were written to the hash object.

    The function finalizes two copies of the hash object after the four bytes of the
    counters 0 and 1, into the first 32 and the next 32 bytes of the output, and then the
    object itself after the four bytes of the counter 2, into a local array of which the
    first two bytes are copied to the end of the output. *)
Require Import fv521.base fv521.spec_fe fv521.spec_hash.
Require Import fv521.cl_spec fv521.by_memvals fv521.mem_bytes fv521.sha_mem.
Require Import fv521.spec_schnorr.
Require fv521.Sha256.
Require Import fv521.sn_lemmas fv521.sn_mem.

Definition Gprog : funspecs :=
  [sha256_copy_spec; sha256_write_spec; sha256_finalize_spec; sha256_clear_spec;
   memcpy_memvals_spec; memclear_explicit_spec].

(** SHA256 stays folded: [simpl] on a digest of variables does not end in practice. In the
    proof below every digest is a variable with a name ([name_val] of sn_lemmas.v). *)
#[local] Opaque Sha256.sha256.

(** The local array ctr, whose elements were stored one by one, holds the bytes [bs]. *)
Ltac ctr_bytes v_ctr bs :=
  match goal with |- context [data_at Tsh (tarray tuchar 4) ?v v_ctr] =>
    change v with (map Vint (map Int.repr bs))
  end;
  rewrite <- (bytes_at_eq Tsh bs 4 v_ctr eq_refl).

Lemma body_xsha256_finalize :
  semax_body Vprog Gprog f_secp521r1_xsha256_finalize xsha256_finalize_spec.
Proof.
  start_function.
  rename H into Ld.
  pose proof (Zlength_nonneg data) as L0.
  pose proof (xsha256_out_eq data) as Eout.
  (* ctr = {0, 0, 0, 0} *)
  forward. forward. forward. forward.
  rewrite (zero_ext8_byte 0) by lia.
  ctr_bytes v_ctr [0; 0; 0; 0].
  sep_apply (uchars66_split sho out). Intros.
  (* The first 32 bytes: the digest for the counter 0, from a copy of the object. *)
  forward_call (v_sha_ctr, hash, Tsh, shh, data).
  sep_apply (bytes_at_bytes_at0 Tsh [0; 0; 0; 0] v_ctr).
  forward_call (hash_ctx, v_sha_ctr, v_ctr, shc, Tsh, Tsh, data, [0; 0; 0; 0]).
  { split; [repeat constructor; lia | change (Zlength [0; 0; 0; 0]) with 4; rep_lia]. }
  forward_call (hash_ctx, v_sha_ctr, out, shc, Tsh, sho, data ++ [0; 0; 0; 0], gv).
  { rewrite Zlength_app. change (Zlength [0; 0; 0; 0]) with 4. lia. }
  pose proof (Sha256.sha256_length (data ++ [0; 0; 0; 0])) as Lh0.
  name_val (Sha256.sha256 (data ++ [0; 0; 0; 0])) h0 Eh0.
  (* The next 32 bytes: the digest for the counter 1, from another copy. *)
  rewrite (bytes_at0_eq Tsh [0; 0; 0; 0] v_ctr) by discriminate.
  rewrite (bytes_at_eq Tsh [0; 0; 0; 0] 4 v_ctr eq_refl).
  forward.
  rewrite (zero_ext8_byte 1) by lia.
  ctr_bytes v_ctr [0; 0; 0; 1].
  forward_call (v_sha_ctr, hash, Tsh, shh, data).
  sep_apply (bytes_at_bytes_at0 Tsh [0; 0; 0; 1] v_ctr).
  forward_call (hash_ctx, v_sha_ctr, v_ctr, shc, Tsh, Tsh, data, [0; 0; 0; 1]).
  { split; [repeat constructor; lia | change (Zlength [0; 0; 0; 1]) with 4; rep_lia]. }
  forward_call (hash_ctx, v_sha_ctr, offset_val 32 out, shc, Tsh, sho, data ++ [0; 0; 0; 1],
                gv).
  { entailer!. }
  { rewrite Zlength_app. change (Zlength [0; 0; 0; 1]) with 4. lia. }
  pose proof (Sha256.sha256_length (data ++ [0; 0; 0; 1])) as Lh1.
  name_val (Sha256.sha256 (data ++ [0; 0; 0; 1])) h1 Eh1.
  (* The last 2 bytes: the first two bytes of the digest for the counter 2, from the object
     itself. *)
  rewrite (bytes_at0_eq Tsh [0; 0; 0; 1] v_ctr) by discriminate.
  rewrite (bytes_at_eq Tsh [0; 0; 0; 1] 4 v_ctr eq_refl).
  forward.
  rewrite (zero_ext8_byte 2) by lia.
  ctr_bytes v_ctr [0; 0; 0; 2].
  sep_apply (bytes_at_bytes_at0 Tsh [0; 0; 0; 2] v_ctr).
  forward_call (hash_ctx, hash, v_ctr, shc, shh, Tsh, data, [0; 0; 0; 2]).
  { split; [repeat constructor; lia | change (Zlength [0; 0; 0; 2]) with 4; rep_lia]. }
  forward_call (hash_ctx, hash, v_last, shc, shh, Tsh, data ++ [0; 0; 0; 2], gv).
  { rewrite Zlength_app. change (Zlength [0; 0; 0; 2]) with 4. lia. }
  pose proof (Sha256.sha256_length (data ++ [0; 0; 0; 2])) as Lh2.
  pose proof (Sha256.sha256_bytes (data ++ [0; 0; 0; 2])) as Bh2.
  name_val (Sha256.sha256 (data ++ [0; 0; 0; 2])) h2 Eh2.
  assert (L2 : 0 <= 2 <= Zlength h2) by lia.
  assert (Lh2' : Zlength (sublist 0 2 h2) = 2) by (rewrite Zlength_sublist; lia).
  rewrite (bytes_at_split Tsh h2 2 v_last L2). Intros.
  forward_call memcpy_bytes_sub (offset_val 64 out, v_last, sho, Tsh, sublist 0 2 h2).
  { rewrite Lh2'. entailer!. }
  { rewrite Lh2'. cancel. }
  { apply is_bytes_sublist. exact Bh2. }
  sep_apply (bytes_at_split_join Tsh h2 2 v_last L2).
  (* The secrets on the stack are cleared. *)
  forward_call (v_sha_ctr, Tsh).
  sep_apply (bytes_at_memory_block Tsh h2 v_last). rewrite Lh2.
  forward_call (v_last, 32, Tsh).
  (* The three parts of the output are the 66 bytes. *)
  rewrite <- (uchars_memory_block Tsh 32 v_last) by lia.
  rewrite (bytes_at0_eq Tsh [0; 0; 0; 2] v_ctr) by discriminate.
  sep_apply (bytes_at_data_at_ Tsh [0; 0; 0; 2] v_ctr).
  change (Zlength [0; 0; 0; 2]) with 4.
  rewrite Eout, !bytes_at_app, Lh0, Lh1, offset_offset_val. change (32 + 32) with 64.
  entailer!.
Qed.
