(** secp256k1_sha256_write satisfies its specification: the object is afterwards in the state
    for the bytes that were written before and the new bytes.

    The function has three steps, each of them under a condition: it fills the buffer with the
    first new bytes and compresses it, if there are bytes in the buffer and enough new bytes; it
    compresses the complete blocks of the other new bytes where they are; and it copies what
    is left into the buffer. The compression is a call through the pointer in the hash
    context, and memcpy is called through its specification for arrays of bytes
    ([memcpy_bytes_sub] of mem_bytes.v). *)
Require Import fv521.base fv521.spec_fe fv521.Sha256 fv521.spec_hash.
Require Import fv521.conv_base fv521.by_memvals fv521.mem_bytes.
Require Import fv521.sha_lemmas fv521.sha_count fv521.sha_base fv521.sha_mem.

Definition Gprog : funspecs := [memcpy_memvals_spec].

(** The object at [p] in parts, between the steps of the function: the eight words [H], the
    bytes [buf] at the start of the buffer, the memory of the rest of the buffer, and the
    counter [cnt]. *)
Definition sha256_parts (sh : share) (H buf : list Z) (cnt : Z) (p : val) : mpred :=
  (data_at sh (tarray tuint 8) (u32s H) p *
   bytes_at sh buf (offset_val 32 p) *
   memory_block sh (64 - Zlength buf) (offset_val (Zlength buf) (offset_val 32 p)) *
   field_at sh t_sha256 [StructField _bytes] (Vlong (Int64.repr cnt)) p)%logic.

(** The parts for the bytes [data] are the object for [data]. *)
Lemma sha256_parts_at : forall sh data p, is_bytes data -> field_compatible t_sha256 [] p ->
  sha256_parts sh (sha256_blocks sha256_H0 data) (sha256_buffered data) (Zlength data) p
  |-- sha256_at sh data p.
Proof.
  intros sh data p Bd FC. unfold sha256_parts, sha256_at.
  pose proof (sha256_buffered_length data) as Lb.
  pose proof (Z.mod_pos_bound (Zlength data) 64 ltac:(lia)).
  sep_apply (bytes_rest_data_at sh 64 (sha256_buffered data) (offset_val 32 p) ltac:(lia)
               (sha256_buf_compatible p FC)).
  Intros rest. Exists rest.
  rewrite (sha256_obj_eq sh _ _ _ p FC).
  entailer!.
Qed.

(** The same after [t] more bytes [tail] in the buffer, which do not fill it. *)
Lemma sha256_parts_app_at : forall sh D tail m t cnt p,
  is_bytes D -> is_bytes tail -> field_compatible t_sha256 [] p ->
  Zlength D mod 64 = m -> Zlength tail = t -> Zlength D + Zlength tail = cnt -> m + t < 64 ->
  data_at sh (tarray tuint 8) (u32s (sha256_blocks sha256_H0 D)) p *
  bytes_at sh (sha256_buffered D ++ tail) (offset_val 32 p) *
  memory_block sh (64 - m - t) (offset_val t (offset_val m (offset_val 32 p))) *
  field_at sh t_sha256 [StructField _bytes] (Vlong (Int64.repr cnt)) p
  |-- sha256_at sh (D ++ tail) p.
Proof.
  intros sh D tail m t cnt p BD Bt FC <- <- <- L.
  eapply derives_trans; [|apply sha256_parts_at; [apply is_bytes_app; assumption | exact FC]].
  unfold sha256_parts.
  rewrite sha256_blocks_app_small, sha256_buffered_app_small by assumption.
  rewrite !Zlength_app, sha256_buffered_length, !offset_offset_val.
  replace (64 - (Zlength D mod 64 + Zlength tail)) with (64 - Zlength D mod 64 - Zlength tail)
    by lia.
  replace (32 + (Zlength D mod 64 + Zlength tail)) with (32 + Zlength D mod 64 + Zlength tail)
    by lia.
  apply derives_refl.
Qed.

Lemma body_sha256_write :
  semax_body Vprog Gprog f_secp256k1_sha256_write sha256_write_spec.
Proof.
  start_function.
  rename H into Bbs, H0 into Hlen.
  unfold sha256_at, hash_ctx_at. Intros f rest.
  rename H into Bold, H0 into Lrest.
  assert_PROP (field_compatible t_sha256 [] hash) as FCh by entailer!.
  (* bufsize = hash->bytes & 0x3F; hash->bytes += len; chunk_len = 64 - bufsize *)
  forward. forward.
  forward. forward.
  forward.
  change (Int.signed (Int.repr 63)) with 63. change (Int.signed (Int.repr 64)) with 64.
  rewrite int64_and_63, sub64_repr, add64_repr.
  pose proof (Z.mod_pos_bound (Zlength old) 64 ltac:(lia)) as Hm.
  pose proof (Zlength_nonneg old) as Lold. pose proof (Zlength_nonneg bs) as Lbs.
  pose proof (sha256_buffered_length old) as Lbuf.
  (* The object in parts. *)
  rewrite (sha256_obj_eq shh _ _ _ hash FCh). Intros.
  sep_apply (data_at_bytes_rest shh 64 (sha256_buffered old) rest (offset_val 32 hash)
               ltac:(lia)).
  rewrite Lbuf. Intros.
  (* bufsize && len >= chunk_len *)
  forward_if (temp _t'1 (Val.of_bool (negb (Zlength old mod 64 =? 0) &&
                                      (64 - Zlength old mod 64 <=? Zlength bs)))).
  { forward. entailer!.
    unfold Int64.cmpu. rewrite int64_ltu_repr by rep_lia.
    destruct (Z.eqb_spec (Zlength old mod 64) 0); [contradiction|].
    destruct (Z.leb_spec (64 - Zlength old mod 64) (Zlength bs));
      destruct (Z.ltb_spec (Zlength bs) (64 - Zlength old mod 64)); try lia; reflexivity. }
  { apply int64_repr_zero in H; [|rep_lia].
    forward. entailer!. rewrite H. reflexivity. }
  (* After the first [c] bytes: the buffer is empty, or nothing was done and all bytes fit
     into the buffer. *)
  forward_if (EX c : Z,
    PROP (0 <= c <= Zlength bs;
          (Zlength old + c) mod 64 = 0 \/ (c = 0 /\ Zlength old mod 64 + Zlength bs < 64))
    LOCAL (temp _bufsize (Vlong (Int64.repr ((Zlength old + c) mod 64)));
           temp _hash_ctx hash_ctx; temp _hash hash; temp _data (offset_val0 c data);
           temp _len (Vlong (Int64.repr (Zlength bs - c))))
    SEP (data_at shc t_hash_ctx f hash_ctx; func_ptr' sha256_compression_funspec f;
         sha256_parts shh (sha256_blocks sha256_H0 (old ++ sublist 0 c bs))
           (sha256_buffered (old ++ sublist 0 c bs)) (Zlength old + Zlength bs) hash;
         bytes_at0 shd bs data))%assert.
  { (* The first 64 - bufsize bytes fill the buffer, which is compressed. *)
    apply typed_true_if, write_chunk_true in H. destruct H as [Hm0 Hge].
    rewrite bytes_at0_eq by lia.
    assert_PROP (isptr data) as Pd by entailer!.
    rewrite (bytes_at_split shd bs (64 - Zlength old mod 64) data) by lia. Intros.
    assert (Lc : Zlength (sublist 0 (64 - Zlength old mod 64) bs) = 64 - Zlength old mod 64)
      by (rewrite Zlength_sublist; lia).
    forward_call memcpy_bytes_sub
      (offset_val (Zlength old mod 64) (offset_val 32 hash), data, shh, shd,
       sublist 0 (64 - Zlength old mod 64) bs).
    { rewrite Lc. entailer!. }
    { rewrite Lc. cancel. }
    { apply is_bytes_sublist; exact Bbs. }
    sep_apply (bytes_at_app_join shh (sha256_buffered old)
                 (sublist 0 (64 - Zlength old mod 64) bs) (Zlength old mod 64)
                 (offset_val 32 hash) Lbuf).
    forward. forward. forward.
    forward_call (hash, offset_val 32 hash, shh, shh, sha256_blocks sha256_H0 old,
                  sha256_buffered old ++ sublist 0 (64 - Zlength old mod 64) bs, 1).
    { rewrite sha256_blocks_length, Zlength_app, Lbuf, Lc.
      repeat split.
      - apply sha256_blocks_range, sha256_H0_range.
      - apply is_bytes_app; [apply sha256_buffered_bytes; exact Bold |
                             apply is_bytes_sublist; exact Bbs].
      - lia. }
    forward.
    Exists (64 - Zlength old mod 64).
    rewrite <- sha256_blocks_app_buffered.
    sep_apply (bytes_at_flush shh
                 (sha256_buffered old ++ sublist 0 (64 - Zlength old mod 64) bs)
                 (offset_val 32 hash)); [rewrite Zlength_app; lia|].
    sep_apply (bytes_at_split_join shd bs (64 - Zlength old mod 64) data ltac:(lia)).
    sep_apply (bytes_at_bytes_at0 shd bs data).
    unfold sha256_parts.
    rewrite (sha256_buffered_whole (old ++ sublist 0 (64 - Zlength old mod 64) bs))
      by (rewrite Zlength_app, Lc; apply mod64_fill).
    rewrite sub64_repr, mod64_fill, ptr_add_u64 by (assumption || rep_lia).
    rewrite offset_val0_isptr by assumption.
    entailer!. }
  { apply typed_false_if, write_chunk_false in H.
    forward.
    Exists 0.
    rewrite sublist_nil, app_nil_r, Z.add_0_r, Z.sub_0_r. unfold sha256_parts. rewrite Lbuf.
    entailer!. }
  Intros c. rename H into Hc, H0 into Hc'.
  pose proof (Z.mod_pos_bound (Zlength old + c) 64 ltac:(lia)) as Hmc.
  (* After the first [c2] bytes: the other bytes fit into the buffer. *)
  forward_if (EX c2 : Z,
    PROP (0 <= c2 <= Zlength bs; (Zlength old + c2) mod 64 + (Zlength bs - c2) < 64)
    LOCAL (temp _bufsize (Vlong (Int64.repr ((Zlength old + c2) mod 64)));
           temp _hash_ctx hash_ctx; temp _hash hash; temp _data (offset_val0 c2 data);
           temp _len (Vlong (Int64.repr (Zlength bs - c2))))
    SEP (data_at shc t_hash_ctx f hash_ctx; func_ptr' sha256_compression_funspec f;
         sha256_parts shh (sha256_blocks sha256_H0 (old ++ sublist 0 c2 bs))
           (sha256_buffered (old ++ sublist 0 c2 bs)) (Zlength old + Zlength bs) hash;
         bytes_at0 shd bs data))%assert.
  { (* The buffer is empty: [nb] blocks are compressed where they are. *)
    rewrite !Int64.unsigned_repr in H by rep_lia.
    assert (Hz : (Zlength old + c) mod 64 = 0) by lia.
    forward. forward. forward.
    change (Int.signed (Int.repr 64)) with 64.
    rewrite int64_divu_repr by rep_lia. rewrite mul64_repr.
    pose proof (Z.div_mod (Zlength bs - c) 64 ltac:(lia)) as Hdm.
    pose proof (Z.mod_pos_bound (Zlength bs - c) 64 ltac:(lia)) as Hr.
    set (nb := (Zlength bs - c) / 64) in *.
    assert (Hnb : 1 <= nb /\ 64 * nb <= Zlength bs - c < 64 * nb + 64) by lia.
    clear Hdm Hr. clearbody nb.
    rewrite bytes_at0_eq by lia.
    assert_PROP (isptr data) as Pd by entailer!.
    assert_PROP (field_compatible (tarray tuchar (Zlength bs)) [] data) as FCd
      by (sep_apply (bytes_at_field_compatible shd bs data); entailer!).
    rewrite offset_val0_isptr by assumption.
    rewrite (bytes_at_split3 shd bs data c (c + 64 * nb) FCd) by lia.
    unfold sha256_parts. Intros.
    forward_call (hash, offset_val c data, shh, shd,
                  sha256_blocks sha256_H0 (old ++ sublist 0 c bs),
                  sublist c (c + 64 * nb) bs, nb).
    { rewrite sha256_blocks_length, Zlength_sublist by lia.
      repeat split.
      - apply sha256_blocks_range, sha256_H0_range.
      - apply is_bytes_sublist; exact Bbs.
      - lia. }
    forward. forward.
    Exists (c + 64 * nb).
    assert (Hz1 : Zlength (old ++ sublist 0 c bs) mod 64 = 0)
      by (rewrite Zlength_app, Zlength_sublist by lia; rewrite Z.sub_0_r; exact Hz).
    assert (Hz2 : (Zlength old + (c + 64 * nb)) mod 64 = 0)
      by (replace (Zlength old + (c + 64 * nb)) with (Zlength old + c + nb * 64) by lia;
          rewrite Z_mod_plus_full; exact Hz).
    assert (Hz3 : Zlength (old ++ sublist 0 (c + 64 * nb) bs) mod 64 = 0)
      by (rewrite Zlength_app, Zlength_sublist by lia; rewrite Z.sub_0_r; exact Hz2).
    rewrite <- sha256_blocks_app by exact Hz1.
    rewrite <- app_assoc, sublist_rejoin by lia.
    rewrite (sha256_buffered_whole _ Hz1).
    sep_apply (bytes_at_join3 shd bs data c (c + 64 * nb) FCd
                 ltac:(lia) ltac:(lia) ltac:(lia)).
    sep_apply (bytes_at_bytes_at0 shd bs data).
    unfold sha256_parts. rewrite (sha256_buffered_whole _ Hz3).
    rewrite sub64_repr.
    rewrite (ptr_add_u64 (offset_val c data) (nb * 64))
      by (try rep_lia; destruct data; try contradiction; exact I).
    rewrite offset_offset_val, offset_val0_isptr by assumption.
    rewrite Hz, Hz2.
    entailer!.
    split; [apply (f_equal (fun x => offset_val x data)); lia
           | apply (f_equal (fun x => Vlong (Int64.repr x))); lia]. }
  { rewrite !Int64.unsigned_repr in H by rep_lia.
    assert ((Zlength old + c) mod 64 + (Zlength bs - c) < 64)
      by (destruct Hc' as [Hz | [Hz Hs]]; [lia | subst c; rewrite Z.add_0_r; lia]).
    forward. Exists c. entailer!. }
  Intros c2. rename H into Hc2, H0 into Hs2.
  pose proof (Z.mod_pos_bound (Zlength old + c2) 64 ltac:(lia)) as Hm2.
  assert (Lb2 : Zlength (sha256_buffered (old ++ sublist 0 c2 bs)) = (Zlength old + c2) mod 64).
  { rewrite sha256_buffered_length, Zlength_app, Zlength_sublist by lia. f_equal. lia. }
  forward_if (PROP () LOCAL ()
    SEP (data_at shc t_hash_ctx f hash_ctx; func_ptr' sha256_compression_funspec f;
         sha256_at shh (old ++ bs) hash; bytes_at0 shd bs data)).
  { (* The other bytes are copied into the buffer. *)
    rewrite bytes_at0_eq by lia. assert_PROP (isptr data) as Pd by entailer!.
    rewrite offset_val0_isptr by assumption.
    rewrite (bytes_at_split shd bs c2 data) by lia.
    unfold sha256_parts. rewrite Lb2.
    replace (64 - (Zlength old + c2) mod 64) with
      ((Zlength bs - c2) + (64 - (Zlength old + c2) mod 64 - (Zlength bs - c2))) by lia.
    rewrite memory_block_split_at by lia.
    Intros.
    assert (Lt : Zlength (sublist c2 (Zlength bs) bs) = Zlength bs - c2)
      by (rewrite Zlength_sublist; lia).
    forward_call memcpy_bytes_sub
      (offset_val ((Zlength old + c2) mod 64) (offset_val 32 hash), offset_val c2 data,
       shh, shd, sublist c2 (Zlength bs) bs).
    { rewrite Lt. entailer!. }
    { rewrite Lt. cancel. }
    { apply is_bytes_sublist; exact Bbs. }
    sep_apply (bytes_at_app_join shh (sha256_buffered (old ++ sublist 0 c2 bs))
                 (sublist c2 (Zlength bs) bs) ((Zlength old + c2) mod 64)
                 (offset_val 32 hash) Lb2).
    assert (BD : is_bytes (old ++ sublist 0 c2 bs))
      by (apply is_bytes_app; [exact Bold | apply is_bytes_sublist; exact Bbs]).
    assert (Bt : is_bytes (sublist c2 (Zlength bs) bs)) by (apply is_bytes_sublist; exact Bbs).
    assert (LD : Zlength (old ++ sublist 0 c2 bs) mod 64 = (Zlength old + c2) mod 64)
      by (rewrite Zlength_app, Zlength_sublist by lia; f_equal; lia).
    assert (LDt : Zlength (old ++ sublist 0 c2 bs) + Zlength (sublist c2 (Zlength bs) bs) =
                  Zlength old + Zlength bs)
      by (rewrite Zlength_app, !Zlength_sublist by lia; lia).
    sep_apply (sha256_parts_app_at shh (old ++ sublist 0 c2 bs) (sublist c2 (Zlength bs) bs)
                 ((Zlength old + c2) mod 64) (Zlength bs - c2) (Zlength old + Zlength bs)
                 hash BD Bt FCh LD Lt LDt ltac:(lia)).
    rewrite <- app_assoc, sublist_rejoin, sublist_same by lia.
    sep_apply (bytes_at_split_join shd bs c2 data ltac:(lia)).
    sep_apply (bytes_at_bytes_at0 shd bs data).
    entailer!. }
  { assert (E0 : Zlength bs - c2 = 0) by (apply int64_repr_zero; [rep_lia | exact H]).
    assert (c2 = Zlength bs) by lia. subst c2.
    forward.
    rewrite sublist_same by lia.
    replace (Zlength old + Zlength bs) with (Zlength (old ++ bs))
      by (rewrite Zlength_app; reflexivity).
    sep_apply (sha256_parts_at shh (old ++ bs) hash (is_bytes_app _ _ Bold Bbs) FCh).
    entailer!. }
  unfold hash_ctx_at. entailer!. Exists f. entailer!.
Qed.
