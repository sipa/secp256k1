(** secp256k1_sha256_finalize satisfies its specification: it writes [sha256] of the bytes
    that were written to the object.

    The function writes the padding of FIPS 180-4 with secp256k1_sha256_write, in two parts: a
    byte 0x80 and zero bytes from its array [pad], and the number of bits of the data as eight
    bytes. After that the buffer is empty and the eight words of the object are the hash value
    after all blocks of the padded message; the function writes their bytes and sets them to
    zero. *)
Require Import fv521.base fv521.spec_fe fv521.Sha256 fv521.spec_hash.
Require Import fv521.conv_base fv521.conv_b66_lemmas fv521.by_memvals fv521.mem_bytes.
Require Import fv521.sha_lemmas fv521.sha_count fv521.sha_base fv521.sha_mem.

Definition Gprog : funspecs := [write_be32_spec; sha256_write_spec].

(** The object for [data] from its members. *)
Lemma sha256_at_intro : forall sh data rest p,
  is_bytes data -> Zlength rest = 64 - Zlength data mod 64 ->
  data_at sh t_sha256
    (u32s (sha256_blocks sha256_H0 data),
     (map Vint (map Int.repr (sha256_buffered data)) ++ rest,
      Vlong (Int64.repr (Zlength data)))) p
  |-- sha256_at sh data p.
Proof. intros. unfold sha256_at. Exists rest. entailer!. Qed.

(** The array [pad] of secp256k1_sha256_finalize. *)
Lemma sha256_pad_bytes_length : Zlength sha256_pad_bytes = 64.
Proof. reflexivity. Qed.

(** What the function writes after the data is the padding of FIPS 180-4. *)
Lemma sha256_pad_bytes_eq : forall m,
  sha256_pad m =
  (m ++ sublist 0 (sha256_padlen (Zlength m)) sha256_pad_bytes) ++ be_bytes 8 (8 * Zlength m).
Proof. exact sha256_pad_eq. Qed.

Lemma sha256_pad_bytes_bytes : is_bytes sha256_pad_bytes.
Proof. unfold sha256_pad_bytes. constructor; [lia | apply is_bytes_Zrepeat; lia]. Qed.

(** With [Z.shiftr] transparent, [forward_call] on the call with [hash->bytes >> 29] does not
    end. *)
#[local] Opaque Z.shiftr Z.shiftl.

Lemma body_sha256_finalize :
  semax_body Vprog Gprog f_secp256k1_sha256_finalize sha256_finalize_spec.
Proof.
  start_function.
  rename H into Hlen.
  assert_PROP (is_bytes data) as Bd by entailer!.
  pose proof (Zlength_nonneg data) as Ld.
  pose proof (sha256_padlen_range (Zlength data)) as Hpl.
  unfold sha256_at. Intros rest. rename H into Lrest.
  (* sizedesc[0..3] = bytes >> 29, sizedesc[4..7] = bytes << 3: the number of bits *)
  forward.
  rewrite (uchars_split_at_ Tsh 8 4 v_sizedesc) by lia. change (8 - 4) with 4.
  Intros.
  forward_call (v_sizedesc, Tsh, Zlength data / 2 ^ 29).
  { entailer!. rewrite <- (finalize_hi (Zlength data)) by rep_lia. reflexivity. }
  { unfold is_word32. split; [apply Z.div_pos; lia | apply Z.div_lt_upper_bound; lia]. }
  forward.
  forward_call (offset_val 4 v_sizedesc, Tsh, (8 * Zlength data) mod 2 ^ 32).
  { entailer!. rewrite <- (finalize_lo (Zlength data)) by rep_lia. reflexivity. }
  { unfold is_word32. apply Z.mod_pos_bound. lia. }
  forward.
  (* The first bytes of [pad]. *)
  sep_apply (sha256_at_intro shh data rest hash Bd Lrest).
  unfold hash_consts.
  rewrite <- (bytes_at_eq Ers sha256_pad_bytes 64 (gv _pad) sha256_pad_bytes_length).
  rewrite (bytes_at_split Ers sha256_pad_bytes (sha256_padlen (Zlength data)) (gv _pad))
    by (rewrite sha256_pad_bytes_length; lia).
  Intros.
  sep_apply (bytes_at_bytes_at0 Ers (sublist 0 (sha256_padlen (Zlength data)) sha256_pad_bytes)
               (gv _pad)).
  assert (Lp : Zlength (sublist 0 (sha256_padlen (Zlength data)) sha256_pad_bytes) =
               sha256_padlen (Zlength data))
    by (rewrite Zlength_sublist by (rewrite ?sha256_pad_bytes_length; lia); lia).
  forward_call (hash_ctx, hash, gv _pad, shc, shh, Ers, data,
                sublist 0 (sha256_padlen (Zlength data)) sha256_pad_bytes).
  { rewrite Lp, <- (finalize_padlen (Zlength data)) by rep_lia. entailer!. }
  { apply is_bytes_sublist, sha256_pad_bytes_bytes. }
  sep_apply (bytes_at0_bytes_at Ers (sublist 0 (sha256_padlen (Zlength data)) sha256_pad_bytes)
               (gv _pad)); [lia|].
  sep_apply (bytes_at_split_join Ers sha256_pad_bytes (sha256_padlen (Zlength data)) (gv _pad));
    [rewrite sha256_pad_bytes_length; lia|].
  rewrite (bytes_at_eq Ers sha256_pad_bytes 64 (gv _pad) sha256_pad_bytes_length).
  change (data_at Ers (tarray tuchar 64) (map Vint (map Int.repr sha256_pad_bytes)) (gv _pad))
    with (hash_consts gv).
  (* The number of bits. *)
  sep_apply (bytes_at_app_join Tsh (be_bytes 4 (Zlength data / 2 ^ 29))
               (be_bytes 4 ((8 * Zlength data) mod 2 ^ 32)) 4 v_sizedesc
               (Zlength_be_bytes 4 _)).
  rewrite be_bytes_bits by lia.
  sep_apply (bytes_at_bytes_at0 Tsh (be_bytes 8 (8 * Zlength data)) v_sizedesc).
  forward_call (hash_ctx, hash, v_sizedesc, shc, shh, Tsh,
                data ++ sublist 0 (sha256_padlen (Zlength data)) sha256_pad_bytes,
                be_bytes 8 (8 * Zlength data)).
  { split; [apply be_bytes_range |
             rewrite Zlength_app, Lp, Zlength_be_bytes; change (Z.of_nat 8) with 8; lia]. }
  (* All blocks of the padded message are compressed: the eight words [S] are the digest. *)
  rewrite <- sha256_pad_bytes_eq.
  unfold sha256_at. Intros rest2.
  set (S := sha256_blocks sha256_H0 (sha256_pad data)).
  assert (LS : Zlength S = 8) by (unfold S; rewrite sha256_blocks_length; reflexivity).
  assert (RS : Forall is_word32 S) by (unfold S; apply sha256_blocks_range, sha256_H0_range).
  assert (ES : sha256 data = flat_map (be_bytes 4) S) by reflexivity.
  clearbody S.
  set (B := map Vint (map Int.repr (sha256_buffered (sha256_pad data))) ++ rest2).
  clearbody B.
  set (C := Vlong (Int64.repr (Zlength (sha256_pad data)))). clearbody C.
  assert_PROP (isptr out32) as Po by entailer!.
  rewrite (uchars_memory_block sho 32 out32) by lia.
  (* After [i] words: their bytes are in out32, and they are zero in the object. *)
  forward_for_simple_bound 8 (EX i : Z,
    PROP ()
    LOCAL (lvar _sizedesc (tarray tuchar 8) v_sizedesc; gvars gv; temp _hash_ctx hash_ctx;
           temp _hash hash; temp _out32 out32)
    SEP (hash_ctx_at shc hash_ctx;
         data_at shh t_sha256 (u32s (Zrepeat 0 i ++ sublist i 8 S), (B, C)) hash;
         bytes_at0 Tsh (be_bytes 8 (8 * Zlength data)) v_sizedesc; hash_consts gv;
         bytes_at sho (flat_map (be_bytes 4) (sublist 0 i S)) out32;
         memory_block sho (32 - 4 * i) (offset_val (4 * i) out32)))%assert.
  { rewrite sublist_nil, sublist_same by lia. change (Zrepeat 0 0) with (@nil Z).
    cbn [app flat_map]. rewrite bytes_at_nil by assumption.
    entailer!. apply derives_refl. }
  { unfold u32s. forward.
    rewrite (Znth_zeroed S 8 i LS) by lia.
    replace (32 - 4 * i) with (4 + (32 - 4 * i - 4)) by lia.
    rewrite (memory_block_split_at sho 4 (32 - 4 * i - 4)) by lia.
    Intros.
    sep_apply (memory_block_data_at__uchars sho 4 (offset_val (4 * i) out32)); [lia|].
    forward_call (offset_val (4 * i) out32, sho, Znth i S).
    { apply (proj1 (Forall_Znth _ _) RS). lia. }
    forward.
    sep_apply (bytes_at_app_join sho (flat_map (be_bytes 4) (sublist 0 i S))
                 (be_bytes 4 (Znth i S)) (4 * i) out32);
      [rewrite Zlength_flat_map_be_bytes_4, Zlength_sublist by lia; lia|].
    rewrite <- flat_map_sublist_next by lia.
    rewrite (upd_Znth_map Vint), (upd_Znth_map Int.repr), (upd_zeroed S 8 i LS) by lia.
    rewrite offset_offset_val.
    replace (32 - 4 * i - 4) with (32 - 4 * (i + 1)) by lia.
    replace (4 * i + 4) with (4 * (i + 1)) by lia.
    unfold u32s. entailer!. }
  rewrite (sublist_same 0 8 S) by lia. rewrite <- ES.
  change (32 - 4 * 8) with 0. rewrite memory_block_zero.
  sep_apply (bytes_at0_bytes_at Tsh (be_bytes 8 (8 * Zlength data)) v_sizedesc);
    [rewrite Zlength_be_bytes; compute; discriminate|].
  sep_apply (bytes_at_data_at_ Tsh (be_bytes 8 (8 * Zlength data)) v_sizedesc).
  rewrite Zlength_be_bytes. change (Z.of_nat 8) with 8.
  entailer!.
Qed.
