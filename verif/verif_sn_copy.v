(** secp521r1_sha256_copy satisfies its specification: the destination is afterwards in the
    state of the source.

    The function copies the eight words one by one, then the bytes that are in the buffer,
    if there are any, with memcpy, and then the counter. What the rest of the buffer of the
    source holds is not read, and the rest of the buffer of the destination stays as it
    was. *)
Require Import fv521.base fv521.spec_fe fv521.Sha256 fv521.spec_hash.
Require Import fv521.by_memvals fv521.mem_bytes.
Require Import fv521.sha_lemmas fv521.sha_count fv521.sha_mem.
Require Import fv521.spec_schnorr.
Require Import fv521.sn_lemmas fv521.sn_mem.

Definition Gprog : funspecs := [memcpy_memvals_spec].

Lemma body_sha256_copy : semax_body Vprog Gprog f_secp521r1_sha256_copy sha256_copy_spec.
Proof.
  start_function.
  unfold sha256_at. Intros rest. rename H into Bd, H0 into Lrest.
  assert_PROP (field_compatible t_sha256 [] dst) as FCd by entailer!.
  assert_PROP (field_compatible t_sha256 [] src) as FCs by entailer!.
  pose proof (sha256_blocks_length sha256_H0 data) as LH. rewrite sha256_H0_length in LH.
  pose proof (sha256_buffered_length data) as Lbuf.
  pose proof (Z.mod_pos_bound (Zlength data) 64 ltac:(lia)) as Hm.
  assert (LHv : Zlength (u32s (sha256_blocks sha256_H0 data)) = 8)
    by (unfold u32s; rewrite !Zlength_map; exact LH).
  (* buffered = src->bytes & 0x3F *)
  forward. forward.
  change (Int.signed (Int.repr 63)) with 63. rewrite int64_and_63.
  rewrite (sha256_blank shd dst).
  (* The eight words: after [i] steps, the first [i] are copied. *)
  forward_for_simple_bound 8 (EX i : Z,
    PROP ()
    LOCAL (temp _buffered (Vlong (Int64.repr (Zlength data mod 64))); temp _dst dst;
           temp _src src)
    SEP (data_at shd t_sha256
           (sublist 0 i (u32s (sha256_blocks sha256_H0 data)) ++ Zrepeat Vundef (8 - i),
            (Zrepeat Vundef 64, Vundef)) dst;
         data_at shs t_sha256
           (u32s (sha256_blocks sha256_H0 data),
            (map Vint (map Int.repr (sha256_buffered data)) ++ rest,
             Vlong (Int64.repr (Zlength data)))) src))%assert.
  { entailer!. }
  { assert (Ev : forall d : Inhabitant val,
              @Znth val d i (u32s (sha256_blocks sha256_H0 data)) =
              Vint (Int.repr (Znth i (sha256_blocks sha256_H0 data)))).
    { intro d. unfold u32s. rewrite !Znth_map by (rewrite ?Zlength_map; lia). reflexivity. }
    forward.
    { entailer!. rewrite Ev. exact I. }
    forward.
    rewrite !Ev. cbn [sem_cast_i2i force_val cast_int_int]. rewrite <- (Ev Inhabitant_val).
    rewrite (upd_Znth_fill _ Vundef i 8 LHv) by lia.
    entailer!. }
  rewrite (sublist_same 0 8) by (symmetry; assumption || reflexivity).
  change (8 - 8) with 0. change (Zrepeat Vundef 0) with (@nil val). rewrite app_nil_r.
  (* The buffer of both objects starts with the buffered bytes afterwards. *)
  forward_if (EX restd : list val, EX rests : list val,
    PROP (Zlength restd = 64 - Zlength data mod 64; Zlength rests = 64 - Zlength data mod 64)
    LOCAL (temp _dst dst; temp _src src)
    SEP (data_at shd t_sha256
           (u32s (sha256_blocks sha256_H0 data),
            (map Vint (map Int.repr (sha256_buffered data)) ++ restd, Vundef)) dst;
         data_at shs t_sha256
           (u32s (sha256_blocks sha256_H0 data),
            (map Vint (map Int.repr (sha256_buffered data)) ++ rests,
             Vlong (Int64.repr (Zlength data)))) src))%assert.
  { (* There are bytes in the buffer: memcpy copies them, from the buffer of the source in
       parts to the memory at the start of the buffer of the destination. *)
    rewrite !Int64.unsigned_repr in H by rep_lia.
    rewrite (sha256_obj_eq shd _ _ _ dst FCd), (sha256_obj_eq shs _ _ _ src FCs). Intros.
    assert (Lbr : Zlength (sha256_buffered data) + Zlength rest = 64) by lia.
    sep_apply (data_at_bytes_rest shs 64 (sha256_buffered data) rest (offset_val 32 src) Lbr).
    assert (Hm' : 0 <= Zlength data mod 64 <= 64) by lia.
    sep_apply (buf_blank_split shd (Zlength data mod 64) (offset_val 32 dst) Hm').
    rewrite Lbuf. Intros.
    forward_call memcpy_bytes_sub
      (offset_val 32 dst, offset_val 32 src, shd, shs, sha256_buffered data).
    { rewrite Lbuf. entailer!. }
    { rewrite Lbuf. cancel. }
    { apply sha256_buffered_bytes. exact Bd. }
    assert (Lb64 : Zlength data mod 64 <= 64) by lia.
    sep_apply (buf_bytes_rest shd (sha256_buffered data) (Zlength data mod 64)
                 (offset_val 32 dst) Lbuf Lb64 (sha256_buf_compatible dst FCd)).
    Intros restd.
    sep_apply (buf_bytes_rest shs (sha256_buffered data) (Zlength data mod 64)
                 (offset_val 32 src) Lbuf Lb64 (sha256_buf_compatible src FCs)).
    Intros rests.
    Exists restd rests.
    rewrite (sha256_obj_eq shd _ _ _ dst FCd), (sha256_obj_eq shs _ _ _ src FCs).
    entailer!. }
  { (* The buffer is empty. *)
    rewrite !Int64.unsigned_repr in H by rep_lia.
    assert (Em : Zlength data mod 64 = 0) by lia.
    assert (E0 : sha256_buffered data = []) by (apply Zlength_nil_inv; lia).
    forward.
    Exists (Zrepeat Vundef 64) rest. rewrite E0, Em. cbn [map app].
    entailer!. }
  Intros restd rests.
  (* dst->bytes = src->bytes *)
  forward. forward.
  unfold sha256_at. Exists restd rests.
  entailer!.
Qed.
