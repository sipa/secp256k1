(** Memory that holds 64-bit values at any alignment.

    What Verifiable C knows about a uint64_t in memory ([data_at sh tulong (Vlong w) p], which is
    [address_mapsto Mint64 (Vlong w) sh (b, ofs)] of VST.veric.res_predicates) is: eight memory
    values that decode to [w], at an address that is a multiple of 8. [u64_bytes_at] is the same
    without the condition on the address. This is what memcpy preserves, and what a buffer of
    unsigned char holds after a memcpy from an array of uint64_t. It does not say that the
    memory values are bytes (CompCert can also store a 64-bit integer as eight fragments).

    Nothing is assumed in this file. What is assumed of memcpy is [memcpy_memvals_spec] of
    by_memvals.v; its specification in terms of the predicates of this file ([memcpy_spec] of
    spec_libc.v) is derived from that. *)
Require Import fv521.base.
Require VST.veric.res_predicates VST.veric.mapsto_memory_block.

(** ** One value *)

(** [address_mapsto Mint64 (Vlong (Int64.repr w)) sh (b, Ptrofs.unsigned ofs)] without
    [(align_chunk Mint64 | Ptrofs.unsigned ofs)]. The eight addresses end before the end of the
    address space, as in [memory_block]. *)
Definition u64_bytes_at (sh : share) (w : Z) (p : val) : mpred :=
  match p with
  | Vptr b ofs =>
      if readable_share_dec sh then
        EX bl : list memval,
          !! (length bl = size_chunk_nat Mint64 /\
              decode_val Mint64 bl = Vlong (Int64.repr w) /\
              Ptrofs.unsigned ofs + size_chunk Mint64 < Ptrofs.modulus) &&
          allp (res_predicates.jam
                  (adr_range_dec (b, Ptrofs.unsigned ofs) (size_chunk Mint64))
                  (fun loc =>
                     res_predicates.yesat compcert_rmaps.RML.R.NoneP
                       (compcert_rmaps.VAL
                          (nth (Z.to_nat (snd loc - Ptrofs.unsigned ofs)) bl Undef)) sh loc)
                  res_predicates.noat)
      else FF
  | _ => FF
  end.

(** [address_mapsto] is [u64_bytes_at] at an address that is a multiple of 8. *)
Lemma u64_bytes_at_address_mapsto : forall sh w b ofs,
  readable_share sh ->
  Ptrofs.unsigned ofs + 8 < Ptrofs.modulus ->
  res_predicates.address_mapsto Mint64 (Vlong (Int64.repr w)) sh (b, Ptrofs.unsigned ofs) =
  !! (8 | Ptrofs.unsigned ofs) && u64_bytes_at sh w (Vptr b ofs).
Proof.
  intros sh w b ofs Hr Hsz. unfold u64_bytes_at.
  destruct (readable_share_dec sh) as [_|Hn]; [|contradiction].
  apply pred_ext; constructor.
  - intros m [bl [[Hlen [Hdec [_ Hal]]] H]].
    split; [exact Hal|]. exists bl. split; [|exact H].
    split; [exact Hlen|]. split; [exact Hdec|exact Hsz].
  - intros m [Hal [bl [[Hlen [Hdec _]] H]]].
    exists bl. split; [|exact H]. split; [exact Hlen|]. split; [exact Hdec|].
    split; [|exact Hal]. change (size_chunk Mint64) with 8. simpl. lia.
Qed.

(** The memory values need not be bytes: the eight fragments of a 64-bit value, which is how
    CompCert stores a value with the chunk [Many64], also decode to it. *)
Lemma decode_val_fragments : forall w : int64,
  decode_val Mint64 (encode_val Many64 (Vlong w)) = Vlong w.
Proof.
  intros. unfold decode_val, encode_val.
  change (proj_bytes (inj_value Q64 (Vlong w))) with (@None (list byte)).
  rewrite proj_inj_value. reflexivity.
Qed.

Lemma encode_val_fragments_not_bytes : forall w : int64,
  proj_bytes (encode_val Many64 (Vlong w)) = None.
Proof. reflexivity. Qed.

(** A uint64_t is such memory. *)
Lemma mapsto_u64_bytes_at : forall sh w b ofs,
  readable_share sh ->
  Ptrofs.unsigned ofs + 8 < Ptrofs.modulus ->
  mapsto sh tulong (Vptr b ofs) (Vlong (Int64.repr w)) |-- u64_bytes_at sh w (Vptr b ofs).
Proof.
  intros sh w b ofs Hr Hsz.
  unfold mapsto, u64_bytes_at.
  change (access_mode tulong) with (By_value Mint64).
  change (type_is_volatile tulong) with false. cbv beta iota.
  destruct (readable_share_dec sh) as [_|Hn]; [|contradiction].
  apply orp_left.
  - apply andp_left2. constructor.
    intros m [bl [[Hlen [Hdec _]] H]].
    exists bl. split; [|exact H]. split; [exact Hlen|]. split; [exact Hdec|exact Hsz].
  - apply derives_extract_prop. intro H. discriminate H.
Qed.

(** Such memory at an address that is a multiple of 8 is a uint64_t. *)
Lemma u64_bytes_at_mapsto : forall sh w b ofs,
  (8 | Ptrofs.unsigned ofs) ->
  u64_bytes_at sh w (Vptr b ofs) |-- mapsto sh tulong (Vptr b ofs) (Vlong (Int64.repr w)).
Proof.
  intros sh w b ofs Hal.
  unfold mapsto, u64_bytes_at.
  change (access_mode tulong) with (By_value Mint64).
  change (type_is_volatile tulong) with false. cbv beta iota.
  destruct (readable_share_dec sh) as [Hr|Hn]; [|apply FF_left].
  apply orp_right1. apply andp_right; [apply prop_right; exact I|].
  constructor.
  intros m [bl [[Hlen [Hdec Hsz]] H]].
  exists bl. split; [|exact H]. split; [exact Hlen|]. split; [exact Hdec|].
  split; [|exact Hal]. simpl in Hsz |- *. lia.
Qed.

(** It is memory. *)
#[local] Transparent memory_block.
Lemma u64_bytes_at_memory_block : forall sh w p, u64_bytes_at sh w p |-- memory_block sh 8 p.
Proof.
  intros sh w p. unfold u64_bytes_at, memory_block.
  destruct p as [| | | | |b ofs]; try apply FF_left.
  destruct (readable_share_dec sh) as [Hr|Hn]; [|apply FF_left].
  change (Z.to_nat 8) with 8%nat.
  constructor.
  intros m [bl [[Hlen [Hdec Hsz]] H]].
  change (size_chunk Mint64) with 8 in *.
  split; [exact Hsz|].
  pose proof (Ptrofs.unsigned_range ofs) as Hofs.
  rewrite mapsto_memory_block.memory_block'_eq by (change (Z.of_nat 8) with 8; lia).
  unfold mapsto_memory_block.memory_block'_alt.
  destruct (readable_share_dec sh) as [_|Hn]; [|contradiction].
  intro l. specialize (H l).
  unfold res_predicates.jam in *. hnf in H |- *.
  change (Z.of_nat 8) with 8.
  destruct (adr_range_dec (b, Ptrofs.unsigned ofs) 8 l); [|exact H].
  exists (nth (Z.to_nat (snd l - Ptrofs.unsigned ofs)) bl Undef). exact H.
Qed.
#[local] Opaque memory_block.

Lemma u64_bytes_at_isptr : forall sh w p, u64_bytes_at sh w p |-- !! isptr p.
Proof.
  intros. unfold u64_bytes_at. destruct p; try apply FF_left. apply prop_right. exact I.
Qed.

(** The same for [data_at]. *)
Lemma data_at_u64_bytes_at : forall sh w p, readable_share sh ->
  data_at sh tulong (Vlong (Int64.repr w)) p |-- u64_bytes_at sh w p.
Proof.
  intros sh w p Hr.
  assert_PROP (field_compatible tulong [] p) as FC by entailer!.
  erewrite <- (mapsto_data_at' sh tulong (Vlong (Int64.repr w)))
    by (try reflexivity; try exact FC; apply JMeq_refl).
  destruct FC as (Hp & _ & Hs & _).
  destruct p; try contradiction.
  apply mapsto_u64_bytes_at; [exact Hr|].
  simpl in Hs. lia.
Qed.

Lemma u64_bytes_at_data_at : forall sh w p, field_compatible tulong [] p ->
  u64_bytes_at sh w p |-- data_at sh tulong (Vlong (Int64.repr w)) p.
Proof.
  intros sh w p FC.
  erewrite <- (mapsto_data_at' sh tulong (Vlong (Int64.repr w)))
    by (try reflexivity; try exact FC; apply JMeq_refl).
  destruct FC as (Hp & _ & _ & Ha & _).
  destruct p; try contradiction.
  apply u64_bytes_at_mapsto.
  simpl in Ha. eapply align_compatible_rec_by_value_inv in Ha; [|reflexivity]. exact Ha.
Qed.

(** ** A sequence of values *)

(** The values [ws] one after the other from [p] on: [Znth i ws] is at [offset_val (8 * i) p]
    ([u64s_bytes_at_Znth]). The empty sequence is no memory at a pointer, like
    [memory_block sh 0 p]. *)
Fixpoint u64s_bytes_at (sh : share) (ws : list Z) (p : val) : mpred :=
  match ws with
  | [] => !! isptr p && emp
  | w :: ws' => (u64_bytes_at sh w p * u64s_bytes_at sh ws' (offset_val 8 p))%logic
  end.

Lemma u64s_bytes_at_isptr : forall sh ws p, u64s_bytes_at sh ws p |-- !! isptr p.
Proof.
  intros. destruct ws; simpl.
  - apply andp_left1. apply derives_refl.
  - sep_apply (u64_bytes_at_isptr sh z p). Intros. apply prop_right. assumption.
Qed.

#[export] Hint Resolve u64s_bytes_at_isptr : saturate_local.

Lemma u64s_bytes_at_app : forall sh l1 l2 p,
  u64s_bytes_at sh (l1 ++ l2) p =
  (u64s_bytes_at sh l1 p * u64s_bytes_at sh l2 (offset_val (8 * Zlength l1) p))%logic.
Proof.
  induction l1 as [|a l1 IH]; intros l2 p.
  - change (8 * Zlength (@nil Z)) with 0. cbn [app u64s_bytes_at].
    apply pred_ext.
    + sep_apply (u64s_bytes_at_isptr sh l2 p). Intros.
      rewrite isptr_offset_val_zero by assumption. entailer!.
    + Intros. rewrite isptr_offset_val_zero by assumption. cancel.
  - cbn [app u64s_bytes_at]. rewrite IH, sepcon_assoc, offset_offset_val.
    replace (8 + 8 * Zlength l1) with (8 * Zlength (a :: l1)) by (rewrite Zlength_cons; lia).
    reflexivity.
Qed.

(** An array of uint64_t with at least one element is its first element and the rest. *)
Lemma u64s_array_cons : forall sh a ws p,
  field_compatible (tarray tulong (Zlength (a :: ws))) [] p ->
  data_at sh (tarray tulong (Zlength (a :: ws))) (u64s (a :: ws)) p =
  (data_at sh tulong (Vlong (Int64.repr a)) p *
   data_at sh (tarray tulong (Zlength ws)) (u64s ws) (offset_val 8 p))%logic.
Proof.
  intros sh a ws p FC.
  pose proof (Zlength_nonneg ws) as Hlen.
  rewrite (split2_data_at_Tarray sh tulong (Zlength (a :: ws)) 1
             (u64s (a :: ws)) (u64s (a :: ws)) [Vlong (Int64.repr a)] (u64s ws) p);
    [ | rewrite Zlength_cons; lia | unfold u64s; rewrite !Zlength_map; lia
      | rewrite sublist_same;
        [reflexivity | reflexivity | unfold u64s; rewrite !Zlength_map; reflexivity]
      | reflexivity
      | change (u64s (a :: ws)) with (Vlong (Int64.repr a) :: u64s ws);
        rewrite sublist_1_cons, sublist_same;
        [reflexivity | reflexivity | unfold u64s; rewrite !Zlength_map, Zlength_cons; lia] ].
  assert (E : field_address0 (Tarray tulong (Zlength (a :: ws)) noattr) [ArraySubsc 1] p =
              offset_val 8 p)
    by (apply (arr_field_address0 tulong _ p 1 FC); rewrite Zlength_cons; lia).
  rewrite E.
  replace (Zlength (a :: ws) - 1) with (Zlength ws) by (rewrite Zlength_cons; lia).
  change (Tarray tulong 1 noattr) with (tarray tulong 1).
  rewrite (data_at_singleton_array_eq sh tulong (Vlong (Int64.repr a))) by reflexivity.
  reflexivity.
Qed.

(** Where the array can be, its first element and the rest can be. *)
Lemma u64s_array_cons_compatible : forall (a : Z) ws p,
  field_compatible (tarray tulong (Zlength (a :: ws))) [] p ->
  field_compatible tulong [] p /\
  field_compatible (tarray tulong (Zlength ws)) [] (offset_val 8 p).
Proof.
  intros a ws p FC.
  pose proof (Zlength_nonneg ws) as Hlen.
  split.
  - destruct FC as (Hp & Hc & Hs & Ha & Hl).
    destruct p; try contradiction.
    split; [exact I|]. split; [reflexivity|]. split; [|split; [|exact I]].
    + simpl in Hs |- *. rewrite Zlength_cons, Z.max_r in Hs by lia. lia.
    + simpl in Ha |- *.
      pose proof (align_compatible_rec_Tarray_inv _ _ _ _ _ Ha 0
                    ltac:(rewrite Zlength_cons; lia)) as Ha0.
      rewrite Z.mul_0_r, Z.add_0_r in Ha0. exact Ha0.
  - pose proof FC as FC'.
    apply (field_compatible_Tarray_split tulong 1 (Zlength (a :: ws))) in FC';
      [|rewrite Zlength_cons; lia].
    destruct FC' as [_ FC2].
    rewrite (arr_field_address0 tulong _ p 1 FC) in FC2 by (rewrite Zlength_cons; lia).
    replace (Zlength (a :: ws) - 1) with (Zlength ws) in FC2 by (rewrite Zlength_cons; lia).
    exact FC2.
Qed.

(** (L1) An array of uint64_t is such memory. *)
Lemma data_at_u64s_bytes_at : forall sh ws p, readable_share sh ->
  data_at sh (tarray tulong (Zlength ws)) (u64s ws) p |-- u64s_bytes_at sh ws p.
Proof.
  intros sh ws p Hr. revert p.
  induction ws as [|a ws IH]; intros p.
  - cbn [u64s_bytes_at]. assert_PROP (isptr p) as Hp by entailer!.
    change (Zlength (@nil Z)) with 0. change (u64s []) with (@nil val).
    rewrite data_at_zero_array_eq by (reflexivity || assumption).
    apply andp_right; [apply prop_right; exact Hp | apply derives_refl].
  - assert_PROP (field_compatible (tarray tulong (Zlength (a :: ws))) [] p) as FC by entailer!.
    rewrite (u64s_array_cons sh a ws p FC). cbn [u64s_bytes_at].
    apply sepcon_derives; [apply data_at_u64_bytes_at; exact Hr | apply IH].
Qed.

(** (L2) Such memory at an address where an array of uint64_t can be is the array. *)
Lemma u64s_bytes_at_data_at : forall sh ws p,
  field_compatible (tarray tulong (Zlength ws)) [] p ->
  u64s_bytes_at sh ws p |-- data_at sh (tarray tulong (Zlength ws)) (u64s ws) p.
Proof.
  intros sh ws. induction ws as [|a ws IH]; intros p FC.
  - cbn [u64s_bytes_at]. Intros.
    rewrite data_at_zero_array_eq by (reflexivity || assumption). apply derives_refl.
  - rewrite (u64s_array_cons sh a ws p FC). cbn [u64s_bytes_at].
    destruct (u64s_array_cons_compatible a ws p FC) as [FC1 FC2].
    apply sepcon_derives; [apply u64_bytes_at_data_at; exact FC1 | apply IH; exact FC2].
Qed.

(** (L3) It is memory. *)
Lemma u64s_bytes_at_memory_block : forall sh ws p,
  u64s_bytes_at sh ws p |-- memory_block sh (8 * Zlength ws) p.
Proof.
  intros sh ws. induction ws as [|a ws IH]; intros p.
  - cbn [u64s_bytes_at]. change (8 * Zlength (@nil Z)) with 0.
    rewrite memory_block_zero. apply derives_refl.
  - cbn [u64s_bytes_at].
    sep_apply (IH (offset_val 8 p)). sep_apply (u64_bytes_at_memory_block sh a p).
    pose proof (Zlength_nonneg ws) as Hlen.
    destruct p as [| | | | |b ofs];
      try (unfold memory_block at 1; rewrite FF_sepcon; apply FF_left).
    unfold offset_val.
    assert_PROP (Ptrofs.unsigned ofs + 8 < Ptrofs.modulus) as H1
      by (unfold memory_block at 1; entailer!).
    assert_PROP (Ptrofs.unsigned (Ptrofs.add ofs (Ptrofs.repr 8)) + 8 * Zlength ws
                 < Ptrofs.modulus) as H2
      by (unfold memory_block at 2; entailer!).
    pose proof (Ptrofs.unsigned_range ofs) as Hofs.
    assert (E : Ptrofs.add ofs (Ptrofs.repr 8) = Ptrofs.repr (Ptrofs.unsigned ofs + 8))
      by (unfold Ptrofs.add; rewrite (Ptrofs.unsigned_repr 8) by rep_lia; reflexivity).
    rewrite E in *. rewrite Ptrofs.unsigned_repr in H2 by rep_lia.
    rewrite <- (Ptrofs.repr_unsigned ofs) at 1 3.
    replace (8 * Zlength (a :: ws)) with (8 + 8 * Zlength ws) by (rewrite Zlength_cons; lia).
    rewrite (memory_block_split sh b (Ptrofs.unsigned ofs) 8 (8 * Zlength ws)) by lia.
    apply derives_refl.
Qed.

(** The element [i] of the sequence. *)
Lemma u64s_bytes_at_Znth : forall sh ws p i, 0 <= i < Zlength ws ->
  u64s_bytes_at sh ws p |-- (u64_bytes_at sh (Znth i ws) (offset_val (8 * i) p) * TT)%logic.
Proof.
  intros sh ws p i Hi.
  rewrite <- (sublist_same 0 (Zlength ws) ws) at 1 by reflexivity.
  rewrite (sublist_split 0 i (Zlength ws)) by lia.
  rewrite (sublist_split i (i + 1) (Zlength ws)) by lia.
  rewrite (sublist_len_1 i) by lia.
  rewrite !u64s_bytes_at_app. rewrite Zlength_sublist by lia. rewrite Z.sub_0_r.
  cbn [u64s_bytes_at]. cancel.
Qed.
