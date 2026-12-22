(** Arrays of uint32_t as memory values.

    What the proofs assume of memcpy is that it copies memory values ([memcpy_memvals_spec] of
    by_memvals.v, with [memvals_at sh bl p]: the list [bl] of memory values of CompCert's memory
    model at [p]). To verify a memcpy from one array of uint32_t to another one with it, the
    source has to be memory values, and the memory values at the destination have to be an
    array of uint32_t again. This file has the two steps:

    - an array of uint32_t with the values [ws] is memory values [bl] that decode to them,
      four for each value ([data_at_u32s_memvals], with [u32s_decode ws bl]);
    - memory values that decode to [ws] are an array of uint32_t with these values, at an
      address where such an array can be ([memvals_data_at_u32s]).

    What Verifiable C knows about a uint32_t in memory ([data_at sh tuint (Vint w) p], which is
    [address_mapsto Mint32 (Vint w) sh (b, ofs)] of VST.veric.res_predicates) is: four memory
    values that decode to [w] with the chunk [Mint32], at an address that is a multiple of 4.
    Without the condition on the address this is [memvals_at] of four memory values that decode
    to [w], so there is no predicate of its own for it here (by_bytes.v has one for 64-bit
    values, [u64_bytes_at], which is the same by [u64_bytes_at_memvals]). The memory values
    that decode to an integer with [Mint32] are bytes ([decode_val_Mint32_bytes]): where
    pointers have 64 bits, the fragments of a value decode to [Vundef] with this chunk. This is
    different for [Mint64] (see by_bytes.v), and the lemmas here do not need it.

    Nothing is assumed in this file. *)
Require Import fv521.base fv521.by_bytes fv521.by_memvals.

(** ** One value *)

(** A uint32_t is four memory values that decode to it. *)
Lemma mapsto_u32_memvals : forall sh w b ofs,
  readable_share sh ->
  Ptrofs.unsigned ofs + 4 < Ptrofs.modulus ->
  mapsto sh tuint (Vptr b ofs) (Vint (Int.repr w))
  |-- EX bl : list memval,
      !! (Zlength bl = 4 /\ decode_val Mint32 bl = Vint (Int.repr w)) &&
      memvals_at sh bl (Vptr b ofs).
Proof.
  intros sh w b ofs Hr Hsz.
  unfold mapsto, memvals_at.
  change (access_mode tuint) with (By_value Mint32).
  change (type_is_volatile tuint) with false. cbv beta iota.
  destruct (readable_share_dec sh) as [_|Hn]; [|contradiction].
  apply orp_left.
  - apply andp_left2. constructor.
    intros m [bl [[Hlen [Hdec _]] H]].
    assert (Hl : Zlength bl = 4) by (rewrite Zlength_correct, Hlen; reflexivity).
    change (size_chunk Mint32) with 4 in H.
    exists bl. split; [split; assumption|]. rewrite Hl. split; [exact Hsz | exact H].
  - apply derives_extract_prop. intro H. discriminate H.
Qed.

(** Four memory values that decode to it, at an address that is a multiple of 4, are a
    uint32_t. *)
Lemma memvals_mapsto_u32 : forall sh w bl b ofs,
  Zlength bl = 4 -> decode_val Mint32 bl = Vint (Int.repr w) ->
  (4 | Ptrofs.unsigned ofs) ->
  memvals_at sh bl (Vptr b ofs) |-- mapsto sh tuint (Vptr b ofs) (Vint (Int.repr w)).
Proof.
  intros sh w bl b ofs Hl Hdec Hal.
  unfold mapsto, memvals_at.
  change (access_mode tuint) with (By_value Mint32).
  change (type_is_volatile tuint) with false. cbv beta iota.
  destruct (readable_share_dec sh) as [Hr|Hn]; [|apply FF_left].
  apply orp_right1. apply andp_right; [apply prop_right; exact I|].
  rewrite Hl. constructor.
  intros m [Hsz H].
  assert (Hsz' : Ptrofs.unsigned ofs + 4 < Ptrofs.modulus) by exact Hsz.
  exists bl. split; [|exact H]. split; [|split; [exact Hdec | split; [|exact Hal]]].
  - rewrite Zlength_correct in Hl. change (size_chunk_nat Mint32) with 4%nat. lia.
  - change (Ptrofs.unsigned ofs + 4 <= Ptrofs.modulus). lia.
Qed.

(** The same for [data_at]. *)
Lemma data_at_u32_memvals : forall sh w p, readable_share sh ->
  data_at sh tuint (Vint (Int.repr w)) p
  |-- EX bl : list memval,
      !! (Zlength bl = 4 /\ decode_val Mint32 bl = Vint (Int.repr w)) && memvals_at sh bl p.
Proof.
  intros sh w p Hr.
  assert_PROP (field_compatible tuint [] p) as FC by entailer!.
  erewrite <- (mapsto_data_at' sh tuint (Vint (Int.repr w)))
    by (try reflexivity; try exact FC; apply JMeq_refl).
  destruct FC as (Hp & _ & Hs & _).
  destruct p; try contradiction.
  apply mapsto_u32_memvals; [exact Hr|].
  simpl in Hs. lia.
Qed.

Lemma memvals_data_at_u32 : forall sh w bl p,
  Zlength bl = 4 -> decode_val Mint32 bl = Vint (Int.repr w) ->
  field_compatible tuint [] p ->
  memvals_at sh bl p |-- data_at sh tuint (Vint (Int.repr w)) p.
Proof.
  intros sh w bl p Hl Hdec FC.
  erewrite <- (mapsto_data_at' sh tuint (Vint (Int.repr w)))
    by (try reflexivity; try exact FC; apply JMeq_refl).
  destruct FC as (Hp & _ & _ & Ha & _).
  destruct p; try contradiction.
  apply memvals_mapsto_u32; [exact Hl | exact Hdec |].
  simpl in Ha. eapply align_compatible_rec_by_value_inv in Ha; [|reflexivity]. exact Ha.
Qed.

(** Memory values that decode to an integer with [Mint32] are bytes: pointers have 64 bits, so
    the fragments of a value decode to [Vundef] with this chunk. *)
Lemma decode_val_Mint32_bytes : forall bl w,
  decode_val Mint32 bl = Vint w -> exists bs, proj_bytes bl = Some bs.
Proof.
  intros bl w H. unfold decode_val in H.
  destruct (proj_bytes bl) as [bs|]; [exists bs; reflexivity|].
  change Archi.ptr64 with true in H. discriminate H.
Qed.

(** ** An array *)

(** An array of uint32_t with at least one element is its first element and the rest. *)
Lemma u32s_array_cons : forall sh a ws p,
  field_compatible (tarray tuint (Zlength (a :: ws))) [] p ->
  data_at sh (tarray tuint (Zlength (a :: ws))) (map Vint (map Int.repr (a :: ws))) p =
  (data_at sh tuint (Vint (Int.repr a)) p *
   data_at sh (tarray tuint (Zlength ws)) (map Vint (map Int.repr ws)) (offset_val 4 p))%logic.
Proof.
  intros sh a ws p FC.
  pose proof (Zlength_nonneg ws) as Hlen.
  assert (Hc : Zlength (a :: ws) = Zlength ws + 1) by apply Zlength_cons.
  assert (Hm : Zlength (map Vint (map Int.repr ws)) = Zlength ws)
    by (rewrite !Zlength_map; reflexivity).
  assert (Hmc : Zlength (map Vint (map Int.repr (a :: ws))) = Zlength (a :: ws))
    by (rewrite !Zlength_map; reflexivity).
  rewrite (split2_data_at_Tarray sh tuint (Zlength (a :: ws)) 1
             (map Vint (map Int.repr (a :: ws))) (map Vint (map Int.repr (a :: ws)))
             [Vint (Int.repr a)] (map Vint (map Int.repr ws)) p);
    [ | lia | exact (Z.eq_le_incl _ _ (eq_sym Hmc))
      | rewrite sublist_same; [reflexivity | reflexivity | symmetry; exact Hmc]
      | reflexivity
      | change (map Vint (map Int.repr (a :: ws)))
          with (Vint (Int.repr a) :: map Vint (map Int.repr ws));
        rewrite sublist_1_cons, sublist_same;
        [reflexivity | reflexivity | transitivity (Zlength ws); [lia | symmetry; exact Hm]] ].
  assert (E : field_address0 (Tarray tuint (Zlength (a :: ws)) noattr) [ArraySubsc 1] p =
              offset_val 4 p)
    by (apply (arr_field_address0 tuint _ p 1 FC); lia).
  rewrite E.
  replace (Zlength (a :: ws) - 1) with (Zlength ws) by lia.
  change (Tarray tuint 1 noattr) with (tarray tuint 1).
  rewrite (data_at_singleton_array_eq sh tuint (Vint (Int.repr a))) by reflexivity.
  reflexivity.
Qed.

(** Where the array can be, its first element and the rest can be. *)
Lemma u32s_array_cons_compatible : forall (a : Z) ws p,
  field_compatible (tarray tuint (Zlength (a :: ws))) [] p ->
  field_compatible tuint [] p /\
  field_compatible (tarray tuint (Zlength ws)) [] (offset_val 4 p).
Proof.
  intros a ws p FC.
  pose proof (Zlength_nonneg ws) as Hlen.
  assert (Hc : Zlength (a :: ws) = Zlength ws + 1) by apply Zlength_cons.
  assert (H0 : 0 <= 0 < Zlength (a :: ws)) by lia.
  assert (H1 : 0 <= 1 <= Zlength (a :: ws)) by lia.
  split.
  - destruct FC as (Hp & Hc' & Hs & Ha & Hl).
    destruct p; try contradiction.
    split; [exact I|]. split; [reflexivity|]. split; [|split; [|exact I]].
    + simpl in Hs |- *. rewrite Hc, Z.max_r in Hs by lia. lia.
    + simpl in Ha |- *.
      pose proof (align_compatible_rec_Tarray_inv _ _ _ _ _ Ha 0 H0) as Ha0.
      rewrite Z.mul_0_r, Z.add_0_r in Ha0. exact Ha0.
  - pose proof FC as FC'.
    apply (field_compatible_Tarray_split tuint 1 (Zlength (a :: ws))) in FC'; [|exact H1].
    destruct FC' as [_ FC2].
    rewrite (arr_field_address0 tuint _ p 1 FC) in FC2 by exact H1.
    replace (Zlength (a :: ws) - 1) with (Zlength ws) in FC2 by lia.
    exact FC2.
Qed.

(** [bl] is four memory values for each value of [ws], which decode to it. *)
Fixpoint u32s_decode (ws : list Z) (bl : list memval) : Prop :=
  match ws with
  | [] => bl = []
  | w :: ws' =>
      exists bl1 bl2, bl = bl1 ++ bl2 /\ Zlength bl1 = 4 /\
        decode_val Mint32 bl1 = Vint (Int.repr w) /\ u32s_decode ws' bl2
  end.

Lemma u32s_decode_Zlength : forall ws bl, u32s_decode ws bl -> Zlength bl = 4 * Zlength ws.
Proof.
  induction ws as [|w ws IH]; intros bl H.
  - cbn in H. subst bl. reflexivity.
  - destruct H as (bl1 & bl2 & -> & Hl & _ & H).
    rewrite Zlength_app, Zlength_cons, Hl, (IH bl2 H). lia.
Qed.

(** An array of uint32_t is memory values that decode to its elements ... *)
Lemma data_at_u32s_memvals : forall sh ws p, readable_share sh ->
  data_at sh (tarray tuint (Zlength ws)) (map Vint (map Int.repr ws)) p
  |-- EX bl : list memval, !! u32s_decode ws bl && memvals_at sh bl p.
Proof.
  intros sh ws p Hr. revert p.
  induction ws as [|a ws IH]; intros p.
  - assert_PROP (isptr p) as Hp by entailer!.
    change (Zlength (@nil Z)) with 0. change (map Vint (map Int.repr [])) with (@nil val).
    rewrite data_at_zero_array_eq by (reflexivity || assumption).
    Exists (@nil memval). rewrite memvals_at_nil by exact Hr.
    apply andp_right; [apply prop_right; reflexivity|].
    apply andp_right; [apply prop_right; exact Hp | apply derives_refl].
  - assert_PROP (field_compatible (tarray tuint (Zlength (a :: ws))) [] p) as FC by entailer!.
    rewrite (u32s_array_cons sh a ws p FC).
    eapply derives_trans;
      [apply sepcon_derives; [apply data_at_u32_memvals; exact Hr | apply IH]|].
    Intros bl1 bl2.
    Exists (bl1 ++ bl2). rewrite memvals_at_app.
    match goal with H : Zlength bl1 = 4 |- _ => rewrite H end.
    apply andp_right; [apply prop_right | apply derives_refl].
    exists bl1, bl2. auto.
Qed.

(** ... and memory values that decode to them are the array, at a pointer that is aligned
    for it. *)
Lemma memvals_data_at_u32s : forall sh ws bl p, readable_share sh -> u32s_decode ws bl ->
  field_compatible (tarray tuint (Zlength ws)) [] p ->
  memvals_at sh bl p |-- data_at sh (tarray tuint (Zlength ws)) (map Vint (map Int.repr ws)) p.
Proof.
  intros sh ws bl p Hr. revert bl p.
  induction ws as [|a ws IH]; intros bl p H FC.
  - cbn in H. subst bl. rewrite memvals_at_nil by exact Hr.
    apply derives_extract_prop; intro Hp.
    change (Zlength (@nil Z)) with 0. change (map Vint (map Int.repr [])) with (@nil val).
    rewrite data_at_zero_array_eq by (reflexivity || assumption). apply derives_refl.
  - destruct H as (bl1 & bl2 & -> & Hl & Hd & H).
    rewrite memvals_at_app, Hl.
    rewrite (u32s_array_cons sh a ws p FC).
    destruct (u32s_array_cons_compatible a ws p FC) as [FC1 FC2].
    apply sepcon_derives;
      [apply memvals_data_at_u32; assumption | apply IH; assumption].
Qed.

(** ** memcpy between arrays of uint32_t *)

(** What a call of memcpy does that copies an array of uint32_t to memory where such an array
    can be. *)
Definition memcpy_u32s_spec :=
 DECLARE _memcpy
 WITH p : val, q : val, shp : share, shq : share, ws : list Z
 PRE [ tptr tvoid, tptr tvoid, tulong ]
   PROP (writable_share shp; readable_share shq; 0 < Zlength ws;
         4 * Zlength ws <= Int64.max_unsigned;
         field_compatible (tarray tuint (Zlength ws)) [] p)
   PARAMS (p; q; Vlong (Int64.repr (4 * Zlength ws)))
   SEP (memory_block shp (4 * Zlength ws) p;
        data_at shq (tarray tuint (Zlength ws)) (map Vint (map Int.repr ws)) q)
 POST [ tptr tvoid ]
   PROP () RETURN (p)
   SEP (data_at shp (tarray tuint (Zlength ws)) (map Vint (map Int.repr ws)) p;
        data_at shq (tarray tuint (Zlength ws)) (map Vint (map Int.repr ws)) q).

Lemma memcpy_u32s_sub : funspec_sub (snd memcpy_memvals_spec) (snd memcpy_u32s_spec).
Proof.
  do_funspec_sub.
  destruct w as [[[[p q] shp] shq] ws]. cbn [fst snd] in *.
  Intros. rewrite TT_andp.
  assert (Hrp : readable_share shp) by (apply writable_readable_share; assumption).
  assert (Hrq : readable_share shq) by assumption.
  assert (FCp : field_compatible (tarray tuint (Zlength ws)) [] p) by assumption.
  assert_PROP (field_compatible (tarray tuint (Zlength ws)) [] q) as FCq by entailer!.
  sep_apply (data_at_u32s_memvals shq ws q Hrq). Intros bl.
  match goal with Hd : u32s_decode ws bl |- _ =>
    pose proof (u32s_decode_Zlength _ _ Hd) as Hl; rename Hd into Hdec end.
  Exists (p, q, shp, shq, bl) emp. cbn [fst snd]. rewrite Hl.
  apply andp_right.
  - entailer!.
  - apply prop_right. intro rho'. apply andp_left2.
    rewrite emp_sepcon, !TT_andp, sepcon_emp.
    apply andp_derives; [apply derives_refl|].
    apply sepcon_derives; apply memvals_data_at_u32s; assumption.
Qed.

(** The destination before the call: an array of uint32_t without values is memory. *)
Lemma u32s_memory_block : forall sh n p, 0 <= n ->
  data_at_ sh (tarray tuint n) p |-- memory_block sh (4 * n) p.
Proof.
  intros sh n p Hn. rewrite data_at__memory_block. apply andp_left2.
  replace (sizeof (tarray tuint n)) with (4 * n) by (simpl; rewrite Z.max_r by lia; lia).
  apply derives_refl.
Qed.

Print Assumptions data_at_u32s_memvals.
Print Assumptions memvals_data_at_u32s.
Print Assumptions memcpy_u32s_sub.
