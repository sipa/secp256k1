(** What the proofs assume of memcpy: it copies memory values ([memcpy_memvals_spec]).

    This is the only assumption about memcpy. [memvals_at sh bl p] is the list [bl] of memory
    values of CompCert's memory model at [p], with no condition on what they are.

    Everything else here is proved. A sequence of 64-bit values at any alignment
    ([u64s_bytes_at] of by_bytes.v) is memory values that decode to them
    ([u64s_bytes_at_memvals], [memvals_u64s_bytes_at]), so the specification that the calls are
    verified with ([memcpy_spec] of spec_libc.v) follows from the assumed one
    ([memcpy_spec_sub]). *)
Require Import fv521.base fv521.spec_libc.
Require VST.veric.res_predicates.

(** The memory values [bl] at [p]. *)
Definition memvals_at (sh : share) (bl : list memval) (p : val) : mpred :=
  match p with
  | Vptr b ofs =>
      if readable_share_dec sh then
        !! (Ptrofs.unsigned ofs + Zlength bl < Ptrofs.modulus) &&
        allp (res_predicates.jam
                (adr_range_dec (b, Ptrofs.unsigned ofs) (Zlength bl))
                (fun loc =>
                   res_predicates.yesat compcert_rmaps.RML.R.NoneP
                     (compcert_rmaps.VAL
                        (nth (Z.to_nat (snd loc - Ptrofs.unsigned ofs)) bl Undef)) sh loc)
                res_predicates.noat)
      else FF
  | _ => FF
  end.

Lemma memvals_at_isptr : forall sh bl p, memvals_at sh bl p |-- !! isptr p.
Proof.
  intros. unfold memvals_at. destruct p; try apply FF_left. apply prop_right. exact I.
Qed.

(** ** One 64-bit value is eight memory values that decode to it *)

Lemma u64_bytes_at_memvals : forall sh w p,
  u64_bytes_at sh w p =
  EX bl : list memval,
  !! (Zlength bl = 8 /\ decode_val Mint64 bl = Vlong (Int64.repr w)) && memvals_at sh bl p.
Proof.
  intros sh w p. unfold u64_bytes_at, memvals_at.
  destruct p as [| | | | |b ofs];
    try (apply pred_ext; [apply FF_left | apply exp_left; intro; apply andp_left2; apply FF_left]).
  destruct (readable_share_dec sh) as [Hr|Hn];
    [|apply pred_ext; [apply FF_left | apply exp_left; intro; apply andp_left2; apply FF_left]].
  change (size_chunk Mint64) with 8.
  apply pred_ext; constructor.
  - intros m [bl [[Hlen [Hdec Hsz]] H]].
    assert (Hl : Zlength bl = 8) by (rewrite Zlength_correct, Hlen; reflexivity).
    exists bl. split; [split; assumption|]. rewrite Hl. split; assumption.
  - intros m [bl [[Hl Hdec] [Hsz H]]].
    rewrite Hl in *.
    exists bl. split; [|exact H]. split; [|split; assumption].
    rewrite Zlength_correct in Hl. change (size_chunk_nat Mint64) with 8%nat. lia.
Qed.

(** ** Memory values one after the other *)

Lemma memvals_range_split : forall sh b ofs bl1 bl2,
  allp (res_predicates.jam
          (adr_range_dec (b, ofs) (Zlength bl1 + Zlength bl2))
          (fun loc =>
             res_predicates.yesat compcert_rmaps.RML.R.NoneP
               (compcert_rmaps.VAL (nth (Z.to_nat (snd loc - ofs)) (bl1 ++ bl2) Undef)) sh loc)
          res_predicates.noat) =
  (allp (res_predicates.jam
           (adr_range_dec (b, ofs) (Zlength bl1))
           (fun loc =>
              res_predicates.yesat compcert_rmaps.RML.R.NoneP
                (compcert_rmaps.VAL (nth (Z.to_nat (snd loc - ofs)) bl1 Undef)) sh loc)
           res_predicates.noat) *
   allp (res_predicates.jam
           (adr_range_dec (b, ofs + Zlength bl1) (Zlength bl2))
           (fun loc =>
              res_predicates.yesat compcert_rmaps.RML.R.NoneP
                (compcert_rmaps.VAL
                   (nth (Z.to_nat (snd loc - (ofs + Zlength bl1))) bl2 Undef)) sh loc)
           res_predicates.noat))%logic.
Proof.
  intros sh b ofs bl1 bl2.
  pose proof (Zlength_nonneg bl1) as H1. pose proof (Zlength_nonneg bl2) as H2.
  apply res_predicates.allp_jam_split2.
  - eexists.
    apply (res_predicates.is_resource_pred_YES_VAL' sh
             (fun l => nth (Z.to_nat (snd l - ofs)) (bl1 ++ bl2) Undef)).
  - eexists.
    apply (res_predicates.is_resource_pred_YES_VAL' sh
             (fun l => nth (Z.to_nat (snd l - ofs)) bl1 Undef)).
  - eexists.
    apply (res_predicates.is_resource_pred_YES_VAL' sh
             (fun l => nth (Z.to_nat (snd l - (ofs + Zlength bl1))) bl2 Undef)).
  - split; intros [b' z]; unfold adr_range.
    + assert (ofs <= z < ofs + (Zlength bl1 + Zlength bl2) <->
              ofs <= z < ofs + Zlength bl1 \/
              ofs + Zlength bl1 <= z < ofs + Zlength bl1 + Zlength bl2) by lia.
      tauto.
    + lia.
  - intros [b' z] [_ Hz]. cbn [snd]. rewrite app_nth1; [reflexivity|].
    rewrite Zlength_correct in Hz. lia.
  - intros [b' z] [_ Hz]. cbn [snd]. rewrite Zlength_correct in Hz, H1.
    rewrite app_nth2 by lia. do 3 f_equal. rewrite Zlength_correct. lia.
  - intros l m sh0 k _ Hp Hk. simpl in Hp.
    destruct (compcert_rmaps.RML.R.resource_at m l); try solve [inversion Hk; simpl; auto].
    destruct Hp as [? Hp]. inversion Hp; subst. inversion Hk; subst. auto.
Qed.

Lemma memvals_at_app : forall sh bl1 bl2 p,
  memvals_at sh (bl1 ++ bl2) p =
  (memvals_at sh bl1 p * memvals_at sh bl2 (offset_val (Zlength bl1) p))%logic.
Proof.
  intros sh bl1 bl2 p. unfold memvals_at, offset_val.
  destruct p as [| | | | |b ofs]; try (rewrite FF_sepcon; reflexivity).
  destruct (readable_share_dec sh) as [Hr|Hn]; [|rewrite FF_sepcon; reflexivity].
  pose proof (Zlength_nonneg bl1) as H1. pose proof (Zlength_nonneg bl2) as H2.
  pose proof (Ptrofs.unsigned_range ofs) as Hofs.
  rewrite Zlength_app, memvals_range_split.
  assert (E : Ptrofs.unsigned ofs + Zlength bl1 < Ptrofs.modulus ->
              Ptrofs.unsigned (Ptrofs.add ofs (Ptrofs.repr (Zlength bl1))) =
              Ptrofs.unsigned ofs + Zlength bl1).
  { intro. unfold Ptrofs.add. rewrite (Ptrofs.unsigned_repr (Zlength bl1)) by rep_lia.
    rewrite Ptrofs.unsigned_repr by rep_lia. reflexivity. }
  rewrite sepcon_andp_prop', sepcon_andp_prop.
  apply pred_ext.
  - apply derives_extract_prop; intro Hsz. rewrite E by lia.
    rewrite !prop_true_andp by lia. apply derives_refl.
  - apply derives_extract_prop; intro Hs1. apply derives_extract_prop; intro Hs2.
    rewrite E in * by lia. rewrite prop_true_andp by lia. apply derives_refl.
Qed.

(** No memory values are no memory. *)
Lemma memvals_at_nil : forall sh p, readable_share sh ->
  memvals_at sh [] p = !! isptr p && emp.
Proof.
  intros sh p Hr. unfold memvals_at.
  destruct p as [| | | | |b ofs];
    try (apply pred_ext; [apply FF_left | apply derives_extract_prop; intros []]).
  destruct (readable_share_dec sh) as [_|Hn]; [|contradiction].
  change (Zlength (@nil memval)) with 0.
  pose proof (Ptrofs.unsigned_range ofs) as Hofs.
  rewrite !prop_true_andp by (exact I || lia).
  rewrite res_predicates.jam_vacuous by (intros [b' z] [_ Hz]; lia).
  symmetry. exact res_predicates.emp_no.
Qed.

(** ** A sequence of 64-bit values is memory values that decode to them *)

(** [bl] is eight memory values for each value of [ws], which decode to it. *)
Fixpoint u64s_decode (ws : list Z) (bl : list memval) : Prop :=
  match ws with
  | [] => bl = []
  | w :: ws' =>
      exists bl1 bl2, bl = bl1 ++ bl2 /\ Zlength bl1 = 8 /\
        decode_val Mint64 bl1 = Vlong (Int64.repr w) /\ u64s_decode ws' bl2
  end.

Lemma u64s_decode_Zlength : forall ws bl, u64s_decode ws bl -> Zlength bl = 8 * Zlength ws.
Proof.
  induction ws as [|w ws IH]; intros bl H.
  - cbn in H. subst bl. reflexivity.
  - destruct H as (bl1 & bl2 & -> & Hl & _ & H).
    rewrite Zlength_app, Zlength_cons, Hl, (IH bl2 H). lia.
Qed.

Lemma u64s_bytes_at_memvals : forall sh ws p, readable_share sh ->
  u64s_bytes_at sh ws p |-- EX bl : list memval, !! u64s_decode ws bl && memvals_at sh bl p.
Proof.
  intros sh ws p Hr. revert p. induction ws as [|w ws IH]; intros p.
  - cbn [u64s_bytes_at]. Exists (@nil memval).
    rewrite memvals_at_nil by exact Hr. entailer!.
  - cbn [u64s_bytes_at]. rewrite u64_bytes_at_memvals.
    sep_apply (IH (offset_val 8 p)). Intros bl2 bl1.
    Exists (bl1 ++ bl2). rewrite memvals_at_app.
    match goal with H : Zlength bl1 = 8 |- _ => rewrite H end.
    entailer!. exists bl1, bl2. auto.
Qed.

Lemma memvals_u64s_bytes_at : forall sh ws bl p, readable_share sh -> u64s_decode ws bl ->
  memvals_at sh bl p |-- u64s_bytes_at sh ws p.
Proof.
  intros sh ws bl p Hr. revert bl p. induction ws as [|w ws IH]; intros bl p H.
  - cbn in H. subst bl. rewrite memvals_at_nil by exact Hr. apply derives_refl.
  - destruct H as (bl1 & bl2 & -> & Hl & Hd & H).
    rewrite memvals_at_app, Hl. cbn [u64s_bytes_at].
    apply sepcon_derives; [|apply IH; exact H].
    rewrite u64_bytes_at_memvals. Exists bl1. entailer!.
Qed.

(** ** The specification of memcpy *)

(** The assumption: memcpy copies memory values. The destination is [Zlength bl] bytes of
    memory with a writable share; afterwards it holds the memory values [bl] of the source,
    which is unchanged. The regions do not overlap: [shp] is writable and [shq] readable. *)
Definition memcpy_memvals_spec :=
 DECLARE _memcpy
 WITH p : val, q : val, shp : share, shq : share, bl : list memval
 PRE [ tptr tvoid, tptr tvoid, tulong ]
   PROP (writable_share shp; readable_share shq; 0 < Zlength bl;
         Zlength bl <= Int64.max_unsigned)
   PARAMS (p; q; Vlong (Int64.repr (Zlength bl)))
   SEP (memory_block shp (Zlength bl) p; memvals_at shq bl q)
 POST [ tptr tvoid ]
   PROP () RETURN (p)
   SEP (memvals_at shp bl p; memvals_at shq bl q).

(** The return value is a pointer. *)
Lemma memcpy_memvals_ret_ok : forall (shp shq : share) (bl : list memval) (p q : val),
  memvals_at shp bl p * (memvals_at shq bl q * emp) |-- !! is_pointer_or_null p.
Proof.
  intros. sep_apply (memvals_at_isptr shp bl p). Intros.
  apply prop_right. apply isptr_is_pointer_or_null. assumption.
Qed.

(** [memcpy_spec] follows from [memcpy_memvals_spec]: a call of a function that is specified by
    [memcpy_memvals_spec] can be verified with [memcpy_spec]
    ([forward_call memcpy_spec_sub witness]). *)
Lemma memcpy_spec_sub : funspec_sub (snd memcpy_memvals_spec) (snd memcpy_spec).
Proof.
  do_funspec_sub.
  destruct w as [[[[p q] shp] shq] ws]. cbn [fst snd] in *.
  Intros. rewrite TT_andp.
  assert (Hrp : readable_share shp) by (apply writable_readable_share; assumption).
  assert (Hrq : readable_share shq) by assumption.
  sep_apply (u64s_bytes_at_memvals shq ws q Hrq). Intros bl.
  match goal with Hd : u64s_decode ws bl |- _ =>
    pose proof (u64s_decode_Zlength _ _ Hd) as Hl; rename Hd into Hdec end.
  Exists (p, q, shp, shq, bl) emp. cbn [fst snd]. rewrite Hl.
  apply andp_right.
  - entailer!.
  - apply prop_right. intro rho'. apply andp_left2.
    rewrite emp_sepcon, !TT_andp, sepcon_emp.
    apply andp_derives; [apply derives_refl|].
    apply sepcon_derives; apply memvals_u64s_bytes_at; assumption.
Qed.
