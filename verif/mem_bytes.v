(** memcpy and memset for arrays of unsigned char.

    Nothing new is assumed of memcpy: [memcpy_bytes_spec], the specification of memcpy for an
    array of unsigned char with known values ([bytes_at] of spec_fe.v), follows from the one
    assumption about memcpy, [memcpy_memvals_spec] of by_memvals.v ([memcpy_bytes_sub]). What
    it needs besides by_uchars.v is that bytes as memory values are an array of unsigned char
    with these values ([memvals_uchars], the converse of [uchars_memvals] of by_uchars.v).

    [memset_spec] is an assumption: memset is an external function of the program, like memcpy.

    The rest are lemmas about [bytes_at] and [memory_block] that the callers need: an array of
    unsigned char is memory, and memory is an array of unsigned char without values; both can
    be cut into two parts and put together again.

    How a call is verified, with [memcpy_memvals_spec] and [memset_spec] in [Gprog] (not
    [memcpy_bytes_spec]: it is not the specification of the function, it follows from it).

    memset(dst, 0, 66), with [memory_block sh 66 dst] in SEP and [writable_share sh] known:

      forward_call (dst, sh, 0, 66).

    leaves no goal but the rest of the function, and SEP has [bytes_at sh (Zrepeat 0 66) dst]
    then ([Zlength_Zrepeat], [is_bytes_Zrepeat], [bytes_at_Zrepeat]). The memory block comes
    from an array without values by [rewrite (uchars_memory_block sh 66 dst) by lia], and from
    an array of bytes [bs0] with [Hl0 : Zlength bs0 = 66] by
    [sep_apply (bytes_at_memory_block sh bs0 dst). rewrite Hl0.]

    memcpy(dst, src, 66), with [memory_block shp 66 dst] and [bytes_at shq bs src] in SEP,
    [Hl : Zlength bs = 66] and [Hb : is_bytes bs]:

      forward_call memcpy_bytes_sub (dst, src, shp, shq, bs).
      { rewrite Hl. entailer!. }
      { rewrite Hl. cancel. }

    Goals: the arguments are those of the precondition; its SEP. The PROP is solved by
    itself, as [Hb] is known. SEP has [bytes_at shp bs dst; bytes_at shq bs src] then. If
    the source is the first bytes of a longer array [bs] at [src], cut it and copy the
    part (a third goal is left):

      rewrite (bytes_at_split shq bs 66) by lia.
      assert (Hl66 : Zlength (sublist 0 66 bs) = 66) by (rewrite Zlength_sublist; lia).
      forward_call memcpy_bytes_sub (dst, src, shp, shq, sublist 0 66 bs).
      { rewrite Hl66. entailer!. }
      { rewrite Hl66. cancel. }
      { apply is_bytes_sublist. exact Hb. }

    and [rewrite (bytes_at_split shq bs 66 src) by lia] in the goal at the end, or
    [sep_apply (derives_refl' _ _ (eq_sym (bytes_at_split shq bs 66 src ltac:(lia))))], puts
    the array together again. If the source is the member [data] (an array of unsigned char,
    at offset 0) of a struct [t] at [src] with [FC : field_compatible t [StructField _data] src]
    and [Hp : isptr src], this makes it a [bytes_at] at [src] before the call:

      unfold_data_at (data_at shq t _ src).
      rewrite (field_at_data_at shq t [StructField _data]).
      rewrite (field_compatible_field_address _ _ _ FC).
      change (nested_field_offset t [StructField _data]) with 0.
      rewrite isptr_offset_val_zero by exact Hp.
      change (nested_field_type t [StructField _data]) with (tarray tuchar 210).
      rewrite <- (bytes_at_eq shq bs 210 _ Hl).

    A pointer with a [bytes_at] of known length in SEP can be compared with NULL: the hints
    below give [isptr] and [valid_pointer]. *)
Require Import fv521.base fv521.spec_fe fv521.spec_libc fv521.by_memvals fv521.by_uchars.

(** ** Where an array of unsigned char can be *)

(** An array of [n] unsigned char can be at every address that leaves room for it: its
    alignment is 1. *)
Lemma uchars_field_compatible : forall n b ofs,
  0 <= n -> Ptrofs.unsigned ofs + n < Ptrofs.modulus ->
  field_compatible (tarray tuchar n) [] (Vptr b ofs).
Proof.
  intros n b ofs Hn Hsz.
  split; [exact I|]. split; [reflexivity|]. split; [|split; [|exact I]].
  - red. rewrite sizeof_tarray_tuchar by exact Hn. exact Hsz.
  - apply align_compatible_rec_Tarray. intros i Hi.
    eapply align_compatible_rec_by_value; [reflexivity|]. apply Z.divide_1_l.
Qed.

(** One unsigned char likewise. *)
Lemma uchar_field_compatible : forall b ofs,
  Ptrofs.unsigned ofs + 1 < Ptrofs.modulus -> field_compatible tuchar [] (Vptr b ofs).
Proof.
  intros b ofs Hsz.
  split; [exact I|]. split; [reflexivity|]. split; [|split; [|exact I]].
  - exact Hsz.
  - eapply align_compatible_rec_by_value; [reflexivity|]. apply Z.divide_1_l.
Qed.

(** Memory values are at a pointer and end before the end of the address space. *)
Lemma memvals_at_bound : forall sh bl p,
  memvals_at sh bl p
  |-- !! (exists b ofs, p = Vptr b ofs /\ Ptrofs.unsigned ofs + Zlength bl < Ptrofs.modulus).
Proof.
  intros sh bl p. unfold memvals_at. destruct p as [| | | | |b ofs]; try apply FF_left.
  destruct (readable_share_dec sh); [|apply FF_left].
  apply derives_extract_prop; intro H. apply prop_right. exists b, ofs. split; [reflexivity|exact H].
Qed.

(** ** Bytes as memory values are an array of unsigned char *)

(** The byte [z] as memory value is an unsigned char with the value [z]. *)
Lemma memvals_mapsto_uchar : forall sh z b ofs,
  readable_share sh -> 0 <= z < 256 ->
  memvals_at sh [Byte (Byte.repr z)] (Vptr b ofs)
  |-- mapsto sh tuchar (Vptr b ofs) (Vint (Int.repr z)).
Proof.
  intros sh z b ofs Hr Hz.
  unfold mapsto, memvals_at.
  change (access_mode tuchar) with (By_value Mint8unsigned).
  change (type_is_volatile tuchar) with false. cbv beta iota.
  destruct (readable_share_dec sh) as [_|Hn]; [|contradiction].
  apply orp_right1. apply andp_right.
  - apply prop_right. simpl. rewrite Int.unsigned_repr by rep_lia. rep_lia.
  - constructor.
    intros m [Hsz H].
    assert (Hsz' : Ptrofs.unsigned ofs + 1 < Ptrofs.modulus) by exact Hsz.
    exists [Byte (Byte.repr z)]. split; [|exact H].
    split; [reflexivity|].
    split; [|split; [change (Ptrofs.unsigned ofs + 1 <= Ptrofs.modulus); lia
                    | apply Z.divide_1_l]].
    change (decode_val Mint8unsigned [Byte (Byte.repr z)])
      with (Vint (Int.zero_ext 8 (Int.repr (decode_int [Byte.repr z])))).
    change (decode_int [Byte.repr z]) with (Byte.unsigned (Byte.repr z) + 0).
    rewrite Z.add_0_r, Byte.unsigned_repr by rep_lia.
    rewrite zero_ext_inrange; [reflexivity|].
    rewrite Int.unsigned_repr by rep_lia. change (two_p 8) with 256. lia.
Qed.

(** Bytes as memory values are an array of unsigned char with these values: the converse of
    [uchars_memvals] of by_uchars.v. *)
Lemma memvals_uchars : forall sh bs p, readable_share sh -> is_bytes bs ->
  memvals_at sh (byte_memvals bs) p |-- bytes_at sh bs p.
Proof.
  intros sh bs p Hr. unfold bytes_at, is_bytes. revert p.
  induction bs as [|z bs IH]; intros p H.
  - change (byte_memvals []) with (@nil memval). rewrite memvals_at_nil by exact Hr.
    apply derives_extract_prop; intro Hp.
    change (Zlength (@nil Z)) with 0. change (map Vint (map Int.repr [])) with (@nil val).
    rewrite data_at_zero_array_eq by (reflexivity || assumption). apply derives_refl.
  - apply Forall_cons_iff in H. destruct H as [Hz H].
    eapply derives_trans; [apply andp_right; [apply memvals_at_bound | apply derives_refl]|].
    apply derives_extract_prop. intros (b & ofs & -> & Hsz).
    pose proof (Zlength_nonneg bs) as Hl. pose proof (Ptrofs.unsigned_range ofs) as Hofs.
    unfold byte_memvals in Hsz. rewrite !Zlength_map, Zlength_cons in Hsz.
    change (byte_memvals (z :: bs)) with ([Byte (Byte.repr z)] ++ byte_memvals bs).
    rewrite memvals_at_app. change (Zlength [Byte (Byte.repr z)]) with 1.
    change (map Vint (map Int.repr (z :: bs)))
      with (Vint (Int.repr z) :: map Vint (map Int.repr bs)).
    assert (El : Zlength (z :: bs) = Zlength (Vint (Int.repr z) :: map Vint (map Int.repr bs)))
      by (rewrite !Zlength_cons, !Zlength_map; reflexivity).
    assert (El' : Zlength (map Vint (map Int.repr bs)) = Zlength bs)
      by (rewrite !Zlength_map; reflexivity).
    rewrite El.
    rewrite uchars_array_cons
      by (apply uchars_field_compatible; rewrite Zlength_cons, El'; lia).
    rewrite El'.
    apply sepcon_derives; [|apply IH; exact H].
    eapply derives_trans; [apply memvals_mapsto_uchar; assumption|].
    rewrite (mapsto_data_at' sh tuchar (Vint (Int.repr z)) (Vint (Int.repr z)));
      [apply derives_refl | reflexivity | reflexivity
       | apply uchar_field_compatible; lia | apply JMeq_refl].
Qed.

(** ** Facts about [bytes_at] *)

(** [bytes_at] with the length of the array as a number. *)
Lemma bytes_at_eq : forall sh bs n p, Zlength bs = n ->
  bytes_at sh bs p = data_at sh (tarray tuchar n) (map Vint (map Int.repr bs)) p.
Proof. intros sh bs n p H. unfold bytes_at. rewrite H. reflexivity. Qed.

(** An array of bytes is at an address at which an array of unsigned char can be. *)
Lemma bytes_at_field_compatible : forall sh bs p,
  bytes_at sh bs p |-- !! field_compatible (tarray tuchar (Zlength bs)) [] p.
Proof. intros. unfold bytes_at. entailer!. Qed.

(** An array of bytes is at a pointer. *)
Lemma bytes_at_isptr : forall sh bs p, bytes_at sh bs p |-- !! isptr p.
Proof. intros. unfold bytes_at. entailer!. Qed.

#[export] Hint Resolve bytes_at_isptr : saturate_local.

(** The bytes are memory. *)
Lemma bytes_at_memory_block : forall sh bs p,
  bytes_at sh bs p |-- memory_block sh (Zlength bs) p.
Proof.
  intros sh bs p. unfold bytes_at.
  eapply derives_trans; [apply data_at_data_at_|].
  rewrite data_at__memory_block. apply andp_left2.
  rewrite sizeof_tarray_tuchar by apply Zlength_nonneg. apply derives_refl.
Qed.

(** An array of bytes that is not empty is at a valid pointer, which can be compared with a
    null pointer. *)
Lemma bytes_at_valid_pointer : forall sh bs p,
  sepalg.nonidentity sh -> 0 < Zlength bs -> bytes_at sh bs p |-- valid_pointer p.
Proof.
  intros sh bs p Hsh Hl. eapply derives_trans; [apply bytes_at_memory_block|].
  apply memory_block_valid_ptr; [assumption | lia].
Qed.

#[export] Hint Extern 1 (bytes_at _ _ _ |-- valid_pointer _) =>
  (simple apply bytes_at_valid_pointer;
   [now auto | first [rep_lia | autorewrite with sublist; rep_lia]]) : valid_pointer.

(** ** Memory and arrays of unsigned char without values *)

(** [n] bytes of memory are at an address at which an array of [n] unsigned char can be. *)
Lemma memory_block_uchars_compatible : forall sh n p, 0 <= n ->
  memory_block sh n p |-- !! field_compatible (tarray tuchar n) [] p.
Proof.
  intros sh n p Hn.
  eapply derives_trans; [apply memory_block_local_facts|].
  apply prop_derives. intros [Hp Hsz]. destruct p; try contradiction.
  apply uchars_field_compatible; [exact Hn | exact Hsz].
Qed.

(** An array of [n] unsigned char without values is [n] bytes of memory. *)
Lemma uchars_memory_block : forall sh n p, 0 <= n ->
  data_at_ sh (tarray tuchar n) p = memory_block sh n p.
Proof.
  intros sh n p Hn. rewrite data_at__memory_block, sizeof_tarray_tuchar by exact Hn.
  apply pred_ext.
  - apply andp_left2. apply derives_refl.
  - apply andp_right; [apply memory_block_uchars_compatible; exact Hn | apply derives_refl].
Qed.

(** The two directions of it. *)
Lemma data_at__uchars_memory_block : forall sh n p, 0 <= n ->
  data_at_ sh (tarray tuchar n) p |-- memory_block sh n p.
Proof. intros. rewrite uchars_memory_block by assumption. apply derives_refl. Qed.

Lemma memory_block_data_at__uchars : forall sh n p, 0 <= n ->
  memory_block sh n p |-- data_at_ sh (tarray tuchar n) p.
Proof. intros. rewrite uchars_memory_block by assumption. apply derives_refl. Qed.

(** An array of bytes is an array of unsigned char without values. *)
Lemma bytes_at_data_at_ : forall sh bs p,
  bytes_at sh bs p |-- data_at_ sh (tarray tuchar (Zlength bs)) p.
Proof. intros. unfold bytes_at. apply data_at_data_at_. Qed.

(** ** Two parts of memory, and of an array of bytes *)

(** The address after [n] bytes at [Vptr b ofs] that end before the end of the address
    space. *)
Lemma offset_unsigned : forall ofs n,
  0 <= n -> Ptrofs.unsigned ofs + n < Ptrofs.modulus ->
  Ptrofs.unsigned (Ptrofs.add ofs (Ptrofs.repr n)) = Ptrofs.unsigned ofs + n.
Proof.
  intros ofs n Hn Hsz. pose proof (Ptrofs.unsigned_range ofs) as Hofs.
  unfold Ptrofs.add. rewrite (Ptrofs.unsigned_repr n) by rep_lia.
  apply Ptrofs.unsigned_repr. rep_lia.
Qed.

(** [n + m] bytes of memory are [n] bytes and then [m] bytes. *)
Lemma memory_block_split_at : forall sh n m p, 0 <= n -> 0 <= m ->
  memory_block sh (n + m) p = (memory_block sh n p * memory_block sh m (offset_val n p))%logic.
Proof.
  intros sh n m p Hn Hm.
  assert (E : forall b ofs, Ptrofs.unsigned ofs + (n + m) < Ptrofs.modulus ->
            memory_block sh (n + m) (Vptr b ofs) =
            (memory_block sh n (Vptr b ofs) * memory_block sh m (offset_val n (Vptr b ofs)))%logic).
  { intros b ofs Hsz. pose proof (Ptrofs.unsigned_range ofs) as Hofs.
    rewrite <- (Ptrofs.repr_unsigned ofs) at 1 2.
    rewrite (memory_block_split sh b (Ptrofs.unsigned ofs) n m) by lia.
    unfold offset_val, Ptrofs.add. rewrite (Ptrofs.unsigned_repr n) by rep_lia.
    rewrite Ptrofs.repr_unsigned. reflexivity. }
  apply pred_ext.
  - eapply derives_trans;
      [apply andp_right; [apply memory_block_local_facts | apply derives_refl]|].
    apply derives_extract_prop. intros [Hp Hsz]. destruct p; try contradiction.
    rewrite E by exact Hsz. apply derives_refl.
  - eapply derives_trans;
      [apply andp_right; [|apply derives_refl];
       apply sepcon_derives; apply memory_block_local_facts|].
    rewrite sepcon_prop_prop.
    apply derives_extract_prop. intros [[Hp Hs1] [_ Hs2]]. destruct p; try contradiction.
    cbn [offset_val size_compatible'] in Hs1, Hs2.
    rewrite offset_unsigned in Hs2 by assumption.
    rewrite E by lia. apply derives_refl.
Qed.

(** The array of bytes [a ++ b] where it can be: the array [a] and after it the array [b]. *)
Lemma bytes_at_app_compatible : forall sh a b p,
  field_compatible (tarray tuchar (Zlength (a ++ b))) [] p ->
  bytes_at sh (a ++ b) p =
  (bytes_at sh a p * bytes_at sh b (offset_val (Zlength a) p))%logic.
Proof.
  intros sh a b p FC. unfold bytes_at.
  pose proof (Zlength_nonneg a) as Ha. pose proof (Zlength_nonneg b) as Hb.
  assert (Hl : Zlength (a ++ b) = Zlength a + Zlength b) by apply Zlength_app.
  rewrite (split2_data_at_Tarray sh tuchar (Zlength (a ++ b)) (Zlength a)
             (map Vint (map Int.repr (a ++ b))) (map Vint (map Int.repr (a ++ b)))
             (map Vint (map Int.repr a)) (map Vint (map Int.repr b)) p);
    [ | lia | rewrite !Zlength_map; apply Z.le_refl
      | rewrite sublist_same; [reflexivity | reflexivity | rewrite !Zlength_map; reflexivity]
      | rewrite !map_app, sublist_app1, sublist_same by (rewrite ?Zlength_map; lia); reflexivity
      | rewrite !map_app, sublist_app2 by (rewrite !Zlength_map; lia);
        rewrite !Zlength_map, sublist_same by (rewrite ?Zlength_map; lia); reflexivity ].
  assert (E : field_address0 (Tarray tuchar (Zlength (a ++ b)) noattr) [ArraySubsc (Zlength a)] p =
              offset_val (Zlength a) p).
  { rewrite <- (Z.mul_1_l (Zlength a)) at 2.
    apply (arr_field_address0 tuchar _ p (Zlength a) FC). lia. }
  rewrite E.
  replace (Zlength (a ++ b) - Zlength a) with (Zlength b) by lia.
  reflexivity.
Qed.

(** The array of bytes [a ++ b] is the array [a] and after it the array [b]. *)
Lemma bytes_at_app : forall sh a b p,
  bytes_at sh (a ++ b) p =
  (bytes_at sh a p * bytes_at sh b (offset_val (Zlength a) p))%logic.
Proof.
  intros sh a b p.
  pose proof (Zlength_nonneg a) as Ha. pose proof (Zlength_nonneg b) as Hb.
  apply pred_ext.
  - eapply derives_trans;
      [apply andp_right; [apply bytes_at_field_compatible | apply derives_refl]|].
    apply derives_extract_prop. intro FC.
    rewrite bytes_at_app_compatible by exact FC. apply derives_refl.
  - eapply derives_trans;
      [apply andp_right; [|apply derives_refl];
       apply sepcon_derives; apply bytes_at_field_compatible|].
    rewrite sepcon_prop_prop.
    apply derives_extract_prop. intros [FCa FCb].
    assert (FC : field_compatible (tarray tuchar (Zlength (a ++ b))) [] p).
    { destruct FCa as (Hp & _ & Hsa & _). destruct FCb as (_ & _ & Hsb & _).
      destruct p; try contradiction.
      unfold size_compatible in Hsa. unfold offset_val, size_compatible in Hsb.
      rewrite sizeof_tarray_tuchar in Hsa, Hsb by assumption.
      rewrite offset_unsigned in Hsb by assumption.
      apply uchars_field_compatible; rewrite Zlength_app; lia. }
    rewrite bytes_at_app_compatible by exact FC. apply derives_refl.
Qed.

(** An array of bytes is its first [k] bytes and after them the other ones. *)
Lemma bytes_at_split : forall sh bs k p, 0 <= k <= Zlength bs ->
  bytes_at sh bs p =
  (bytes_at sh (sublist 0 k bs) p *
   bytes_at sh (sublist k (Zlength bs) bs) (offset_val k p))%logic.
Proof.
  intros sh bs k p Hk.
  rewrite <- (sublist_same 0 (Zlength bs) bs) at 1 by reflexivity.
  rewrite (sublist_split 0 k (Zlength bs)) by lia.
  rewrite bytes_at_app. rewrite Zlength_sublist by lia. rewrite Z.sub_0_r. reflexivity.
Qed.

(** ** Lists of bytes *)

Lemma is_bytes_app : forall a b, is_bytes a -> is_bytes b -> is_bytes (a ++ b).
Proof. intros a b Ha Hb. apply Forall_app. split; assumption. Qed.

Lemma is_bytes_sublist : forall lo hi bs, is_bytes bs -> is_bytes (sublist lo hi bs).
Proof. intros lo hi bs H. apply Forall_sublist. exact H. Qed.

Lemma is_bytes_Zrepeat : forall c n, 0 <= c < 256 -> is_bytes (Zrepeat c n).
Proof. intros c n Hc. apply Forall_repeat. exact Hc. Qed.

(** [n] bytes [c] as VST writes an array of [n] equal values. *)
Lemma bytes_at_Zrepeat : forall sh c n p, 0 <= n ->
  bytes_at sh (Zrepeat c n) p =
  data_at sh (tarray tuchar n) (Zrepeat (Vint (Int.repr c)) n) p.
Proof.
  intros sh c n p Hn. unfold bytes_at. rewrite Zlength_Zrepeat by exact Hn.
  unfold Zrepeat. rewrite !map_repeat. reflexivity.
Qed.

(** Parts of bytes that are all the same. *)
Lemma sublist_Zrepeat_bytes : forall (c : Z) lo hi n, 0 <= lo <= hi -> hi <= n ->
  sublist lo hi (Zrepeat c n) = Zrepeat c (hi - lo).
Proof. intros. apply sublist_repeat; lia. Qed.

(** ** memcpy for arrays of bytes *)

(** memcpy copies the array of bytes [bs] at [q] to the memory at [p], which does not overlap
    with it ([shp] is writable and [shq] readable), and returns [p]. *)
Definition memcpy_bytes_spec :=
 DECLARE _memcpy
 WITH p : val, q : val, shp : share, shq : share, bs : list Z
 PRE [ tptr tvoid, tptr tvoid, tulong ]
   PROP (writable_share shp; readable_share shq; is_bytes bs; 0 < Zlength bs;
         Zlength bs <= Int64.max_unsigned)
   PARAMS (p; q; Vlong (Int64.repr (Zlength bs)))
   SEP (memory_block shp (Zlength bs) p; bytes_at shq bs q)
 POST [ tptr tvoid ]
   PROP () RETURN (p)
   SEP (bytes_at shp bs p; bytes_at shq bs q).

(** The return value is a pointer. *)
Lemma memcpy_bytes_ret_ok : forall (shp shq : share) (bs : list Z) (p q : val),
  bytes_at shp bs p * (bytes_at shq bs q * emp) |-- !! is_pointer_or_null p.
Proof.
  intros. sep_apply (bytes_at_isptr shp bs p). Intros.
  apply prop_right. apply isptr_is_pointer_or_null. assumption.
Qed.

(** [memcpy_bytes_spec] follows from [memcpy_memvals_spec]: a call of a function that is
    specified by [memcpy_memvals_spec] can be verified with [memcpy_bytes_spec]
    ([forward_call memcpy_bytes_sub witness]). *)
Lemma memcpy_bytes_sub : funspec_sub (snd memcpy_memvals_spec) (snd memcpy_bytes_spec).
Proof.
  do_funspec_sub.
  destruct w as [[[[p q] shp] shq] bs]. cbn [fst snd] in *.
  Intros. rewrite TT_andp.
  assert (Hrp : readable_share shp) by (apply writable_readable_share; assumption).
  assert (Hrq : readable_share shq) by assumption.
  assert (Hb : is_bytes bs) by assumption.
  assert (Hl : Zlength (byte_memvals bs) = Zlength bs)
    by (unfold byte_memvals; rewrite !Zlength_map; reflexivity).
  unfold bytes_at at 1. sep_apply (uchars_memvals shq bs q Hrq Hb).
  Exists (p, q, shp, shq, byte_memvals bs) emp. cbn [fst snd]. rewrite Hl.
  apply andp_right.
  - entailer!.
  - apply prop_right. intro rho'. apply andp_left2.
    rewrite emp_sepcon, !TT_andp, sepcon_emp.
    apply andp_derives; [apply derives_refl|].
    apply sepcon_derives; apply memvals_uchars; assumption.
Qed.

(** ** memset *)

(** The assumption about memset: memset(p, c, n) with a value [c] of an unsigned char writes
    [c] to each of the [n] bytes at [p], which have to be writable, and returns [p]. This is
    what C11 7.24.6.1 says for a value in [0, 256) (the function converts [c] to unsigned
    char, which does not change such a value). Afterwards the memory is an array of [n]
    unsigned char with the value [c]. *)
Definition memset_spec :=
 DECLARE _memset
 WITH p : val, sh : share, c : Z, n : Z
 PRE [ tptr tvoid, tint, tulong ]
   PROP (writable_share sh; 0 <= c < 256; 0 < n <= Int64.max_unsigned)
   PARAMS (p; Vint (Int.repr c); Vlong (Int64.repr n))
   SEP (memory_block sh n p)
 POST [ tptr tvoid ]
   PROP () RETURN (p)
   SEP (bytes_at sh (Zrepeat c n) p).

(** The return value is a pointer. *)
Lemma memset_ret_ok : forall (sh : share) (c n : Z) (p : val),
  bytes_at sh (Zrepeat c n) p * emp |-- !! is_pointer_or_null p.
Proof.
  intros. sep_apply (bytes_at_isptr sh (Zrepeat c n) p). Intros.
  apply prop_right. apply isptr_is_pointer_or_null. assumption.
Qed.

Print Assumptions memvals_uchars.
Print Assumptions memcpy_bytes_sub.
Print Assumptions bytes_at_app.
Print Assumptions memory_block_split_at.
