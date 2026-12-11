(** Memory that holds known unsigned char values holds 64-bit values at any alignment.

    An unsigned char in memory with a known value [Vint (Int.repr b)] is one memory value of
    CompCert's memory model that decodes to it with the chunk [Mint8unsigned], and only
    [Byte (Byte.repr b)] does (a fragment or an undefined memory value decodes to [Vundef]). So
    an array of unsigned char with known values is the list of these bytes as memory values
    ([uchars_memvals]), and eight of them decode with [Mint64] to their little-endian value.
    Hence a buffer of unsigned char with known values is [u64s_bytes_at] of by_bytes.v for the
    little-endian words of its bytes, and 144 such bytes are [ge_bytes_rep] of by_spec.v when
    the two halves are stored values below p; in particular 144 zero bytes are
    [ge_bytes_rep sh 0 0].

    The other direction does not hold: [u64s_bytes_at] does not determine the bytes.

    The bytes are given as a list [bs] of integers in [0, 256), and the array as
    [data_at sh (tarray tuchar (Zlength bs)) (map Vint (map Int.repr bs)) p], which is
    [bytes_at sh bs p] of spec_fe.v. Nothing is assumed in this file. *)
Require Import fv521.base fv521.by_bytes fv521.by_spec.
Require Import fv521.spec_libc fv521.by_memvals.

(** ** Little-endian values *)

(** The value of the bytes [bs], least significant first. *)
Fixpoint le_val (bs : list Z) : Z :=
  match bs with
  | [] => 0
  | b :: bs' => b + 256 * le_val bs'
  end.

(** The first [n] groups of 8 bytes of [bs], each as its value. *)
Fixpoint le_words_n (n : nat) (bs : list Z) : list Z :=
  match n with
  | O => []
  | S n' => le_val (firstn 8 bs) :: le_words_n n' (skipn 8 bs)
  end.

(** [bs] cut into groups of 8 bytes, each as its value. *)
Definition le_words (bs : list Z) : list Z := le_words_n (length bs / 8) bs.

Lemma le_words_eq : forall n bs, length bs = (8 * n)%nat -> le_words bs = le_words_n n bs.
Proof.
  intros n bs H. unfold le_words. rewrite H, Nat.mul_comm, Nat.div_mul by lia. reflexivity.
Qed.

Lemma le_words_n_Zlength : forall n bs, Zlength (le_words_n n bs) = Z.of_nat n.
Proof.
  induction n as [|n IH]; intros bs; cbn [le_words_n].
  - reflexivity.
  - rewrite Zlength_cons, IH. lia.
Qed.

Lemma le_words_n_app : forall n1 n2 bs1 bs2, length bs1 = (8 * n1)%nat ->
  le_words_n (n1 + n2) (bs1 ++ bs2) = le_words_n n1 bs1 ++ le_words_n n2 bs2.
Proof.
  induction n1 as [|n1 IH]; intros n2 bs1 bs2 H.
  - destruct bs1; [reflexivity | discriminate H].
  - cbn [Nat.add le_words_n app].
    rewrite List.firstn_app, List.skipn_app.
    replace (8 - length bs1)%nat with 0%nat by lia.
    change (firstn 0 bs2) with (@nil Z). change (skipn 0 bs2) with bs2. rewrite app_nil_r.
    rewrite IH by (rewrite List.length_skipn; lia). reflexivity.
Qed.

Lemma le_val_range : forall bs, Forall (fun b => 0 <= b < 256) bs ->
  0 <= le_val bs < 256 ^ Z.of_nat (length bs).
Proof.
  induction bs as [|b bs IH]; intros H.
  - cbn. lia.
  - apply Forall_cons_iff in H. destruct H as [Hb H]. specialize (IH H).
    cbn [le_val length]. rewrite Nat2Z.inj_succ, Z.pow_succ_r by lia. lia.
Qed.

Lemma le_words_n_is_u64 : forall n bs, Forall (fun b => 0 <= b < 256) bs ->
  Forall is_u64 (le_words_n n bs).
Proof.
  induction n as [|n IH]; intros bs H; cbn [le_words_n].
  - apply Forall_nil.
  - rewrite <- (firstn_skipn 8 bs) in H. apply Forall_app in H. destruct H as [H1 H2].
    apply Forall_cons; [|apply IH; exact H2].
    pose proof (le_val_range _ H1) as Hr.
    pose proof (firstn_le_length 8 bs) as Hl.
    assert (256 ^ Z.of_nat (length (firstn 8 bs)) <= 256 ^ 8)
      by (apply Z.pow_le_mono_r; lia).
    unfold is_u64. lia.
Qed.

(** ** The bytes as memory values *)

(** The bytes [bs] as memory values. *)
Definition byte_memvals (bs : list Z) : list memval := map Byte (map Byte.repr bs).

Lemma int_of_bytes_le_val : forall bs, Forall (fun b => 0 <= b < 256) bs ->
  int_of_bytes (map Byte.repr bs) = le_val bs.
Proof.
  induction bs as [|b bs IH]; intros H.
  - reflexivity.
  - apply Forall_cons_iff in H. destruct H as [Hb H].
    cbn [map int_of_bytes le_val]. rewrite (IH H).
    rewrite Byte.unsigned_repr by (change Byte.max_unsigned with 255; lia). lia.
Qed.

(** Eight bytes decode to their little-endian value. *)
Lemma decode_le_val : forall bs, Forall (fun b => 0 <= b < 256) bs ->
  decode_val Mint64 (byte_memvals bs) = Vlong (Int64.repr (le_val bs)).
Proof.
  intros bs H. unfold byte_memvals, decode_val.
  change (map Byte (map Byte.repr bs)) with (inj_bytes (map Byte.repr bs)).
  rewrite proj_inj_bytes. rewrite <- (int_of_bytes_le_val bs H). reflexivity.
Qed.

Lemma le_words_n_decode : forall n bs, length bs = (8 * n)%nat ->
  Forall (fun b => 0 <= b < 256) bs ->
  u64s_decode (le_words_n n bs) (byte_memvals bs).
Proof.
  induction n as [|n IH]; intros bs Hl H.
  - destruct bs; [reflexivity | discriminate Hl].
  - cbn [le_words_n u64s_decode].
    pose proof (firstn_skipn 8 bs) as E.
    pose proof H as H'. rewrite <- E in H'. apply Forall_app in H'. destruct H' as [H1 H2].
    exists (byte_memvals (firstn 8 bs)), (byte_memvals (skipn 8 bs)).
    split; [|split; [|split]].
    + unfold byte_memvals. rewrite <- !map_app, E. reflexivity.
    + unfold byte_memvals. rewrite !Zlength_map, Zlength_correct, List.length_firstn. lia.
    + apply decode_le_val. exact H1.
    + apply IH; [rewrite List.length_skipn; lia | exact H2].
Qed.

Lemma le_words_decode : forall bs, (8 | Zlength bs) -> Forall (fun b => 0 <= b < 256) bs ->
  u64s_decode (le_words bs) (byte_memvals bs).
Proof.
  intros bs [k Hk] H.
  assert (Hl : length bs = (8 * Z.to_nat k)%nat) by (rewrite Zlength_correct in Hk; lia).
  rewrite (le_words_eq _ _ Hl). apply le_words_n_decode; assumption.
Qed.

(** ** One unsigned char *)

(** An unsigned char with a known value is the byte as memory value. *)
Lemma mapsto_uchar_memvals : forall sh z b ofs,
  readable_share sh -> 0 <= z < 256 ->
  Ptrofs.unsigned ofs + 1 < Ptrofs.modulus ->
  mapsto sh tuchar (Vptr b ofs) (Vint (Int.repr z))
  |-- memvals_at sh [Byte (Byte.repr z)] (Vptr b ofs).
Proof.
  intros sh z b ofs Hr Hz Hsz.
  unfold mapsto, memvals_at.
  change (access_mode tuchar) with (By_value Mint8unsigned).
  change (type_is_volatile tuchar) with false. cbv beta iota.
  destruct (readable_share_dec sh) as [_|Hn]; [|contradiction].
  apply orp_left.
  - apply andp_left2. constructor.
    intros m [bl [[Hlen [Hdec _]] H]].
    destruct bl as [|mv [|? ?]]; try discriminate Hlen.
    assert (E : mv = Byte (Byte.repr z)).
    { destruct mv as [|c|v q n]; [discriminate Hdec | | discriminate Hdec].
      f_equal.
      assert (Hd : Int.unsigned (Int.zero_ext 8 (Int.repr (decode_int [c]))) =
                   Int.unsigned (Int.repr z)).
      { change (decode_val Mint8unsigned [Byte c])
          with (Vint (Int.zero_ext 8 (Int.repr (decode_int [c])))) in Hdec.
        congruence. }
      pose proof (Byte.unsigned_range c) as Hc. change Byte.modulus with 256 in Hc.
      rewrite Int.zero_ext_mod in Hd by (change Int.zwordsize with 32; lia).
      change (decode_int [c]) with (Byte.unsigned c + 0) in Hd. rewrite Z.add_0_r in Hd.
      rewrite !Int.unsigned_repr in Hd by rep_lia.
      change (two_p 8) with 256 in Hd. rewrite Z.mod_small in Hd by lia.
      rewrite <- Hd. symmetry. apply Byte.repr_unsigned. }
    subst mv.
    split; [exact Hsz | exact H].
  - apply derives_extract_prop. intro H. discriminate H.
Qed.

Lemma data_at_uchar_memvals : forall sh z p, readable_share sh -> 0 <= z < 256 ->
  data_at sh tuchar (Vint (Int.repr z)) p |-- memvals_at sh [Byte (Byte.repr z)] p.
Proof.
  intros sh z p Hr Hz.
  assert_PROP (field_compatible tuchar [] p) as FC by entailer!.
  erewrite <- (mapsto_data_at' sh tuchar (Vint (Int.repr z)))
    by (try reflexivity; try exact FC; apply JMeq_refl).
  destruct FC as (Hp & _ & Hs & _).
  destruct p; try contradiction.
  apply mapsto_uchar_memvals; [exact Hr | exact Hz | simpl in Hs; lia].
Qed.

(** ** An array of unsigned char *)

(** An array of unsigned char with at least one element is its first element and the rest. *)
Lemma uchars_array_cons : forall sh (v : val) (vs : list val) p,
  field_compatible (tarray tuchar (Zlength (v :: vs))) [] p ->
  data_at sh (tarray tuchar (Zlength (v :: vs))) (v :: vs) p =
  (data_at sh tuchar v p * data_at sh (tarray tuchar (Zlength vs)) vs (offset_val 1 p))%logic.
Proof.
  intros sh v vs p FC.
  pose proof (Zlength_nonneg vs) as Hlen.
  rewrite (split2_data_at_Tarray sh tuchar (Zlength (v :: vs)) 1 (v :: vs) (v :: vs) [v] vs p);
    [ | rewrite Zlength_cons; lia | apply Z.le_refl
      | rewrite sublist_same; reflexivity
      | reflexivity
      | rewrite sublist_1_cons, sublist_same;
        [reflexivity | reflexivity | rewrite Zlength_cons; apply Z.add_simpl_r] ].
  assert (E : field_address0 (Tarray tuchar (Zlength (v :: vs)) noattr) [ArraySubsc 1] p =
              offset_val 1 p)
    by (apply (arr_field_address0 tuchar _ p 1 FC); rewrite Zlength_cons; lia).
  rewrite E.
  replace (Zlength (v :: vs) - 1) with (Zlength vs) by (rewrite Zlength_cons; lia).
  change (Tarray tuchar 1 noattr) with (tarray tuchar 1).
  rewrite (data_at_singleton_array_eq sh tuchar v) by reflexivity.
  reflexivity.
Qed.

(** An array of unsigned char with known values is these bytes as memory values. *)
Lemma uchars_memvals : forall sh bs p,
  readable_share sh -> Forall (fun b => 0 <= b < 256) bs ->
  data_at sh (tarray tuchar (Zlength bs)) (map Vint (map Int.repr bs)) p
  |-- memvals_at sh (byte_memvals bs) p.
Proof.
  intros sh bs p Hr. revert p.
  induction bs as [|b bs IH]; intros p H.
  - assert_PROP (isptr p) as Hp by entailer!.
    change (Zlength (@nil Z)) with 0. change (byte_memvals []) with (@nil memval).
    change (map Vint (map Int.repr [])) with (@nil val).
    rewrite data_at_zero_array_eq by (reflexivity || assumption).
    rewrite memvals_at_nil by exact Hr.
    apply andp_right; [apply prop_right; exact Hp | apply derives_refl].
  - apply Forall_cons_iff in H. destruct H as [Hb H].
    change (map Vint (map Int.repr (b :: bs)))
      with (Vint (Int.repr b) :: map Vint (map Int.repr bs)).
    assert (El : Zlength (b :: bs) = Zlength (Vint (Int.repr b) :: map Vint (map Int.repr bs)))
      by (rewrite !Zlength_cons, !Zlength_map; reflexivity).
    assert (El' : Zlength (map Vint (map Int.repr bs)) = Zlength bs)
      by (rewrite !Zlength_map; reflexivity).
    rewrite El.
    assert_PROP (field_compatible
                   (tarray tuchar (Zlength (Vint (Int.repr b) :: map Vint (map Int.repr bs))))
                   [] p) as FC by entailer!.
    rewrite (uchars_array_cons sh _ _ p FC). rewrite El'.
    change (byte_memvals (b :: bs)) with ([Byte (Byte.repr b)] ++ byte_memvals bs).
    rewrite memvals_at_app. change (Zlength [Byte (Byte.repr b)]) with 1.
    apply sepcon_derives; [apply data_at_uchar_memvals; assumption | apply IH; exact H].
Qed.

(** (U1) Eight unsigned char with known values hold their little-endian value. *)
Lemma uchars_u64_bytes_at : forall sh bs p,
  Zlength bs = 8 -> Forall (fun b => 0 <= b < 256) bs -> readable_share sh ->
  data_at sh (tarray tuchar 8) (map Vint (map Int.repr bs)) p |-- u64_bytes_at sh (le_val bs) p.
Proof.
  intros sh bs p Hl H Hr.
  pose proof (uchars_memvals sh bs p Hr H) as M. rewrite Hl in M.
  eapply derives_trans; [exact M|].
  rewrite u64_bytes_at_memvals. Exists (byte_memvals bs).
  apply andp_right; [|apply derives_refl].
  apply prop_right. split; [|apply decode_le_val; exact H].
  unfold byte_memvals. rewrite !Zlength_map. exact Hl.
Qed.

(** (U2) A multiple of eight unsigned char with known values hold the little-endian values of
    their groups of eight. *)
Lemma uchars_u64s_bytes_at : forall sh bs p,
  (8 | Zlength bs) -> Forall (fun b => 0 <= b < 256) bs -> readable_share sh ->
  data_at sh (tarray tuchar (Zlength bs)) (map Vint (map Int.repr bs)) p
  |-- u64s_bytes_at sh (le_words bs) p.
Proof.
  intros sh bs p Hl H Hr.
  eapply derives_trans; [apply uchars_memvals; assumption|].
  apply memvals_u64s_bytes_at; [exact Hr|]. apply le_words_decode; assumption.
Qed.

(** ** A buffer for a group element *)

(** (U3) 144 unsigned char with known values, whose two halves are the stored values of [x]
    and [y] modulo p. *)
Lemma uchars_ge_bytes_rep : forall sh bs x y buf,
  readable_share sh -> Zlength bs = 144 -> Forall (fun b => 0 <= b < 256) bs ->
  storage_val (le_words (sublist 0 72 bs)) = x mod p521 ->
  storage_val (le_words (sublist 72 144 bs)) = y mod p521 ->
  data_at sh (tarray tuchar 144) (map Vint (map Int.repr bs)) buf |-- ge_bytes_rep sh x y buf.
Proof.
  intros sh bs x y buf Hr Hl H Hx Hy.
  assert (Ebs : sublist 0 144 bs = sublist 0 72 bs ++ sublist 72 144 bs)
    by (apply sublist_split; lia).
  rewrite sublist_same in Ebs by lia.
  assert (Hl1 : Zlength (sublist 0 72 bs) = 72) by (rewrite Zlength_sublist; lia).
  assert (Hl2 : Zlength (sublist 72 144 bs) = 72) by (rewrite Zlength_sublist; lia).
  set (b1 := sublist 0 72 bs) in *. set (b2 := sublist 72 144 bs) in *.
  pose proof H as H'. rewrite Ebs in H'. apply Forall_app in H'. destruct H' as [H1 H2].
  assert (Hn : length bs = (8 * 18)%nat) by (rewrite Zlength_correct in Hl; lia).
  assert (Hn1 : length b1 = (8 * 9)%nat) by (rewrite Zlength_correct in Hl1; lia).
  assert (Hn2 : length b2 = (8 * 9)%nat) by (rewrite Zlength_correct in Hl2; lia).
  assert (Ew : le_words bs = le_words b1 ++ le_words b2).
  { rewrite (le_words_eq _ _ Hn), (le_words_eq _ _ Hn1), (le_words_eq _ _ Hn2).
    rewrite Ebs. apply (le_words_n_app 9 9). exact Hn1. }
  unfold ge_bytes_rep. Exists (le_words b1) (le_words b2).
  rewrite <- Ew.
  apply andp_right.
  - apply prop_right.
    rewrite (le_words_eq _ _ Hn1) in *. rewrite (le_words_eq _ _ Hn2) in *.
    split; [apply le_words_n_Zlength|]. split; [apply le_words_n_is_u64; exact H1|].
    split; [exact Hx|].
    split; [apply le_words_n_Zlength|]. split; [apply le_words_n_is_u64; exact H2|].
    exact Hy.
  - assert (Hd : (8 | Zlength bs)) by (exists 18; rewrite Hl; reflexivity).
    pose proof (uchars_u64s_bytes_at sh bs buf Hd H Hr) as M. rewrite Hl in M. exact M.
Qed.

(** The stored value of nine words is not negative. *)
Lemma storage_val_nonneg : forall w, Forall is_u64 w -> 0 <= storage_val w.
Proof.
  intros w H. unfold storage_val.
  do 9 (destruct w as [|? w]; [lia|]). destruct w; [|lia].
  split_Forall. unfold is_u64 in *. lia.
Qed.

(** The same when the two halves are values below p: these are the coordinates. *)
Lemma uchars_ge_bytes_rep_val : forall sh bs buf,
  readable_share sh -> Zlength bs = 144 -> Forall (fun b => 0 <= b < 256) bs ->
  storage_val (le_words (sublist 0 72 bs)) < p521 ->
  storage_val (le_words (sublist 72 144 bs)) < p521 ->
  data_at sh (tarray tuchar 144) (map Vint (map Int.repr bs)) buf
  |-- ge_bytes_rep sh (storage_val (le_words (sublist 0 72 bs)))
        (storage_val (le_words (sublist 72 144 bs))) buf.
Proof.
  intros sh bs buf Hr Hl H Hx Hy.
  assert (Ebs : sublist 0 144 bs = sublist 0 72 bs ++ sublist 72 144 bs)
    by (apply sublist_split; lia).
  rewrite sublist_same in Ebs by lia.
  pose proof H as H'. rewrite Ebs in H'. apply Forall_app in H'. destruct H' as [H1 H2].
  apply uchars_ge_bytes_rep; try assumption.
  - symmetry. apply Z.mod_small. split; [|exact Hx].
    apply storage_val_nonneg. apply le_words_n_is_u64. exact H1.
  - symmetry. apply Z.mod_small. split; [|exact Hy].
    apply storage_val_nonneg. apply le_words_n_is_u64. exact H2.
Qed.

(** 144 zero bytes, as a loop that stores zeros or memset leaves them, are the stored form of
    the coordinates 0 and 0. *)
Lemma zeros_ge_bytes_rep : forall sh buf, readable_share sh ->
  data_at sh (tarray tuchar 144) (Zrepeat (Vint Int.zero) 144) buf |-- ge_bytes_rep sh 0 0 buf.
Proof.
  intros sh buf Hr.
  change (Zrepeat (Vint Int.zero) 144) with (map Vint (map Int.repr (Zrepeat 0 144))).
  apply uchars_ge_bytes_rep.
  - exact Hr.
  - reflexivity.
  - apply Forall_repeat. lia.
  - vm_compute. reflexivity.
  - vm_compute. reflexivity.
Qed.

(** The same with the zeros written as [Vubyte Byte.zero]. *)
Lemma zeros_ge_bytes_rep_Vubyte : forall sh buf, readable_share sh ->
  data_at sh (tarray tuchar 144) (Zrepeat (Vubyte Byte.zero) 144) buf |-- ge_bytes_rep sh 0 0 buf.
Proof. exact zeros_ge_bytes_rep. Qed.

Print Assumptions uchars_memvals.
Print Assumptions uchars_u64_bytes_at.
Print Assumptions uchars_u64s_bytes_at.
Print Assumptions uchars_ge_bytes_rep.
Print Assumptions uchars_ge_bytes_rep_val.
Print Assumptions zeros_ge_bytes_rep.
Print Assumptions zeros_ge_bytes_rep_Vubyte.
