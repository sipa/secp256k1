(** secp256k1_memczero (src/util.h) satisfies its specification. *)
Require Import fv521.base fv521.spec_fe fv521.word_lemmas fv521.sb_int.
Require Import fv521.spec_schnorr.

Definition Gprog : funspecs := [].

(** The byte that [*p &= ~mask] stores, for the mask of a flag that is 0 or 1. *)
Lemma memczero_mask : forall flag : bool,
  Int.zero_ext 8 (Int.neg (Int.zero_ext 8 (Int.repr (if flag then 1 else 0)))) =
  Int.repr (if flag then 255 else 0).
Proof.
  intros [|].
  - rewrite <- (Int.repr_unsigned (Int.zero_ext 8 _)). f_equal.
  - rewrite <- (Int.repr_unsigned (Int.zero_ext 8 _)). f_equal.
Qed.

Lemma memczero_byte : forall (flag : bool) b, 0 <= b < 256 ->
  Int.zero_ext 8 (Int.and (Int.repr b) (Int.not (Int.repr (if flag then 255 else 0)))) =
  Int.repr (if flag then 0 else b).
Proof.
  intros flag b Hb. destruct flag.
  - replace (Int.not (Int.repr 255)) with (Int.repr (-256))
      by (rewrite <- (Int.repr_unsigned (Int.not _)); apply Int.eqm_samerepr; exists (-1); reflexivity).
    rewrite and_repr.
    replace (Z.land b (-256)) with 0; [reflexivity|].
    symmetry. apply Z.bits_inj'. intros n Hn. rewrite Z.land_spec, Z.bits_0.
    destruct (Z.lt_ge_cases n 8).
    + change (-256) with (Z.shiftl (-1) 8). rewrite Z.shiftl_spec_low by assumption.
      apply andb_false_r.
    + rewrite (Z.bits_above_log2 b n); [reflexivity | lia |].
      destruct (Z.eq_dec b 0) as [->|]; [simpl; lia|].
      assert (Z.log2 b < 8) by (apply Z.log2_lt_pow2; lia). lia.
  - change (Int.repr 0) with Int.zero. rewrite Int.not_zero, Int.and_mone.
    rewrite zero_ext8_repr. rewrite Z.mod_small by (change (2 ^ 8) with 256; lia). reflexivity.
Qed.


(** Writing byte [i] of [res] after the bytes before it, into an array that holds [bs] from
    byte [i] on. *)
Lemma upd_Znth_next_byte : forall (res bs : list Z) i len,
  Zlength res = len -> Zlength bs = len -> 0 <= i < len ->
  upd_Znth i (map Vint (map Int.repr (sublist 0 i res ++ sublist i len bs)))
    (Vint (Int.repr (Znth i res))) =
  map Vint (map Int.repr (sublist 0 (i + 1) res ++ sublist (i + 1) len bs)).
Proof.
  intros res bs i len Hr Hb Hi.
  rewrite (sublist_split i (i + 1) len bs), (sublist_len_1 i bs) by lia.
  rewrite (sublist_split 0 i (i + 1) res), (sublist_len_1 i res) by lia.
  rewrite !map_app, <- app_assoc. cbn [map app].
  rewrite upd_Znth_char by (rewrite !Zlength_map, Zlength_sublist by lia; lia).
  reflexivity.
Qed.

Lemma body_memczero : semax_body Vprog Gprog f_secp256k1_memczero memczero_spec.
Proof.
  start_function.
  rename H into Lbs, H0 into Hbs.
  unfold bytes_at. rewrite Lbs.
  assert_PROP (field_compatible (tarray tuchar len) [] s) as FC by entailer!.
  assert (Hlen : 0 <= len <= Ptrofs.max_unsigned).
  { pose proof (Zlength_nonneg bs). destruct FC as (Hp & _ & Hs & _).
    destruct s; try contradiction. simpl in Hs. rewrite Z.max_r in Hs by lia. rep_lia. }
  forward.
  unfold bool_int.
  forward.
  forward.
  rewrite memczero_mask.
  (* The bytes at the end. *)
  set (res := if flag then repeat 0 (Z.to_nat len) else bs).
  assert (Lres : Zlength res = len).
  { subst res. destruct flag; [|exact Lbs]. rewrite Zlength_repeat by lia. reflexivity. }
  assert (Eres : forall i, 0 <= i < len -> Znth i res = if flag then 0 else Znth i bs).
  { intros i Hi. subst res. destruct flag; [|reflexivity]. apply Znth_repeat_inrange. exact Hi. }
  (* The first [i] bytes are done. *)
  forward_while (EX i : Z,
    PROP (0 <= i <= len)
    LOCAL (temp _mask (Vint (Int.repr (if flag then 255 else 0)));
           temp _p (offset_val i s); temp _len (u64 (len - i)))
    SEP (data_at sh (tarray tuchar len)
           (map Vint (map Int.repr (sublist 0 i res ++ sublist i len bs))) s)).
  - Exists 0. entailer!. rewrite sublist_nil, sublist_same by lia. cancel.
  - entailer!.
  - assert (Hi : 0 <= i < len) by lia.
    assert_PROP (offset_val i s = field_address (tarray tuchar len) [ArraySubsc i] s) as Ep.
    { entailer!. rewrite arr_field_address by (auto; lia). f_equal. simpl. lia. }
    assert (Hb : 0 <= Znth i bs < 256).
    { pose proof (VST.zlist.sublist.Forall_Znth (fun b => 0 <= b < 256) bs i) as F.
      cbv beta in F. apply F; [lia | exact Hbs]. }
    assert (Ev : Znth i (sublist 0 i res ++ sublist i len bs) = Znth i bs).
    { assert (L1 : Zlength (sublist 0 i res) = i) by (rewrite Zlength_sublist by lia; lia).
      rewrite app_Znth2 by lia. rewrite L1, Znth_sublist by lia. f_equal. lia. }
    forward.
    { entailer!. rewrite Ev. rep_lia. }
    rewrite Ev.
    forward.
    rewrite memczero_byte by exact Hb. rewrite <- (Eres i Hi).
    rewrite upd_Znth_next_byte by assumption.
    forward. forward.
    Exists (i + 1). entailer!.
    do 2 f_equal. lia.
  - assert (i = len).
    { apply repr_inj_unsigned64 in HRE; rep_lia. }
    subst i.
    rewrite sublist_nil, app_nil_r, sublist_same by lia.
    forward.
    change (if flag then repeat 0 (Z.to_nat len) else bs) with res.
    unfold bytes_at. rewrite Lres. entailer!.
Qed.
