(** The initial memory of a read-only table of secp521r1_ge_storage whose initializer is a
    list of 64-bit words is the array of stored group elements of spec_ecmult.v
    ([ge_storage_array]) with the coordinates that [decode_table] of pg_decode.v computes from
    the initializer, if these are in [0, p). *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.gb_spec.
Require Import fv521.by_spec fv521.spec_ecmult fv521.gl_globals.
Require Import fv521.pg_curve fv521.pg_decode.

Local Open Scope logic.

(** An address that is aligned to 8 with 144 bytes of room can hold a
    secp521r1_ge_storage. *)
Lemma ge_storage_ptr_compatible : forall b ofs,
  (8 | Ptrofs.unsigned ofs) -> Ptrofs.unsigned ofs + 144 < Ptrofs.modulus ->
  field_compatible t_ge_storage [] (Vptr b ofs).
Proof.
  intros b ofs Hal Hsz. split; [exact I|]. split; [reflexivity|].
  split; [|split; [|exact I]].
  - red. change (sizeof t_ge_storage) with 144. lia.
  - red. apply la_env_cs_sound; [reflexivity|].
    unfold is_aligned, is_aligned_aux. apply andb_true_intro. split; [reflexivity|].
    change (hardware_alignof ha_env_cs t_ge_storage) with 8.
    apply Z.eqb_eq. apply Z.mod_divide; [lia | exact Hal].
Qed.

Lemma map_repr_unsigned : forall l : list int64, map Int64.repr (map Int64.unsigned l) = l.
Proof.
  induction l as [|x l IH]; cbn [map]; [reflexivity|].
  rewrite Int64.repr_unsigned, IH. reflexivity.
Qed.

Lemma unsigned_is_u64 : forall l : list int64, Forall is_u64 (map Int64.unsigned l).
Proof.
  induction l as [|x l IH]; cbn [map]; constructor; [|exact IH].
  pose proof (Int64.unsigned_range x) as H. unfold is_u64.
  change Int64.modulus with (2 ^ 64) in H. exact H.
Qed.

(** 18 words, 9 for each coordinate, are a secp521r1_ge_storage. *)
Lemma words18_ge_storage : forall sh (xw yw : list int64) p,
  Zlength xw = 9 -> Zlength yw = 9 ->
  0 <= storage_val (map Int64.unsigned xw) < p521 ->
  0 <= storage_val (map Int64.unsigned yw) < p521 ->
  field_compatible t_ge_storage [] p ->
  data_at sh (tarray tulong 18) (map Vlong (xw ++ yw)) p
  |-- ge_storage_rep sh (storage_val (map Int64.unsigned xw))
        (storage_val (map Int64.unsigned yw)) p.
Proof.
  intros sh xw yw p Hx Hy Rx Ry FC.
  destruct (ge_storage_compatible p FC) as [FCx FCy].
  assert (Hp : isptr p) by (destruct FC; assumption).
  assert_PROP (field_compatible (tarray tulong 18) [] p) as FA by entailer!.
  rewrite map_app.
  rewrite (split2_data_at_Tarray_app 9 18 sh tulong (map Vlong xw) (map Vlong yw) p)
    by (rewrite Zlength_map; lia).
  rewrite (arr_field_address0 tulong 18 p 9 FA) by lia.
  change (sizeof tulong * 9)%Z with 72. change (18 - 9) with 9.
  unfold ge_storage_rep, fe_storage_rep.
  Exists (map Int64.unsigned xw) (map Int64.unsigned yw).
  rewrite !fe_storage_array by assumption.
  rewrite isptr_offset_val_zero by assumption.
  unfold u64s. rewrite !map_repr_unsigned.
  pose proof (unsigned_is_u64 xw). pose proof (unsigned_is_u64 yw).
  assert (storage_val (map Int64.unsigned xw) = storage_val (map Int64.unsigned xw) mod p521)
    by (symmetry; apply Z.mod_small; assumption).
  assert (storage_val (map Int64.unsigned yw) = storage_val (map Int64.unsigned yw) mod p521)
    by (symmetry; apply Z.mod_small; assumption).
  rewrite !Zlength_map.
  entailer!.
Qed.

(** A list of [Init_int64] at an aligned address: one stored group element for every 18
    words. *)
Lemma init_ge_storage_elems : forall gv sh b (n : nat) (xs : list int64) ofs,
  Zlength xs = (18 * Z.of_nat n)%Z ->
  (8 | Ptrofs.unsigned ofs) ->
  (Ptrofs.unsigned ofs + 144 * Z.of_nat n < Ptrofs.modulus)%Z ->
  forallb coord_ok (decode_ge (map Int64.unsigned xs)) = true ->
  init_data_list2pred gv (map Init_int64 xs) sh (Vptr b ofs)
  |-- elems 144 (ge_storage_at sh) (decode_ge (map Int64.unsigned xs)) (Vptr b ofs).
Proof.
  intros gv sh b. induction n as [|n IH]; intros xs ofs Hlen Hal Hsz Hc.
  - destruct xs as [|x xs]; [|rewrite Zlength_cons in Hlen; pose proof (Zlength_nonneg xs); lia].
    cbn [map init_data_list2pred decode_ge elems]. apply derives_refl.
  - destruct xs as [|x0 [|x1 [|x2 [|x3 [|x4 [|x5 [|x6 [|x7 [|x8 [|y0 [|y1 [|y2 [|y3 [|y4
        [|y5 [|y6 [|y7 [|y8 xs]]]]]]]]]]]]]]]]]];
      try (exfalso; repeat rewrite Zlength_cons in Hlen; rewrite Zlength_nil in Hlen; lia).
    assert (Hlen' : Zlength xs = (18 * Z.of_nat n)%Z) by (repeat rewrite Zlength_cons in Hlen; lia).
    pose proof (Ptrofs.unsigned_range ofs) as Hofs.
    change (map Init_int64 (x0 :: x1 :: x2 :: x3 :: x4 :: x5 :: x6 :: x7 :: x8 ::
                            y0 :: y1 :: y2 :: y3 :: y4 :: y5 :: y6 :: y7 :: y8 :: xs))
      with (map Init_int64 [x0; x1; x2; x3; x4; x5; x6; x7; x8;
                            y0; y1; y2; y3; y4; y5; y6; y7; y8] ++ map Init_int64 xs).
    rewrite init_data_list2pred_app.
    change (init_data_list_size
              (map Init_int64 [x0; x1; x2; x3; x4; x5; x6; x7; x8;
                               y0; y1; y2; y3; y4; y5; y6; y7; y8])) with 144.
    change (decode_ge (map Int64.unsigned
              (x0 :: x1 :: x2 :: x3 :: x4 :: x5 :: x6 :: x7 :: x8 ::
               y0 :: y1 :: y2 :: y3 :: y4 :: y5 :: y6 :: y7 :: y8 :: xs)))
      with ((storage_val (map Int64.unsigned [x0; x1; x2; x3; x4; x5; x6; x7; x8]),
             storage_val (map Int64.unsigned [y0; y1; y2; y3; y4; y5; y6; y7; y8])) ::
            decode_ge (map Int64.unsigned xs)) in Hc |- *.
    cbn [forallb] in Hc. apply andb_prop in Hc. destruct Hc as [Hc0 Hc].
    apply coord_ok_sound in Hc0. cbn [fst snd] in Hc0. destruct Hc0 as [Rx Ry].
    cbn [elems]. apply sepcon_derives.
    + eapply derives_trans;
        [apply (init_int64_array gv sh Unsigned b
                  [x0; x1; x2; x3; x4; x5; x6; x7; x8; y0; y1; y2; y3; y4; y5; y6; y7; y8] ofs)|].
      * exact Hal.
      * change (Zlength [x0; x1; x2; x3; x4; x5; x6; x7; x8;
                         y0; y1; y2; y3; y4; y5; y6; y7; y8]) with 18. lia.
      * change (Zlength [x0; x1; x2; x3; x4; x5; x6; x7; x8;
                         y0; y1; y2; y3; y4; y5; y6; y7; y8]) with 18.
        unfold ge_storage_at. cbn [fst snd].
        apply (words18_ge_storage sh [x0; x1; x2; x3; x4; x5; x6; x7; x8]
                 [y0; y1; y2; y3; y4; y5; y6; y7; y8]); try reflexivity; try assumption.
        apply ge_storage_ptr_compatible; [exact Hal | lia].
    + cbn [offset_val].
      assert (Ho : Ptrofs.unsigned (Ptrofs.add ofs (Ptrofs.repr 144)) = Ptrofs.unsigned ofs + 144).
      { unfold Ptrofs.add. rewrite (Ptrofs.unsigned_repr 144) by rep_lia.
        apply Ptrofs.unsigned_repr. rep_lia. }
      apply IH; [exact Hlen' | | | exact Hc].
      * rewrite Ho. apply Z.divide_add_r; [exact Hal | exists 18; reflexivity].
      * rewrite Ho. lia.
Qed.

(** A read-only global table of [n] secp521r1_ge_storage. *)
Lemma ge_storage_table_init : forall gv i (v : globvar type) n,
  headptr (gv i) ->
  gvar_volatile v = false -> gvar_readonly v = true ->
  forallb is_init_int64 (gvar_init v) = true ->
  Zlength (gvar_init v) = (18 * n)%Z ->
  Zlength (decode_table (gvar_init v)) = n ->
  (144 * n < Ptrofs.modulus)%Z ->
  forallb coord_ok (decode_table (gvar_init v)) = true ->
  globvar2pred gv (i, v) |-- ge_storage_array Ers (decode_table (gvar_init v)) (gv i).
Proof.
  intros gv i v n Hp Hvol Hro Hall Hlen Hn Hsz Hc.
  assert (Hn0 : 0 <= n) by (rewrite <- Hn; apply Zlength_nonneg).
  unfold globvar2pred, ge_storage_array. cbn [fst snd]. rewrite Hvol, Hro.
  apply andp_right.
  - apply prop_right. rewrite Hn. apply headptr_field_compatible; auto.
    + exact I.
    + change (sizeof (tarray t_ge_storage n)) with (144 * Z.max 0 n)%Z.
      rewrite Z.max_r by lia. exact Hsz.
    + apply la_env_cs_sound; reflexivity.
  - unfold decode_table in *. rewrite (init_int64_map _ Hall) at 1.
    destruct Hp as [b ->].
    apply (init_ge_storage_elems gv Ers b (Z.to_nat n)).
    + rewrite Zlength_map, Z2Nat.id by lia. exact Hlen.
    + rewrite Ptrofs.unsigned_zero. apply Z.divide_0_r.
    + rewrite Ptrofs.unsigned_zero, Z2Nat.id by lia. lia.
    + exact Hc.
Qed.
