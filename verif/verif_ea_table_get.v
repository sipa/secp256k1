(** secp521r1_ecmult_table_verify, secp521r1_ecmult_table_get_ge and
    secp521r1_ecmult_table_get_ge_storage: the entry of a table of odd multiples for a digit. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.group_tac.
Require Import fv521.gs_tac fv521.gb_spec fv521.gb_array fv521.spec_ecmult fv521.ea_table.

Definition Gprog : funspecs :=
  [fe_negate_spec; ge_copy_spec; ge_from_storage_spec; ecmult_table_verify_spec].

Lemma body_ecmult_table_verify : semax_body Vprog Gprog f_secp521r1_ecmult_table_verify ecmult_table_verify_spec.
Proof. start_function. forward. entailer!. Qed.

(** The entry of the table for a digit. *)
Lemma ge_tab_entry_pos : forall l n x y inf, 0 < n ->
  Znth ((Z.abs n - 1) / 2) l = (x, y, inf) -> ge_tab_entry l n = (x, y, inf).
Proof.
  intros l n x y inf Hn E. unfold ge_tab_entry. rewrite E.
  destruct (Z.ltb_spec 0 n); [reflexivity | lia].
Qed.

Lemma ge_tab_entry_neg : forall l n x y inf, n <= 0 ->
  Znth ((Z.abs n - 1) / 2) l = (x, y, inf) -> ge_tab_entry l n = (x, - y, inf).
Proof.
  intros l n x y inf Hn E. unfold ge_tab_entry. rewrite E.
  destruct (Z.ltb_spec 0 n); [lia | reflexivity].
Qed.

(** The C divisions that give the index. *)
Lemma divs_index_pos : forall n, 0 < n <= Int.max_signed ->
  Int.divs (Int.repr (n - 1)) (Int.repr 2) = Int.repr ((Z.abs n - 1) / 2).
Proof.
  intros. unfold Int.divs. rewrite !Int.signed_repr by rep_lia.
  rewrite tab_index_pos by lia. reflexivity.
Qed.

Lemma divs_index_neg : forall n, Int.min_signed < n < 0 ->
  Int.divs (Int.repr (- n - 1)) (Int.repr 2) = Int.repr ((Z.abs n - 1) / 2).
Proof.
  intros. unfold Int.divs. rewrite !Int.signed_repr by rep_lia.
  rewrite tab_index_neg by lia. reflexivity.
Qed.

Lemma body_ecmult_table_get_ge : semax_body Vprog Gprog f_secp521r1_ecmult_table_get_ge ecmult_table_get_ge_spec.
Proof.
  start_function.
  rename H into Hodd. rename H0 into Hn. rename H1 into Hidx.
  pose proof (tab_index_range n Hodd) as Hidx0.
  pose proof (tab_index_le n) as Hidx1.
  unfold ge_array_m. Intros. rename H into FCp.
  assert (Hp : isptr pre) by (destruct FCp; assumption).
  forward_call (n, w).
  set (k := (Z.abs n - 1) / 2) in *.
  rewrite (elems_take 152 (ge_at_m shp 1 false 1 false) l k pre) by (auto; lia).
  destruct (Znth k l) as [[x y] inf] eqn:Ek. cbn [ge_at_m]. Intros.
  forward_if.
  - pose proof (divs_index_pos n ltac:(lia)) as Hd. fold k in Hd.
    forward_call (r, offset_val (152 * k) pre, shr, shp, 1, false, 1, false, x, y, inf, false).
    { match goal with Hx : _ /\ Int.repr 2 = Int.mone |- _ =>
        destruct Hx as [_ Hx]; discriminate Hx end. }
    { entailer!. rewrite Hd, sem_add_pi' by (auto; rep_lia). reflexivity. }
    sep_apply (ge_rep_m_mono shr 1 false 1 false 1 false 2 false x y inf r);
      [ first [lia | discriminate] .. | ].
    unfold ge_array_m. rewrite (ge_tab_entry_pos l n x y inf ltac:(lia) Ek).
    rewrite (elems_take 152 (ge_at_m shp 1 false 1 false) l k pre) by (auto; lia).
    rewrite Ek. cbn [ge_at_m]. entailer!.
  - pose proof (odd_nonpos_neg n Hodd ltac:(lia)) as Hneg.
    pose proof (divs_index_neg n ltac:(lia)) as Hd. fold k in Hd.
    forward_call (r, offset_val (152 * k) pre, shr, shp, 1, false, 1, false, x, y, inf, false).
    { split; [intros [_ Hx]; discriminate Hx | change (Int.signed Int.zero) with 0; rep_lia]. }
    { entailer!. rewrite Hd, sem_add_pi' by (auto; rep_lia). reflexivity. }
    rewrite (ge_rep_m_eq shr 1 false 1 false x y inf r). Intros.
    gs_step.
    ge_fold_m r.
    unfold ge_array_m. rewrite (ge_tab_entry_neg l n x y inf ltac:(lia) Ek).
    rewrite (elems_take 152 (ge_at_m shp 1 false 1 false) l k pre) by (auto; lia).
    rewrite Ek. cbn [ge_at_m]. entailer!.
Qed.

Lemma body_ecmult_table_get_ge_storage : semax_body Vprog Gprog f_secp521r1_ecmult_table_get_ge_storage ecmult_table_get_ge_storage_spec.
Proof.
  start_function.
  rename H into Hodd. rename H0 into Hn. rename H1 into Hidx.
  pose proof (tab_index_range n Hodd) as Hidx0.
  pose proof (tab_index_le n) as Hidx1.
  unfold ge_storage_array. Intros. rename H into FCp.
  assert (Hp : isptr pre) by (destruct FCp; assumption).
  forward_call (n, w).
  set (k := (Z.abs n - 1) / 2) in *.
  rewrite (elems_take 144 (ge_storage_at shp) l k pre) by (auto; lia).
  change (ge_storage_at shp (Znth k l) (offset_val (144 * k) pre))
    with (ge_storage_rep shp (fst (Znth k l)) (snd (Znth k l)) (offset_val (144 * k) pre)).
  Intros.
  forward_if.
  - pose proof (divs_index_pos n ltac:(lia)) as Hd. fold k in Hd.
    forward_call (r, offset_val (144 * k) pre, shr, shp, fst (Znth k l), snd (Znth k l)).
    { match goal with Hx : _ /\ Int.repr 2 = Int.mone |- _ =>
        destruct Hx as [_ Hx]; discriminate Hx end. }
    { entailer!. rewrite Hd, sem_add_pi' by (auto; rep_lia). reflexivity. }
    sep_apply (ge_rep_m_mono shr 1 true 1 true 1 true 2 false (fst (Znth k l)) (snd (Znth k l))
                 false r); [ first [lia | discriminate | auto] .. | ].
    destruct (Z.ltb_spec 0 n); [|lia].
    unfold ge_storage_array.
    rewrite (elems_take 144 (ge_storage_at shp) l k pre) by (auto; lia).
    change (ge_storage_at shp (Znth k l) (offset_val (144 * k) pre))
      with (ge_storage_rep shp (fst (Znth k l)) (snd (Znth k l)) (offset_val (144 * k) pre)).
    entailer!.
  - pose proof (odd_nonpos_neg n Hodd ltac:(lia)) as Hneg.
    pose proof (divs_index_neg n ltac:(lia)) as Hd. fold k in Hd.
    forward_call (r, offset_val (144 * k) pre, shr, shp, fst (Znth k l), snd (Znth k l)).
    { split; [intros [_ Hx]; discriminate Hx | change (Int.signed Int.zero) with 0; rep_lia]. }
    { entailer!. rewrite Hd, sem_add_pi' by (auto; rep_lia). reflexivity. }
    rewrite (ge_rep_m_eq shr 1 true 1 true _ _ false r). Intros.
    gs_step.
    ge_fold_m r.
    destruct (Z.ltb_spec 0 n); [lia|].
    unfold ge_storage_array.
    rewrite (elems_take 144 (ge_storage_at shp) l k pre) by (auto; lia).
    change (ge_storage_at shp (Znth k l) (offset_val (144 * k) pre))
      with (ge_storage_rep shp (fst (Znth k l)) (snd (Znth k l)) (offset_val (144 * k) pre)).
    entailer!.
Qed.
