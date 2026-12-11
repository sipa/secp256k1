(** Lemmas for the proofs of secp521r1_ecmult and secp521r1_ecmult_strauss_wnaf: single objects
    as arrays of one element, parts of arrays, the array of states of the points, and the
    entries of the tables for a digit. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.gb_spec.
Require Import fv521.gb_array fv521.spec_modinv fv521.spec_scalar fv521.sc_lemmas.
Require Import fv521.spec_ecmult fv521.ecm_lemmas fv521.cg_group fv521.ec_strauss.

(** ** Arrays of one element *)

Lemma fc_array_1 : forall sh t p, data_at_ sh t p |-- !! field_compatible (tarray t 1) [] p.
Proof.
  intros. change (data_at_ sh t p) with (data_at sh t (default_val t) p).
  rewrite <- (data_at_singleton_array_eq sh t (default_val t) [default_val t]) by reflexivity.
  entailer!.
Qed.

Lemma gej_array_1 : forall sh X Y Zc inf a,
  gej_rep sh X Y Zc inf a |-- gej_array sh [(X, Y, Zc, inf)] a.
Proof.
  intros. unfold gej_array. cbn [elems gej_at].
  assert_PROP (field_compatible (tarray t_gej 1) [] a) as FC.
  { sep_apply (gej_rep_forget sh X Y Zc inf a). apply fc_array_1. }
  entailer!.
Qed.

Lemma gej_array_1_inv : forall sh X Y Zc inf a,
  gej_array sh [(X, Y, Zc, inf)] a |-- gej_rep sh X Y Zc inf a.
Proof. intros. unfold gej_array. cbn [elems gej_at]. entailer!. Qed.

Lemma sc_array_1 : forall sh x a, scalar_rep sh x a |-- sc_array sh [x] a.
Proof.
  intros. unfold sc_array. cbn [elems].
  assert_PROP (field_compatible (tarray t_scalar 1) [] a) as FC.
  { sep_apply (scalar_rep_data_at_ sh x a). apply fc_array_1. }
  entailer!.
Qed.

Lemma sc_array_1_inv : forall sh x a, sc_array sh [x] a |-- scalar_rep sh x a.
Proof. intros. unfold sc_array. cbn [elems]. entailer!. Qed.

(** ** Parts of arrays *)

Lemma uninit_split : forall sh t n k p, 0 <= k <= n -> field_compatible (tarray t n) [] p ->
  data_at_ sh (tarray t n) p =
  (data_at_ sh (tarray t k) p * data_at_ sh (tarray t (n - k)) (offset_val (sizeof t * k) p))%logic.
Proof.
  intros. rewrite (split2_data_at__Tarray_app k n sh t p) by lia.
  rewrite arr_field_address0 by (auto; lia). reflexivity.
Qed.

Lemma fc_prefix : forall t n k p, 0 <= k <= n -> field_compatible (tarray t n) [] p ->
  field_compatible (tarray t k) [] p.
Proof. intros t n k p Hk FC. apply (field_compatible_Tarray_split t k n p Hk) in FC. apply FC. Qed.

Lemma fc_suffix : forall t n k p, 0 <= k <= n -> field_compatible (tarray t n) [] p ->
  field_compatible (tarray t (n - k)) [] (offset_val (sizeof t * k) p).
Proof.
  intros t n k p Hk FC. pose proof FC as FC'.
  apply (field_compatible_Tarray_split t k n p Hk) in FC'. destruct FC' as [_ FC'].
  rewrite arr_field_address0 in FC' by (auto; lia). exact FC'.
Qed.

(** The next 8 elements of the part of prej that is not written yet. *)
Lemma gej_uninit_take8 : forall n no p, 0 <= no < n ->
  data_at_ Tsh (tarray t_gej (8 * (n - no))) (offset_val (224 * (8 * no)) p)
  |-- data_at_ Tsh (tarray t_gej 8) (offset_val (224 * (8 * no)) p) *
      data_at_ Tsh (tarray t_gej (8 * (n - (no + 1)))) (offset_val (224 * (8 * (no + 1))) p).
Proof.
  intros.
  assert_PROP (field_compatible (tarray t_gej (8 * (n - no))) [] (offset_val (224 * (8 * no)) p))
    as FC by entailer!.
  rewrite (uninit_split Tsh t_gej (8 * (n - no)) 8) by (auto; lia).
  rewrite offset_offset_val. change (sizeof t_gej) with 224.
  replace (8 * (n - no) - 8) with (8 * (n - (no + 1))) by lia.
  replace (224 * (8 * no) + 224 * 8) with (224 * (8 * (no + 1))) by lia. apply derives_refl.
Qed.

Lemma gej_array_intro : forall sh l n p, field_compatible (tarray t_gej n) [] p -> Zlength l <= n ->
  elems 224 (gej_at sh) l p |-- gej_array sh l p.
Proof.
  intros. unfold gej_array. apply andp_right; [apply prop_right | apply derives_refl].
  apply (fc_prefix t_gej n); [pose proof (Zlength_nonneg l); lia | assumption].
Qed.

(** The arrays prej and pre_a at the end. *)
Lemma gej_tab_forget : forall n no tab p, field_compatible (tarray t_gej (8 * n)) [] p ->
  0 <= no <= n -> Zlength tab = 8 * no ->
  gej_array Tsh tab p * data_at_ Tsh (tarray t_gej (8 * (n - no))) (offset_val (224 * (8 * no)) p)
  |-- data_at_ Tsh (tarray t_gej (8 * n)) p.
Proof.
  intros n no tab p FC Hno Hlen. sep_apply (gej_array_forget Tsh tab p).
  rewrite (uninit_split Tsh t_gej (8 * n) (8 * no) p) by (auto; lia).
  rewrite Hlen. change (sizeof t_gej) with 224.
  replace (8 * n - 8 * no) with (8 * (n - no)) by lia. cancel.
Qed.

Lemma ge_tab_forget : forall n no l p, field_compatible (tarray t_ge (8 * n)) [] p ->
  0 <= no <= n -> Zlength l = 8 * no ->
  ge_array_m Tsh 1 false 1 false l p *
  data_at_ Tsh (tarray t_ge (8 * (n - no))) (offset_val (152 * (8 * no)) p)
  |-- data_at_ Tsh (tarray t_ge (8 * n)) p.
Proof.
  intros n no l p FC Hno Hlen. sep_apply (ge_array_m_forget Tsh 1 false 1 false l p); [lia..|].
  rewrite (uninit_split Tsh t_ge (8 * n) (8 * no) p) by (auto; lia).
  rewrite Hlen. change (sizeof t_ge) with 152.
  replace (8 * n - 8 * no) with (8 * (n - no)) by lia. cancel.
Qed.

Lemma ge_uninit_take : forall n no p, field_compatible (tarray t_ge (8 * n)) [] p -> 0 <= no <= n ->
  data_at_ Tsh (tarray t_ge (8 * n)) p
  |-- data_at_ Tsh (tarray t_ge (8 * no)) p *
      data_at_ Tsh (tarray t_ge (8 * (n - no))) (offset_val (152 * (8 * no)) p).
Proof.
  intros n no p FC Hno. rewrite (uninit_split Tsh t_ge (8 * n) (8 * no) p) by (auto; lia).
  change (sizeof t_ge) with 152. replace (8 * n - 8 * no) with (8 * (n - no)) by lia. cancel.
Qed.

(** A table from element [k] on, as an array. *)
Lemma ge_array_m_suffix : forall sh mx nx my ny l k p, 0 <= k <= Zlength l ->
  ge_array_m sh mx nx my ny l p
  |-- elems 152 (ge_at_m sh mx nx my ny) (sublist 0 k l) p *
      ge_array_m sh mx nx my ny (sublist k (Zlength l) l) (offset_val (152 * k) p).
Proof.
  intros sh mx nx my ny l k p Hk. unfold ge_array_m. Intros. rename H into FC.
  assert (Hp : isptr p) by (destruct FC; assumption).
  assert (E : l = sublist 0 k l ++ sublist k (Zlength l) l).
  { rewrite <- sublist_split by lia. rewrite sublist_same by lia. reflexivity. }
  rewrite E at 1. rewrite elems_app by assumption.
  rewrite !Zlength_sublist by lia. rewrite Z.sub_0_r.
  apply (fc_suffix t_ge (Zlength l) k p Hk) in FC. change (sizeof t_ge) with 152 in FC.
  entailer!.
Qed.

Lemma ge_array_m_join : forall sh mx nx my ny l k p, 0 <= k <= Zlength l ->
  field_compatible (tarray t_ge (Zlength l)) [] p ->
  elems 152 (ge_at_m sh mx nx my ny) (sublist 0 k l) p *
  ge_array_m sh mx nx my ny (sublist k (Zlength l) l) (offset_val (152 * k) p)
  |-- ge_array_m sh mx nx my ny l p.
Proof.
  intros sh mx nx my ny l k p Hk FC. unfold ge_array_m. Intros.
  assert (Hp : isptr p) by (destruct FC; assumption).
  assert (E : l = sublist 0 k l ++ sublist k (Zlength l) l).
  { rewrite <- sublist_split by lia. rewrite sublist_same by lia. reflexivity. }
  rewrite E at 5. rewrite elems_app by assumption.
  rewrite !Zlength_sublist by lia. rewrite Z.sub_0_r.
  entailer!.
Qed.

(** ** The array of the states of the points *)

Lemma sps_split : forall n (l : list (list val * val)) j ps, 0 <= j < n -> Zlength l = n ->
  field_compatible (tarray t_strauss_point_state n) [] ps ->
  data_at Tsh (tarray t_strauss_point_state n) l ps =
  (data_at Tsh (tarray t_strauss_point_state j) (sublist 0 j l) ps *
   data_at Tsh t_strauss_point_state (Znth j l) (offset_val (528 * j) ps) *
   data_at Tsh (tarray t_strauss_point_state (n - (j + 1))) (sublist (j + 1) n l)
     (offset_val (528 * (j + 1)) ps))%logic.
Proof.
  intros n l j ps Hj Hl FC.
  rewrite (@split3_data_at_Tarray CompSpecs Tsh t_strauss_point_state n j (j + 1) l l
             (sublist 0 j l) (sublist j (j + 1) l) (sublist (j + 1) n l));
    [ | split; [reflexivity | exact I] | lia | change (j + 1 <= n <= Zlength l); lia
      | change (l = sublist 0 n l); rewrite sublist_same by lia; reflexivity | reflexivity .. ].
  change (Tarray t_strauss_point_state n noattr) with (tarray t_strauss_point_state n).
  rewrite !arr_field_address0 by (auto; lia).
  rewrite (sublist_len_1 j) by lia. replace (j + 1 - j) with 1 by lia.
  change (Tarray t_strauss_point_state 1 noattr) with (tarray t_strauss_point_state 1).
  rewrite (@data_at_singleton_array_eq CompSpecs Tsh t_strauss_point_state (Znth j l)
             [Znth j l]) by reflexivity.
  reflexivity.
Qed.

(** A state as its members: the digits, the padding and the number of digits. *)
Lemma sps_elem_split : forall (wv : list val) (b : val) q,
  data_at Tsh t_strauss_point_state (wv, b) q =
  (data_at Tsh (tarray tschar 521) wv q *
   (spacer Tsh 521 524 q * field_at Tsh t_strauss_point_state [StructField _bits_na] b q))%logic.
Proof.
  intros. unfold_data_at (@data_at CompSpecs Tsh t_strauss_point_state (wv, b) q).
  rewrite (field_at_data_at Tsh t_strauss_point_state [StructField _wnaf_na]).
  apply pred_ext.
  - assert_PROP (field_compatible t_strauss_point_state [StructField _wnaf_na] q) as FC
      by entailer!.
    rewrite field_address_offset by assumption.
    change (nested_field_offset t_strauss_point_state (DOT _wnaf_na)) with 0.
    change (nested_field_type t_strauss_point_state (DOT _wnaf_na)) with (tarray tschar 521).
    rewrite isptr_offset_val_zero by (destruct FC; assumption). cancel.
  - assert_PROP (field_compatible t_strauss_point_state [StructField _bits_na] q) as FC
      by entailer!.
    assert (FC' : field_compatible t_strauss_point_state [StructField _wnaf_na] q).
    { destruct FC as (? & ? & ? & ? & ?). repeat split; auto. compute. left. reflexivity. }
    rewrite field_address_offset by assumption.
    change (nested_field_offset t_strauss_point_state (DOT _wnaf_na)) with 0.
    change (nested_field_type t_strauss_point_state (DOT _wnaf_na)) with (tarray tschar 521).
    rewrite isptr_offset_val_zero by (destruct FC; assumption). cancel.
Qed.

(** The array without the digits of the state [j]. *)
Definition sps_hole (n : Z) (l : list (list val * val)) (j : Z) (ps : val) : mpred :=
  !! field_compatible (tarray t_strauss_point_state n) [] ps &&
  (data_at Tsh (tarray t_strauss_point_state j) (sublist 0 j l) ps *
   (spacer Tsh 521 524 (offset_val (528 * j) ps) *
    field_at Tsh t_strauss_point_state [StructField _bits_na] (snd (Znth j l))
      (offset_val (528 * j) ps)) *
   data_at Tsh (tarray t_strauss_point_state (n - (j + 1))) (sublist (j + 1) n l)
     (offset_val (528 * (j + 1)) ps))%logic.

Lemma sps_take_wnaf : forall n (l : list (list val * val)) j ps, 0 <= j < n -> Zlength l = n ->
  data_at Tsh (tarray t_strauss_point_state n) l ps
  |-- data_at Tsh (tarray tschar 521) (fst (Znth j l)) (offset_val (528 * j) ps) *
      sps_hole n l j ps.
Proof.
  intros n l j ps Hj Hl. unfold sps_hole.
  assert_PROP (field_compatible (tarray t_strauss_point_state n) [] ps) as FC by entailer!.
  rewrite (sps_split n l j ps Hj Hl FC).
  destruct (Znth j l) as [wv b]. rewrite sps_elem_split. cbn [fst snd]. entailer!.
Qed.

Lemma sps_put_wnaf : forall n (l : list (list val * val)) j v ps, 0 <= j < n -> Zlength l = n ->
  data_at Tsh (tarray tschar 521) v (offset_val (528 * j) ps) * sps_hole n l j ps
  |-- data_at Tsh (tarray t_strauss_point_state n) (upd_Znth j l (v, snd (Znth j l))) ps.
Proof.
  intros n l j v ps Hj Hl. unfold sps_hole. Intros. rename H into FC.
  rewrite (sps_split n (upd_Znth j l (v, snd (Znth j l))) j ps Hj)
    by (auto; rewrite Zlength_upd_Znth; assumption).
  rewrite upd_Znth_same by lia. rewrite sublist_upd_Znth_l by lia.
  rewrite sublist_upd_Znth_r by lia.
  rewrite sps_elem_split. cancel.
Qed.

(** The states of the points that are kept, then states that are not written yet. *)
Definition sps_val (t : list Z * point) : list val * val :=
  (map Vint (map Int.repr (fst t)), Vint (Int.repr (wnaf_bits (fst t)))).

Definition sps_vals (kept : list (list Z * point)) (n : Z) : list (list val * val) :=
  map sps_val kept ++ Zrepeat (default_val t_strauss_point_state) (n - Zlength kept).

Lemma sps_vals_Zlength : forall kept n, Zlength kept <= n -> Zlength (sps_vals kept n) = n.
Proof.
  intros. unfold sps_vals. rewrite Zlength_app, Zlength_map, Zlength_Zrepeat by lia. lia.
Qed.

Lemma sps_vals_Znth_new : forall (d : Inhabitant (list val * val)) kept n, Zlength kept < n ->
  @Znth _ d (Zlength kept) (sps_vals kept n) = default_val t_strauss_point_state.
Proof.
  intros. unfold sps_vals. rewrite app_Znth2 by (rewrite Zlength_map; lia).
  rewrite Zlength_map, Z.sub_diag. apply Znth_Zrepeat. lia.
Qed.

Lemma sps_vals_Znth : forall (d : Inhabitant (list val * val)) kept n j,
  0 <= j < Zlength kept -> @Znth _ d j (sps_vals kept n) = sps_val (Znth j kept).
Proof.
  intros. unfold sps_vals. rewrite app_Znth1 by (rewrite Zlength_map; lia).
  apply Znth_map. lia.
Qed.

Lemma sps_vals_Znth_last : forall (d : Inhabitant (list val * val)) kept t n,
  @Znth _ d (Zlength kept) (sps_vals (kept ++ [t]) n) = sps_val t.
Proof.
  intros. pose proof (Zlength_nonneg kept).
  rewrite sps_vals_Znth by (rewrite Zlength_app, Zlength_cons, Zlength_nil; lia).
  rewrite app_Znth2 by lia. rewrite Z.sub_diag. reflexivity.
Qed.

Lemma sps_vals_upd : forall kept n t, Zlength kept < n ->
  upd_Znth (Zlength kept) (sps_vals kept n) (sps_val t) = sps_vals (kept ++ [t]) n.
Proof.
  intros. unfold sps_vals.
  rewrite upd_Znth_app2 by (rewrite Zlength_map, Zlength_Zrepeat; lia).
  rewrite Zlength_map, Z.sub_diag, map_app, <- app_assoc. f_equal.
  rewrite Zlength_app, Zlength_cons, Zlength_nil.
  replace (n - Zlength kept) with (1 + (n - (Zlength kept + 1))) by lia.
  pose proof (Zlength_nonneg kept).
  rewrite <- Zrepeat_app by lia.
  change (Zrepeat (default_val t_strauss_point_state) 1)
    with [default_val t_strauss_point_state].
  cbn [map app]. rewrite upd_Znth0. reflexivity.
Qed.

Lemma sps_vals_nil : forall n, sps_vals [] n = Zrepeat (default_val t_strauss_point_state) n.
Proof. intros. unfold sps_vals. rewrite Zlength_nil, Z.sub_0_r. reflexivity. Qed.

(** The digits of the next state that is not written yet. *)
Lemma sps_take_new : forall n kept ps, Zlength kept < n ->
  data_at Tsh (tarray t_strauss_point_state n) (sps_vals kept n) ps
  |-- data_at_ Tsh (tarray tschar 521) (offset_val (528 * Zlength kept) ps) *
      sps_hole n (sps_vals kept n) (Zlength kept) ps.
Proof.
  intros n kept ps H. pose proof (Zlength_nonneg kept).
  sep_apply (sps_take_wnaf n (sps_vals kept n) (Zlength kept) ps);
    [lia | apply sps_vals_Zlength; lia |].
  rewrite sps_vals_Znth_new by lia. apply derives_refl.
Qed.

Lemma sps_put_new : forall n kept ds ps, Zlength kept < n ->
  data_at Tsh (tarray tschar 521) (map Vint (map Int.repr ds))
    (offset_val (528 * Zlength kept) ps) *
  sps_hole n (sps_vals kept n) (Zlength kept) ps
  |-- data_at Tsh (tarray t_strauss_point_state n)
        (upd_Znth (Zlength kept) (sps_vals kept n) (map Vint (map Int.repr ds), Vundef)) ps.
Proof.
  intros n kept ds ps H. pose proof (Zlength_nonneg kept).
  sep_apply (sps_put_wnaf n (sps_vals kept n) (Zlength kept) (map Vint (map Int.repr ds)) ps);
    [lia | apply sps_vals_Zlength; lia |].
  rewrite sps_vals_Znth_new by lia. apply derives_refl.
Qed.

(** ** The entry of a table for a digit *)

Lemma ge_pt_neg : forall P x y inf, ge_pt P x y inf -> ge_pt (pt_neg P) x (- y) inf.
Proof.
  intros [|px py] x y inf; cbn [ge_pt pt_neg]; [tauto|]. intros (Hi & Hx & Hy).
  repeat split; auto. rewrite Hy. reflexivity.
Qed.

Lemma odd_half : forall m, 0 < m -> m mod 2 = 1 -> 2 * ((m - 1) / 2) + 1 = m.
Proof.
  intros m Hm H. pose proof (Z.div_mod m 2 ltac:(lia)) as E. rewrite H in E.
  replace (m - 1) with ((m / 2) * 2) by lia. rewrite Z.div_mul by lia. lia.
Qed.

(** If the entry k = (|n| - 1) / 2 is (2 k + 1) A, then the entry for the odd digit n, with
    the opposite y for a negative digit, is n A. *)
Lemma tab_entry_pt : forall A x y inf n k, ge_pt (pt_mul (2 * k + 1) A) x y inf ->
  Z.odd n = true -> k = (Z.abs n - 1) / 2 ->
  ge_pt (pt_mul n A) x (if 0 <? n then y else - y) inf.
Proof.
  intros A x y inf n k H Ho Hk.
  assert (Hm : Z.abs n mod 2 = 1).
  { apply odd_mod2. destruct (Z.abs_spec n) as [[_ E] | [_ E]]; rewrite E;
      [exact Ho | rewrite Z.odd_opp; exact Ho]. }
  assert (Hn0 : 0 < Z.abs n).
  { destruct (Z.eq_dec n 0) as [-> | ]; [discriminate Ho | lia]. }
  pose proof (odd_half (Z.abs n) Hn0 Hm) as E. rewrite <- Hk in E.
  destruct (Z.ltb_spec 0 n).
  - replace n with (2 * k + 1) by lia. exact H.
  - replace n with (- (2 * k + 1)) by lia.
    apply (ge_pt_eq (pt_neg (pt_mul (2 * k + 1) A))); [symmetry; apply pt_mul_opp|].
    apply ge_pt_neg. exact H.
Qed.

(** The entry of the table of the point [j] for a digit [n] of its scalar. *)
Lemma kept_entry_pt : forall kept (l' : list (Z * Z * bool)) j n x y inf,
  Forall2 ge_pt_of (tab_pts kept) l' -> 0 <= j < Zlength kept -> wnaf_digit 5 n -> n <> 0 ->
  ge_tab_entry (sublist (8 * j) (Zlength l') l') n = (x, y, inf) ->
  ge_pt (pt_mul n (snd (Znth j kept))) x y inf.
Proof.
  intros kept l' j n x y inf Hl Hj Hd Hn E.
  destruct (wnaf_digit_5_idx n Hd Hn) as (Ho & Hr & Hk).
  pose proof (Forall2_Zlength Hl) as Hlen. rewrite tab_pts_Zlength in Hlen.
  pose proof (tab_pts_ge kept l' j ((Z.abs n - 1) / 2) Hl Hj Hk) as Hc.
  unfold ge_tab_entry in E. rewrite Znth_sublist in E by lia.
  replace ((Z.abs n - 1) / 2 + 8 * j) with (8 * j + (Z.abs n - 1) / 2) in E by lia.
  destruct (Znth (8 * j + (Z.abs n - 1) / 2) l') as [[x0 y0] inf0].
  cbn [ge_pt_of] in Hc.
  pose proof (tab_entry_pt _ _ _ _ n _ Hc Ho eq_refl) as Hc'.
  destruct (0 <? n); inversion E; subst; exact Hc'.
Qed.

(** The entry of a table of the multiples of G for a digit [n]. *)
Lemma g_entry_pt : forall f (l : list (Z * Z)) n A, table_ok f l ->
  (forall i, pt_eq (f i) (pt_mul (2 * i + 1) A)) -> wnaf_digit 14 n -> n <> 0 ->
  ge_pt (pt_mul n A) (fst (Znth ((Z.abs n - 1) / 2) l))
    (if 0 <? n then snd (Znth ((Z.abs n - 1) / 2) l) else - snd (Znth ((Z.abs n - 1) / 2) l))
    false.
Proof.
  intros f l n A [Hlen Hl] Hf Hd Hn.
  destruct (wnaf_digit_14_idx n Hd Hn) as (Ho & Hr & Hk).
  apply (tab_entry_pt A _ _ false n ((Z.abs n - 1) / 2)); [|assumption|reflexivity].
  apply (ge_pt_eq (Aff (fst (Znth ((Z.abs n - 1) / 2) l)) (snd (Znth ((Z.abs n - 1) / 2) l)))).
  - rewrite (Hl _ Hk). apply Hf.
  - cbn [ge_pt]. repeat split; reflexivity.
Qed.

Lemma pre_g_pt_mul : forall i, pt_eq (pre_g_pt i) (pt_mul (2 * i + 1) G521).
Proof. intros. reflexivity. Qed.

Lemma pre_g_261_pt_mul : forall i, pt_eq (pre_g_261_pt i) (pt_mul (2 * i + 1) G261).
Proof. intros. unfold pre_g_261_pt, G261. apply pt_mul_mul, G521_on_curve. Qed.

(** ** The result of a doubling and of an addition, as a group element of a point *)

Lemma gej_is_double : forall sh P Q X Y Zc inf X3 Y3 Z3 r, gej_pt P X Y Zc inf -> on_curve P ->
  (forall P, gej_pt P X Y Zc inf -> pt_odd P -> gej_pt (pt_double P) X3 Y3 Z3 inf) ->
  pt_eq (pt_double P) Q ->
  gej_rep sh X3 Y3 Z3 inf r |-- gej_is sh Q r.
Proof.
  intros sh P Q X Y Zc inf X3 Y3 Z3 r HP Hc H HQ.
  apply gej_is_intro. apply (gej_pt_eq (pt_double P)); [exact HQ|].
  apply H; [exact HP | apply on_curve_pt_odd, Hc].
Qed.

Lemma gej_is_add : forall sh P Q R X1 Y1 Z1 inf1 x2 y2 inf2 X3 Y3 Z3 inf3 r,
  gej_pt P X1 Y1 Z1 inf1 -> on_curve P -> ge_pt Q x2 y2 inf2 ->
  (forall P Q, gej_pt P X1 Y1 Z1 inf1 -> ge_pt Q x2 y2 inf2 -> pt_odd P ->
               gej_pt (pt_add P Q) X3 Y3 Z3 inf3) ->
  pt_eq (pt_add P Q) R ->
  gej_rep sh X3 Y3 Z3 inf3 r |-- gej_is sh R r.
Proof.
  intros sh P Q R X1 Y1 Z1 inf1 x2 y2 inf2 X3 Y3 Z3 inf3 r HP Hc HQ H HR.
  apply gej_is_intro. apply (gej_pt_eq (pt_add P Q)); [exact HR|].
  apply H; [exact HP | exact HQ | apply on_curve_pt_odd, Hc].
Qed.

(** The result [r] when it is the point itself: the point is read before [r] is written. *)
Lemma alias_r_uninit : forall (alias : bool) shr sha la a r,
  (alias = true -> Zlength la = 1 /\ a = r) ->
  (if alias then emp else data_at_ shr t_gej r) * gej_array (if alias then shr else sha) la a
  |-- data_at_ shr t_gej r * (if alias then emp else gej_array sha la a).
Proof.
  intros alias shr sha la a r H. destruct alias; [|cancel].
  destruct (H eq_refl) as [Hl ->].
  destruct la as [|c la]; [rewrite Zlength_nil in Hl; lia|].
  destruct la; [|rewrite !Zlength_cons in Hl; pose proof (Zlength_nonneg la); lia].
  destruct c as [[[X Y] Zc] inf]. sep_apply (gej_array_1_inv shr X Y Zc inf r).
  sep_apply (gej_rep_forget shr X Y Zc inf r). cancel.
Qed.

(** ** The end of the function *)

Lemma sc_array_intro : forall sh xs p, field_compatible (tarray t_scalar (Zlength xs)) [] p ->
  elems 72 (scalar_rep sh) xs p |-- sc_array sh xs p.
Proof. intros. unfold sc_array. entailer!. Qed.

Lemma ecmult_consts_intro : forall gv lg lg261,
  table_ok pre_g_pt lg -> table_ok pre_g_261_pt lg261 ->
  ge_storage_array Ers lg (gv _secp521r1_pre_g) *
  ge_storage_array Ers lg261 (gv _secp521r1_pre_g_261) * modinfo_fe_at gv * sc_order_at gv *
  ctz64_table_at gv
  |-- ecmult_consts gv.
Proof. intros. unfold ecmult_consts, pre_g_at, pre_g_261_at. Exists lg lg261. entailer!. Qed.

(** The digits of a part of the scalar of G, which are there only with a multiple of G. *)
Lemma wnaf_ng_forget : forall (b : bool) ds p,
  (if b then data_at Tsh (tarray tint 262) (map Vint (map Int.repr ds)) p
   else data_at_ Tsh (tarray tint 262) p) |-- data_at_ Tsh (tarray tint 262) p.
Proof. intros. destruct b; [apply data_at_data_at_ | apply derives_refl]. Qed.

(** ** Values of expressions *)

(** The test of a digit: n != 0. *)
Lemma digit_test_true : forall d,
  (if Int.eq (Int.repr d) Int.zero then Int.zero else Int.one) <> Int.zero -> d <> 0.
Proof. intros d H ->. apply H. reflexivity. Qed.

Lemma digit_test_false : forall d, Int.min_signed <= d <= Int.max_signed ->
  (if Int.eq (Int.repr d) Int.zero then Int.zero else Int.one) = Int.zero -> d = 0.
Proof.
  intros d Hd H. pose proof (Int.eq_spec (Int.repr d) Int.zero) as E.
  destruct (Int.eq (Int.repr d) Int.zero); [|discriminate H].
  apply repr_inj_signed in E; [exact E | rep_lia | rep_lia].
Qed.

(** ECMULT_TABLE_SIZE(5), and the offset of the table of the point [j]. *)
Lemma table_size : Int64.shl (Int64.repr (Int.signed (Int.repr 1)))
    (Int64.repr (Int.unsigned (Int.sub (Int.repr 5) (Int.repr 2)))) = Int64.repr 8.
Proof. reflexivity. Qed.

Lemma table_offset : forall sz j, 0 <= j < 2 ^ 57 ->
  Ptrofs.mul (Ptrofs.repr sz)
    (Ptrofs.of_int64
       (Int64.mul (Int64.repr j)
          (Int64.shl (Int64.repr (Int.signed (Int.repr 1)))
             (Int64.repr (Int.unsigned (Int.sub (Int.repr 5) (Int.repr 2)))))))
  = Ptrofs.repr (sz * (8 * j)).
Proof.
  intros. rewrite table_size, mul64_repr. unfold Ptrofs.of_int64.
  rewrite Int64.unsigned_repr by rep_lia. rewrite ptrofs_mul_repr, (Z.mul_comm j 8). reflexivity.
Qed.
