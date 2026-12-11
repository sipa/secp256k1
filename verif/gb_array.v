(** Arrays of group elements as their elements: lemmas for secp521r1_ge_set_all_gej_var. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.gb_spec.

(** ** One or two elements of an array, and the rest *)

Lemma elems_app : forall {A} sz (R : A -> val -> mpred) l1 l2 p, isptr p ->
  elems sz R (l1 ++ l2) p =
  (elems sz R l1 p * elems sz R l2 (offset_val (sz * Zlength l1) p))%logic.
Proof.
  induction l1 as [|x l1 IH]; intros l2 p Hp; cbn [app elems].
  - rewrite Zlength_nil, Z.mul_0_r, isptr_offset_val_zero by assumption.
    rewrite emp_sepcon. reflexivity.
  - rewrite IH by (apply isptr_offset_val'; assumption).
    rewrite offset_offset_val, Zlength_cons, sepcon_assoc.
    replace (sz + sz * Zlength l1) with (sz * Z.succ (Zlength l1)) by lia. reflexivity.
Qed.

(** The array without element [i]. *)
Definition hole {A} (sz : Z) (R : A -> val -> mpred) (i : Z) (l : list A) (p : val) : mpred :=
  (elems sz R (sublist 0 i l) p *
   elems sz R (sublist (i + 1) (Zlength l) l) (offset_val (sz * (i + 1)) p))%logic.

Lemma elems_upd : forall {A} sz (R : A -> val -> mpred) l i x p,
  isptr p -> 0 <= i < Zlength l ->
  elems sz R (upd_Znth i l x) p = (R x (offset_val (sz * i) p) * hole sz R i l p)%logic.
Proof.
  intros A sz R l i x p Hp Hi. unfold hole.
  rewrite upd_Znth_unfold by lia. rewrite elems_app by assumption.
  rewrite Zlength_sublist by lia. rewrite Z.sub_0_r.
  cbn [app elems]. rewrite offset_offset_val.
  replace (sz * i + sz) with (sz * (i + 1)) by lia.
  apply pred_ext; cancel.
Qed.

Lemma elems_take : forall {A} {d : Inhabitant A} sz (R : A -> val -> mpred) l i p,
  isptr p -> 0 <= i < Zlength l ->
  elems sz R l p = (R (Znth i l) (offset_val (sz * i) p) * hole sz R i l p)%logic.
Proof.
  intros. rewrite <- elems_upd by assumption.
  rewrite upd_Znth_triv by auto. reflexivity.
Qed.

(** The array without the elements [i] and [j]. *)
Definition hole2 {A} (sz : Z) (R : A -> val -> mpred) (i j : Z) (l : list A) (p : val) : mpred :=
  (hole sz R j (sublist 0 i l) p *
   elems sz R (sublist (i + 1) (Zlength l) l) (offset_val (sz * (i + 1)) p))%logic.

Lemma elems_upd2 : forall {A} {d : Inhabitant A} sz (R : A -> val -> mpred) l i j x p,
  isptr p -> 0 <= j < i -> i < Zlength l ->
  elems sz R (upd_Znth i l x) p =
  (R x (offset_val (sz * i) p) * R (Znth j l) (offset_val (sz * j) p) * hole2 sz R i j l p)%logic.
Proof.
  intros A d sz R l i j x p Hp Hj Hi.
  rewrite elems_upd by (auto; lia). unfold hole at 1, hole2.
  rewrite (elems_take sz R (sublist 0 i l) j p) by (auto; rewrite Zlength_sublist; lia).
  rewrite Znth_sublist by lia. rewrite Z.add_0_r.
  apply pred_ext; cancel.
Qed.

Lemma elems_take2 : forall {A} {d : Inhabitant A} sz (R : A -> val -> mpred) l i j p,
  isptr p -> 0 <= j < i -> i < Zlength l ->
  elems sz R l p =
  (R (Znth i l) (offset_val (sz * i) p) * R (Znth j l) (offset_val (sz * j) p) *
   hole2 sz R i j l p)%logic.
Proof.
  intros. rewrite <- elems_upd2 by assumption.
  rewrite upd_Znth_triv by (auto; lia). reflexivity.
Qed.

Lemma elems_map : forall {A B} sz (R : B -> val -> mpred) (f : A -> B) l p,
  elems sz R (map f l) p = elems sz (fun x => R (f x)) l p.
Proof.
  induction l as [|x l IH]; intros; cbn [map elems]; [reflexivity | rewrite IH; reflexivity].
Qed.

(** The elements one by one. *)
Lemma elems_derives : forall {A} sz (R R' : A -> val -> mpred) l p,
  (forall x q, R x q |-- R' x q) -> elems sz R l p |-- elems sz R' l p.
Proof.
  induction l as [|x l IH]; intros p H; cbn [elems]; [apply derives_refl|].
  apply sepcon_derives; [apply H | apply IH; exact H].
Qed.

(** ** Arrays whose elements have given magnitudes *)

Lemma ge_array_eq_m : forall sh l p, ge_array sh l p = ge_array_m sh 4 false 3 false l p.
Proof. reflexivity. Qed.

Lemma ge_at_m_weaken : forall sh mx nx my ny c p, mx <= 4 -> my <= 3 ->
  ge_at_m sh mx nx my ny c p |-- ge_at sh c p.
Proof. intros sh mx nx my ny [[x y] inf] p Hx Hy. apply ge_rep_m_weaken; assumption. Qed.

(** Within the limits of group.h it is an array of group elements in the sense of
    [ge_array]. *)
Lemma ge_array_m_weaken : forall sh mx nx my ny l p, mx <= 4 -> my <= 3 ->
  ge_array_m sh mx nx my ny l p |-- ge_array sh l p.
Proof.
  intros. unfold ge_array_m, ge_array. apply andp_derives; [apply derives_refl|].
  apply elems_derives. intros. apply ge_at_m_weaken; assumption.
Qed.

(** ** An array that is not initialized *)

Lemma uninit_array_elems : forall {A} sh t (R : A -> val -> mpred) (x : A) n p,
  (forall q, data_at_ sh t q |-- R x q) -> 0 <= n ->
  complete_legal_cosu_type t = true ->
  data_at_ sh (tarray t n) p |-- elems (sizeof t) R (Zrepeat x n) p.
Proof.
  intros A sh t R x n p HR Hn Ht. revert p. pattern n. apply natlike_ind; [| |exact Hn].
  - intros p. rewrite data_at__tarray. cbn [Zrepeat Z.to_nat repeat elems].
    apply data_at_zero_array_inv; [assumption | reflexivity].
  - clear n Hn. intros n Hn IH p.
    assert_PROP (field_compatible (tarray t (Z.succ n)) [] p) as FC by entailer!.
    rewrite data_at__tarray.
    rewrite (split2_data_at_Tarray sh t (Z.succ n) 1 _ (Zrepeat (default_val t) (Z.succ n))
               (Zrepeat (default_val t) 1) (Zrepeat (default_val t) n)).
    2: lia.
    2: rewrite Zlength_Zrepeat by lia; lia.
    2: rewrite sublist_Zrepeat by lia; f_equal; lia.
    2: rewrite sublist_Zrepeat by lia; reflexivity.
    2: rewrite sublist_Zrepeat by lia; f_equal; lia.
    change (Tarray t (Z.succ n) noattr) with (tarray t (Z.succ n)).
    rewrite arr_field_address0 by (auto; lia). rewrite Z.mul_1_r.
    change (Tarray t 1 noattr) with (tarray t 1).
    rewrite (data_at_singleton_array_eq sh t (default_val t)) by reflexivity.
    replace (Z.succ n - 1) with n by lia.
    change (Tarray t n noattr) with (tarray t n). rewrite <- data_at__tarray.
    replace (Zrepeat x (Z.succ n)) with (x :: Zrepeat x n).
    2: { unfold Zrepeat. rewrite Z2Nat.inj_succ by lia. reflexivity. }
    cbn [elems]. apply sepcon_derives; [apply HR | apply IH].
Qed.

(** ** The elements of the output array while the function runs *)

(** The member x holds the field element [v], the other members are not initialized. An
    element that has its value has coordinates of magnitude 1. *)
Definition ge_scratch (sh : share) (v : Z) (p : val) : mpred :=
  (fe_rep sh 1 false v (offset_val 0 p) * data_at_ sh t_fe (offset_val 72 p) *
   field_at_ sh t_ge [StructField _infinity] p * spacer sh 148 152 p)%logic.

Definition ge_st (sh : share) (st : ge_state) (p : val) : mpred :=
  match st with
  | GeUninit => data_at_ sh t_ge p
  | GeScratch v => ge_scratch sh v p
  | GeVal c => ge_at_m sh 1 false 1 false c p
  end.

Lemma ge_array_uninit : forall sh n p, 0 <= n ->
  data_at_ sh (tarray t_ge n) p |-- elems 152 (ge_st sh) (Zrepeat GeUninit n) p.
Proof.
  intros. change 152 with (sizeof t_ge).
  apply (uninit_array_elems sh t_ge (ge_st sh) GeUninit n p);
    [intros; apply derives_refl | assumption | reflexivity].
Qed.

Lemma ge_rep_feq : forall sh x y x' y' inf p, feq x x' -> feq y y' ->
  ge_rep sh x y inf p |-- ge_rep sh x' y' inf p.
Proof.
  intros. unfold ge_rep.
  sep_apply (fe_rep_feq sh 4 false x x' (offset_val 0 p)).
  sep_apply (fe_rep_feq sh 3 false y y' (offset_val 72 p)).
  cancel.
Qed.

(** The members of an element make up [ge_scratch]; the value only matters modulo p. *)
Lemma ge_scratch_intro : forall sh v v' p, feq v v' ->
  (fe_rep sh 1 false v (offset_val 0 p) * data_at_ sh t_fe (offset_val 72 p) *
   field_at_ sh t_ge [StructField _infinity] p * spacer sh 148 152 p)%logic
  |-- ge_scratch sh v' p.
Proof.
  intros. unfold ge_scratch.
  sep_apply (fe_rep_feq sh 1 false v v' (offset_val 0 p)). cancel.
Qed.

(** Putting an element back into the array. *)
Lemma ge_elems_put_val : forall sh sts i x y inf r, isptr r -> 0 <= i < Zlength sts ->
  (ge_rep_m sh 1 false 1 false x y inf (offset_val (152 * i) r) *
   hole 152 (ge_st sh) i sts r)%logic
  |-- elems 152 (ge_st sh) (upd_Znth i sts (GeVal (x, y, inf))) r.
Proof. intros. rewrite elems_upd by assumption. apply derives_refl. Qed.

Lemma ge_elems_put_scratch : forall sh sts i v r, isptr r -> 0 <= i < Zlength sts ->
  (ge_scratch sh v (offset_val (152 * i) r) * hole 152 (ge_st sh) i sts r)%logic
  |-- elems 152 (ge_st sh) (upd_Znth i sts (GeScratch v)) r.
Proof. intros. rewrite elems_upd by assumption. apply derives_refl. Qed.

Lemma ge_elems_restore_scratch : forall sh sts i v r, isptr r -> 0 <= i < Zlength sts ->
  Znth i sts = GeScratch v ->
  (ge_scratch sh v (offset_val (152 * i) r) * hole 152 (ge_st sh) i sts r)%logic
  |-- elems 152 (ge_st sh) sts r.
Proof.
  intros sh sts i v r Hr Hi Hv. rewrite (elems_take 152 (ge_st sh) sts i r) by assumption.
  rewrite Hv. apply derives_refl.
Qed.

Lemma ge_elems_put2 : forall sh sts i j v w r, isptr r -> 0 <= j < i -> i < Zlength sts ->
  Znth j sts = GeScratch w ->
  (ge_scratch sh v (offset_val (152 * i) r) * ge_scratch sh w (offset_val (152 * j) r) *
   hole2 152 (ge_st sh) i j sts r)%logic
  |-- elems 152 (ge_st sh) (upd_Znth i sts (GeScratch v)) r.
Proof.
  intros sh sts i j v w r Hr Hj Hi Hw.
  rewrite (elems_upd2 152 (ge_st sh) sts i j (GeScratch v) r) by assumption.
  rewrite Hw. apply derives_refl.
Qed.

Lemma gej_elems_put : forall sh l i X Y Zc inf a, isptr a -> 0 <= i < Zlength l ->
  Znth i l = (X, Y, Zc, inf) ->
  (gej_rep sh X Y Zc inf (offset_val (224 * i) a) * hole 224 (gej_at sh) i l a)%logic
  |-- elems 224 (gej_at sh) l a.
Proof.
  intros sh l i X Y Zc inf a Ha Hi Hc. rewrite (elems_take 224 (gej_at sh) l i a) by assumption.
  rewrite Hc. apply derives_refl.
Qed.

(** The array at the end. *)
Lemma ge_array_done : forall sh l r, field_compatible (tarray t_ge (Zlength l)) [] r ->
  elems 152 (ge_st sh) (map (fun c => GeVal (to_affine c)) l) r
  |-- ge_array_m sh 1 false 1 false (map to_affine l) r.
Proof.
  intros. unfold ge_array_m. rewrite Zlength_map. rewrite !elems_map.
  apply andp_right; [apply prop_right; assumption | apply derives_refl].
Qed.

(** ** The member infinity of an element of the input array, for the load *)

Lemma gej_inf_in_array : forall sh n i (v : val) a,
  field_compatible (tarray t_gej n) [] a -> 0 <= i < n ->
  field_at sh t_gej [StructField _infinity] v (offset_val (224 * i) a) =
  field_at sh (tarray t_gej n) [StructField _infinity; ArraySubsc i] v a.
Proof.
  intros sh n i v a FC Hi.
  rewrite (field_at_data_at sh t_gej [StructField _infinity]).
  rewrite (field_at_data_at sh (tarray t_gej n) [StructField _infinity; ArraySubsc i]).
  change [StructField _infinity; ArraySubsc i] with ([StructField _infinity] ++ [ArraySubsc i]).
  rewrite field_address_app.
  rewrite (arr_field_address t_gej n a i) by assumption.
  reflexivity.
Qed.

(** ** The length and the variable last_i *)

(** The length of an array of group elements is less than 2^57. *)
Lemma ge_array_len : forall n p, field_compatible (tarray t_ge n) [] p -> n < 2 ^ 57.
Proof.
  intros n p (Hp & _ & Hs & _). destruct p; try contradiction.
  unfold size_compatible in Hs.
  change (sizeof (tarray t_ge n)) with (152 * Z.max 0 n) in Hs.
  pose proof (Ptrofs.unsigned_range i). change Ptrofs.modulus with (2 ^ 64) in *. lia.
Qed.

(** The value of last_i is SIZE_MAX (which is -1 as a 64-bit value) only if it stands for -1. *)
Lemma last_i_none : forall last, -1 <= last < 2 ^ 57 ->
  Int64.eq (Int64.repr last) (Int64.repr (-1)) = true -> last = -1.
Proof.
  intros last Hl H. apply Int64.same_if_eq in H.
  apply repr_inj_signed64 in H; [assumption | rep_lia | rep_lia].
Qed.

Lemma last_i_some : forall last, -1 <= last ->
  Int64.repr last <> Int64.repr (-1) -> 0 <= last.
Proof.
  intros last Hl H. destruct (Z.eq_dec last (-1)); [subst; contradiction H; reflexivity | lia].
Qed.
