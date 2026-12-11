(** secp521r1_ge_set_all_gej_var: the products of the z coordinates and their inverses
    (Montgomery's trick), and the contents of the output array while the function runs.
    Nothing in this file depends on C or on Verifiable C. *)
From Stdlib Require Import ZArith List Lia Bool Ring Field ZArithRing Setoid Morphisms.
Require Import VST.zlist.sublist VST.zlist.list_solver.
Require Import fv521.Fe fv521.fe_field fv521.curve.
Import ListNotations.
Local Open Scope Z_scope.

(** ** Lists of group elements *)

(** A group element in Jacobian coordinates is (X, Y, Z, infinity), one in affine coordinates is
    (x, y, infinity). *)
Definition jz (c : Z * Z * Z * bool) : Z := snd (fst c).
Definition jinf (c : Z * Z * Z * bool) : bool := snd c.

(** The coordinates and the flag are those of the point [P]. *)
Definition gej_pt_of (P : point) (c : Z * Z * Z * bool) : Prop :=
  let '(X, Y, Zc, inf) := c in gej_pt P X Y Zc inf.
Definition ge_pt_of (P : point) (c : Z * Z * bool) : Prop :=
  let '(x, y, inf) := c in ge_pt P x y inf.

(** The z coordinate of an element that is not infinity is not zero. *)
Definition z_ok (c : Z * Z * Z * bool) : Prop := jinf c = false -> ~ feq (jz c) 0.

Lemma gej_pt_z_ok : forall P c, gej_pt_of P c -> z_ok c.
Proof.
  intros [|px py] [[[X Y] Zc] inf]; unfold z_ok; cbn [gej_pt_of gej_pt jinf jz fst snd].
  - intros -> ?. discriminate.
  - tauto.
Qed.

Lemma gej_pts_z_ok : forall Ps l, Forall2 gej_pt_of Ps l -> Forall z_ok l.
Proof. induction 1; constructor; eauto using gej_pt_z_ok. Qed.

(** ** The affine coordinates *)

(** (X / Z^2, Y / Z^3), and (0, 0) for infinity. *)
Definition to_affine (c : Z * Z * Z * bool) : Z * Z * bool :=
  let '(X, Y, Zc, inf) := c in
  if inf then (0, 0, true) else (X * finv Zc ^ 2, Y * finv Zc ^ 3, false).

Lemma to_affine_inf : forall c, jinf c = true -> to_affine c = (0, 0, true).
Proof. intros [[[X Y] Zc] inf]; cbn [jinf snd to_affine]. intros ->. reflexivity. Qed.

Lemma to_affine_pt : forall P c, gej_pt_of P c -> ge_pt_of P (to_affine c).
Proof.
  intros [|px py] [[[X Y] Zc] inf]; cbn [gej_pt_of gej_pt to_affine].
  - intros ->. reflexivity.
  - intros (-> & Hz & HX & HY). cbn [ge_pt_of ge_pt]. repeat split.
    + rewrite HX. field. exact Hz.
    + rewrite HY. field. exact Hz.
Qed.

Lemma to_affine_pts : forall Ps l,
  Forall2 gej_pt_of Ps l -> Forall2 ge_pt_of Ps (map to_affine l).
Proof. induction 1; cbn [map]; constructor; auto using to_affine_pt. Qed.

(** ** The product of the z coordinates of the elements that are not infinity *)

Fixpoint zprod (l : list (Z * Z * Z * bool)) : Z :=
  match l with
  | [] => 1
  | c :: l' => if jinf c then zprod l' else jz c * zprod l'
  end.

Lemma zprod_app : forall l1 l2, zprod (l1 ++ l2) = zprod l1 * zprod l2.
Proof.
  induction l1 as [|c l1 IH]; intros; cbn [zprod app].
  - lia.
  - rewrite IH. destruct (jinf c); lia.
Qed.

Lemma zprod_all_inf : forall l, Forall (fun c => jinf c = true) l -> zprod l = 1.
Proof. induction 1 as [|c l Hc _ IH]; cbn [zprod]; [reflexivity | rewrite Hc; exact IH]. Qed.

Lemma zprod_inf : forall l lo hi, 0 <= lo <= hi -> hi <= Zlength l ->
  (forall k, lo <= k < hi -> jinf (Znth k l) = true) -> zprod (sublist lo hi l) = 1.
Proof.
  intros l lo hi Hlo Hhi H. apply zprod_all_inf. apply Forall_forall_Znth.
  intros k Hk. rewrite Zlength_sublist in Hk by lia.
  rewrite Znth_sublist by lia. apply H. lia.
Qed.

(** The product up to element [i], when the elements between [last] and [i] are infinity. *)
Lemma zprod_step : forall l last i,
  -1 <= last < i -> i < Zlength l ->
  (forall k, last < k < i -> jinf (Znth k l) = true) ->
  jinf (Znth i l) = false ->
  zprod (sublist 0 (i + 1) l) = zprod (sublist 0 (last + 1) l) * jz (Znth i l).
Proof.
  intros l last i Hl Hi Hinf Hfin.
  rewrite (sublist_split 0 (last + 1) (i + 1)) by lia.
  rewrite (sublist_last_1 (last + 1) i) by lia.
  rewrite !zprod_app.
  rewrite (zprod_inf l (last + 1) i) by (try lia; intros; apply Hinf; lia).
  cbn [zprod]. rewrite Hfin. lia.
Qed.

Lemma zprod_neq_0 : forall l, Forall z_ok l -> ~ feq (zprod l) 0.
Proof.
  induction 1 as [|c l Hc _ IH]; cbn [zprod].
  - exact feq_1_neq_0.
  - destruct (jinf c) eqn:E; [exact IH|]. apply feq_mul_neq_0; auto.
Qed.

(** One step back: [u] is the inverse of the product up to [last], and the elements between [i]
    and [last] are infinity. The product up to [i] times [u] is the inverse of the z of [last],
    and [u] times that z is the inverse of the product up to [i]. *)
Lemma inv_step : forall l last i u,
  Forall z_ok l -> 0 <= i < last -> last < Zlength l ->
  (forall k, i < k < last -> jinf (Znth k l) = true) ->
  jinf (Znth last l) = false ->
  feq u (finv (zprod (sublist 0 (last + 1) l))) ->
  feq (zprod (sublist 0 (i + 1) l) * u) (finv (jz (Znth last l))) /\
  feq (u * jz (Znth last l)) (finv (zprod (sublist 0 (i + 1) l))).
Proof.
  intros l last i u Hok Hi Hlast Hinf Hfl Hu.
  assert (HA : ~ feq (zprod (sublist 0 (i + 1) l)) 0) by (apply zprod_neq_0, Forall_sublist, Hok).
  assert (Hz : ~ feq (jz (Znth last l)) 0)
    by (apply (sublist.Forall_Znth z_ok l last); [lia | exact Hok | exact Hfl]).
  rewrite (zprod_step l i last) in Hu by (auto; lia).
  rewrite Hu. split; field; split; assumption.
Qed.

(** The product up to the first element that is not infinity is its z. *)
Lemma inv_first : forall l last u,
  0 <= last < Zlength l -> (forall k, 0 <= k < last -> jinf (Znth k l) = true) ->
  jinf (Znth last l) = false ->
  feq u (finv (zprod (sublist 0 (last + 1) l))) -> feq u (finv (jz (Znth last l))).
Proof.
  intros l last u Hl Hinf Hfl Hu. rewrite Hu.
  rewrite (zprod_step l (-1) last) by (auto; try lia; intros; apply Hinf; lia).
  change (-1 + 1) with 0. rewrite sublist_nil. cbn [zprod]. apply finv_Proper. ring.
Qed.

(** ** The output array while the function runs *)

(** An element of the output array: not initialized; the member x holds a field element and
    the rest is not initialized; or a group element. *)
Inductive ge_state : Type :=
  | GeUninit
  | GeScratch (v : Z)
  | GeVal (c : Z * Z * bool).

#[export] Instance Inhabitant_ge_state : Inhabitant ge_state := GeUninit.

(** Element [k] after the first loop: infinity, or the product of the z up to [k]. *)
Definition st_prod (l : list (Z * Z * Z * bool)) (k : Z) : ge_state :=
  if jinf (Znth k l) then GeVal (0, 0, true) else GeScratch (zprod (sublist 0 (k + 1) l)).

(** After the second loop: infinity, or the inverse of z. *)
Definition st_inv (l : list (Z * Z * Z * bool)) (k : Z) : ge_state :=
  if jinf (Znth k l) then GeVal (0, 0, true) else GeScratch (finv (jz (Znth k l))).

(** After the third loop: the affine coordinates. *)
Definition st_fin (l : list (Z * Z * Z * bool)) (k : Z) : ge_state :=
  GeVal (to_affine (Znth k l)).

Lemma st_prod_inf : forall l k, jinf (Znth k l) = true -> st_prod l k = GeVal (0, 0, true).
Proof. intros l k H. unfold st_prod. rewrite H. reflexivity. Qed.

Lemma st_prod_fin : forall l k, jinf (Znth k l) = false ->
  st_prod l k = GeScratch (zprod (sublist 0 (k + 1) l)).
Proof. intros l k H. unfold st_prod. rewrite H. reflexivity. Qed.

Lemma st_inv_inf : forall l k, jinf (Znth k l) = true -> st_inv l k = GeVal (0, 0, true).
Proof. intros l k H. unfold st_inv. rewrite H. reflexivity. Qed.

Lemma st_inv_fin : forall l k, jinf (Znth k l) = false ->
  st_inv l k = GeScratch (finv (jz (Znth k l))).
Proof. intros l k H. unfold st_inv. rewrite H. reflexivity. Qed.

Lemma st_fin_inf : forall l k, jinf (Znth k l) = true -> st_fin l k = GeVal (0, 0, true).
Proof. intros l k H. unfold st_fin. rewrite to_affine_inf by exact H. reflexivity. Qed.

(** The first loop, before element [i]: [last] is the last element before [i] that is not
    infinity, or -1. *)
Definition inv1 (l : list (Z * Z * Z * bool)) (i last : Z) (sts : list ge_state) : Prop :=
  Zlength sts = Zlength l /\ -1 <= last < i /\
  (0 <= last -> jinf (Znth last l) = false) /\
  (forall k, last < k < i -> jinf (Znth k l) = true) /\
  (forall k, 0 <= k < i -> Znth k sts = st_prod l k) /\
  (forall k, i <= k < Zlength l -> Znth k sts = GeUninit).

(** The second loop, with [i] elements to go: [last] is the first element from [i] on that is
    not infinity. *)
Definition inv2 (l : list (Z * Z * Z * bool)) (i last : Z) (sts : list ge_state) : Prop :=
  Zlength sts = Zlength l /\ 0 <= i <= last /\ last < Zlength l /\
  jinf (Znth last l) = false /\
  (forall k, i <= k < last -> jinf (Znth k l) = true) /\
  (forall k, 0 <= k <= last -> Znth k sts = st_prod l k) /\
  (forall k, last < k < Zlength l -> Znth k sts = st_inv l k).

(** The third loop, before element [i]. *)
Definition inv3 (l : list (Z * Z * Z * bool)) (i : Z) (sts : list ge_state) : Prop :=
  Zlength sts = Zlength l /\
  (forall k, 0 <= k < i -> Znth k sts = st_fin l k) /\
  (forall k, i <= k < Zlength l -> Znth k sts = st_inv l k).

Ltac upd_cases k j :=
  destruct (Z.eq_dec k j);
  [ subst; rewrite upd_Znth_same by lia | rewrite upd_Znth_diff' by lia ].

Lemma inv1_init : forall l, inv1 l 0 (-1) (Zrepeat GeUninit (Zlength l)).
Proof.
  intros. pose proof (Zlength_nonneg l). unfold inv1.
  rewrite Zlength_Zrepeat by lia. repeat split; try lia.
  intros. apply Znth_Zrepeat. lia.
Qed.

Lemma inv1_Zlength : forall l i last sts, inv1 l i last sts -> Zlength sts = Zlength l.
Proof. unfold inv1. tauto. Qed.

Lemma inv1_range : forall l i last sts, inv1 l i last sts -> -1 <= last < i.
Proof. unfold inv1. tauto. Qed.

Lemma inv1_cur : forall l i last sts, inv1 l i last sts -> 0 <= i < Zlength l ->
  Znth i sts = GeUninit.
Proof. unfold inv1. intros l i last sts (_ & _ & _ & _ & _ & H) Hi. apply H. lia. Qed.

Lemma inv1_last : forall l i last sts, inv1 l i last sts -> 0 <= last ->
  Znth last sts = GeScratch (zprod (sublist 0 (last + 1) l)).
Proof.
  unfold inv1. intros l i last sts (_ & Hl & Hf & _ & H & _) H0.
  rewrite H by lia. apply st_prod_fin. auto.
Qed.

Lemma inv1_prod : forall l i last sts, inv1 l i last sts -> 0 <= i < Zlength l ->
  jinf (Znth i l) = false ->
  zprod (sublist 0 (i + 1) l) = zprod (sublist 0 (last + 1) l) * jz (Znth i l).
Proof.
  unfold inv1. intros l i last sts (_ & Hl & _ & Hinf & _) Hi Hfin.
  apply zprod_step; auto; lia.
Qed.

Lemma inv1_inf : forall l i last sts, inv1 l i last sts -> 0 <= i < Zlength l ->
  jinf (Znth i l) = true -> inv1 l (i + 1) last (upd_Znth i sts (GeVal (0, 0, true))).
Proof.
  unfold inv1. intros l i last sts (Hlen & Hl & Hf & Hinf & Hp & Hu) Hi Hi'.
  rewrite upd_Znth_Zlength by lia. repeat split; try lia; auto.
  - intros k Hk. destruct (Z.eq_dec k i); [subst; assumption | apply Hinf; lia].
  - intros k Hk. upd_cases k i; [symmetry; apply st_prod_inf; assumption | apply Hp; lia].
  - intros k Hk. rewrite upd_Znth_diff' by lia. apply Hu. lia.
Qed.

Lemma inv1_fin : forall l i last sts, inv1 l i last sts -> 0 <= i < Zlength l ->
  jinf (Znth i l) = false ->
  inv1 l (i + 1) i (upd_Znth i sts (GeScratch (zprod (sublist 0 (i + 1) l)))).
Proof.
  unfold inv1. intros l i last sts (Hlen & Hl & Hf & Hinf & Hp & Hu) Hi Hi'.
  rewrite upd_Znth_Zlength by lia. repeat split; try lia; auto.
  - intros k Hk. upd_cases k i; [symmetry; apply st_prod_fin; assumption | apply Hp; lia].
  - intros k Hk. rewrite upd_Znth_diff' by lia. apply Hu. lia.
Qed.

(** After the first loop without an element that is not infinity. *)
Lemma inv1_none : forall l sts, inv1 l (Zlength l) (-1) sts ->
  sts = map (fun c => GeVal (to_affine c)) l.
Proof.
  unfold inv1. intros l sts (Hlen & _ & _ & Hinf & Hp & _).
  apply Znth_eq_ext; [rewrite Zlength_map; exact Hlen|].
  intros k Hk. rewrite Znth_map by lia. rewrite Hp by lia.
  rewrite st_prod_inf, to_affine_inf by (apply Hinf; lia). reflexivity.
Qed.

Lemma inv1_inv2 : forall l last sts, inv1 l (Zlength l) last sts -> 0 <= last ->
  inv2 l last last sts.
Proof.
  unfold inv1, inv2. intros l last sts (Hlen & Hl & Hf & Hinf & Hp & _) H0.
  repeat split; try lia; auto.
  - intros k Hk. apply Hp. lia.
  - intros k Hk. rewrite Hp by lia. rewrite st_prod_inf, st_inv_inf by (apply Hinf; lia).
    reflexivity.
Qed.

Lemma inv2_Zlength : forall l i last sts, inv2 l i last sts -> Zlength sts = Zlength l.
Proof. unfold inv2. tauto. Qed.

Lemma inv2_range : forall l i last sts, inv2 l i last sts ->
  0 <= i <= last /\ last < Zlength l /\ jinf (Znth last l) = false.
Proof. unfold inv2. tauto. Qed.

Lemma inv2_prod : forall l i last sts k, inv2 l i last sts -> 0 <= k <= last ->
  jinf (Znth k l) = false -> Znth k sts = GeScratch (zprod (sublist 0 (k + 1) l)).
Proof.
  unfold inv2. intros l i last sts k (_ & _ & _ & _ & _ & Hp & _) Hk Hf.
  rewrite Hp by lia. apply st_prod_fin. exact Hf.
Qed.

Lemma inv2_inv_step : forall l i last sts u, inv2 l i last sts -> Forall z_ok l -> 0 < i ->
  feq u (finv (zprod (sublist 0 (last + 1) l))) ->
  feq (zprod (sublist 0 (i - 1 + 1) l) * u) (finv (jz (Znth last l))) /\
  feq (u * jz (Znth last l)) (finv (zprod (sublist 0 (i - 1 + 1) l))).
Proof.
  unfold inv2. intros l i last sts u (_ & Hi & Hl & Hf & Hinf & _) Hok H0 Hu.
  apply inv_step; auto; try lia. intros; apply Hinf; lia.
Qed.

Lemma inv2_inv_first : forall l last sts u, inv2 l 0 last sts ->
  feq u (finv (zprod (sublist 0 (last + 1) l))) -> feq u (finv (jz (Znth last l))).
Proof.
  unfold inv2. intros l last sts u (_ & Hi & Hl & Hf & Hinf & _) Hu.
  apply inv_first; auto; lia.
Qed.

Lemma inv2_skip : forall l i last sts, inv2 l i last sts -> 0 < i ->
  jinf (Znth (i - 1) l) = true -> inv2 l (i - 1) last sts.
Proof.
  unfold inv2. intros l i last sts (Hlen & Hi & Hl & Hf & Hinf & Hp & Hv) H0 Hi'.
  repeat split; try lia; auto.
  intros k Hk. destruct (Z.eq_dec k (i - 1)); [subst; assumption | apply Hinf; lia].
Qed.

Lemma inv2_step : forall l i last sts, inv2 l i last sts -> 0 < i ->
  jinf (Znth (i - 1) l) = false ->
  inv2 l (i - 1) (i - 1) (upd_Znth last sts (GeScratch (finv (jz (Znth last l))))).
Proof.
  unfold inv2. intros l i last sts (Hlen & Hi & Hl & Hf & Hinf & Hp & Hv) H0 Hi'.
  rewrite upd_Znth_Zlength by lia. repeat split; try lia; auto.
  - intros k Hk. rewrite upd_Znth_diff' by lia. apply Hp. lia.
  - intros k Hk. upd_cases k last.
    + symmetry. apply st_inv_fin. exact Hf.
    + destruct (Z_lt_dec last k); [apply Hv; lia|].
      rewrite Hp by lia. rewrite st_prod_inf, st_inv_inf by (apply Hinf; lia). reflexivity.
Qed.

Lemma inv2_inv3 : forall l last sts, inv2 l 0 last sts ->
  inv3 l 0 (upd_Znth last sts (GeScratch (finv (jz (Znth last l))))).
Proof.
  unfold inv2, inv3. intros l last sts (Hlen & Hi & Hl & Hf & Hinf & Hp & Hv).
  rewrite upd_Znth_Zlength by lia. repeat split; try lia; auto.
  intros k Hk. upd_cases k last.
  - symmetry. apply st_inv_fin. exact Hf.
  - destruct (Z_lt_dec last k); [apply Hv; lia|].
    rewrite Hp by lia. rewrite st_prod_inf, st_inv_inf by (apply Hinf; lia). reflexivity.
Qed.

Lemma inv3_Zlength : forall l i sts, inv3 l i sts -> Zlength sts = Zlength l.
Proof. unfold inv3. tauto. Qed.

Lemma inv3_cur : forall l i sts, inv3 l i sts -> 0 <= i < Zlength l ->
  jinf (Znth i l) = false -> Znth i sts = GeScratch (finv (jz (Znth i l))).
Proof.
  unfold inv3. intros l i sts (_ & _ & H) Hi Hf. rewrite H by lia. apply st_inv_fin. exact Hf.
Qed.

Lemma inv3_skip : forall l i sts, inv3 l i sts -> 0 <= i < Zlength l ->
  jinf (Znth i l) = true -> inv3 l (i + 1) sts.
Proof.
  unfold inv3. intros l i sts (Hlen & Hp & Hv) Hi Hi'. repeat split; auto.
  - intros k Hk. destruct (Z.eq_dec k i); [|apply Hp; lia].
    subst. rewrite Hv by lia. rewrite st_inv_inf, st_fin_inf by assumption. reflexivity.
  - intros k Hk. apply Hv. lia.
Qed.

Lemma inv3_step : forall l i sts, inv3 l i sts -> 0 <= i < Zlength l ->
  inv3 l (i + 1) (upd_Znth i sts (GeVal (to_affine (Znth i l)))).
Proof.
  unfold inv3. intros l i sts (Hlen & Hp & Hv) Hi.
  rewrite upd_Znth_Zlength by lia. repeat split; auto.
  - intros k Hk. upd_cases k i; [reflexivity | apply Hp; lia].
  - intros k Hk. rewrite upd_Znth_diff' by lia. apply Hv. lia.
Qed.

Lemma inv3_done : forall l sts, inv3 l (Zlength l) sts ->
  sts = map (fun c => GeVal (to_affine c)) l.
Proof.
  unfold inv3. intros l sts (Hlen & Hp & _).
  apply Znth_eq_ext; [rewrite Zlength_map; exact Hlen|].
  intros k Hk. rewrite Znth_map by lia. apply Hp. lia.
Qed.
