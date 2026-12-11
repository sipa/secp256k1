(** For the loops of secp521r1_scalar_reduce and secp521r1_scalar_add: the limbs in memory
    while a loop overwrites them one by one, and the mask of the reduction. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_scalar fv521.sc_lemmas.
Require Import fv521.scc_chain.

(** ** A scalar of which the first limbs are written *)

(** After [i] limbs, the contents are [u64s lres ++ sublist i 9 v0]: the limbs [lres] that are
    written, and the remaining ones of the first contents [v0]. Before and after the loop: *)
Lemma partial_init : forall (v0 : list val), Zlength v0 = 9 -> v0 = u64s [] ++ sublist 0 9 v0.
Proof. intros v0 H. cbn [u64s map app]. rewrite sublist_same by lia. reflexivity. Qed.

Lemma partial_final : forall (lres : list Z) (v0 : list val),
  u64s lres ++ sublist 9 9 v0 = u64s lres.
Proof. intros. rewrite sublist_nil. apply app_nil_r. Qed.

(** Limbs as values. *)
Lemma u64s_Zlength : forall l, Zlength (u64s l) = Zlength l.
Proof. intro. unfold u64s. rewrite !Zlength_map. reflexivity. Qed.

Lemma Znth_u64s : forall l i, 0 <= i < Zlength l -> Znth i (u64s l) = u64 (Znth i l).
Proof. intros. unfold u64s. rewrite !Znth_map by (rewrite ?Zlength_map; lia). reflexivity. Qed.

Lemma Znth_order : forall i, 0 <= i < 9 ->
  Znth i (u64s sc_order_limbs) = u64 (Znth i sc_order_limbs).
Proof. intros. apply Znth_u64s. change (Zlength sc_order_limbs) with 9. lia. Qed.

(** Reading limb [i], which is not written yet. *)
Lemma Znth_partial : forall (lres l : list Z) i,
  Zlength lres = i -> 0 <= i < 9 -> Zlength l = 9 ->
  Znth i (u64s lres ++ sublist i 9 (u64s l)) = u64 (Znth i l).
Proof.
  intros lres l i Hlen Hi Hl.
  rewrite app_Znth2 by (rewrite u64s_Zlength; lia).
  rewrite u64s_Zlength, Hlen, Z.sub_diag.
  rewrite Znth_sublist by lia. unfold u64s.
  rewrite !Znth_map by (rewrite ?Zlength_map; lia). reflexivity.
Qed.

(** Writing limb [i]. *)
Lemma upd_Znth_partial : forall (lres : list Z) (v0 : list val) i x,
  Zlength lres = i -> 0 <= i < 9 -> Zlength v0 = 9 ->
  upd_Znth i (u64s lres ++ sublist i 9 v0) (u64 x) = u64s (lres ++ [x]) ++ sublist (i + 1) 9 v0.
Proof.
  intros lres v0 i x Hlen Hi Hv.
  rewrite upd_Znth_app2 by (rewrite u64s_Zlength, Zlength_sublist by lia; lia).
  rewrite u64s_Zlength, Hlen, Z.sub_diag.
  rewrite (sublist_next i 9 v0) by lia. rewrite upd_Znth0.
  unfold u64s. rewrite !map_app, <- app_assoc. reflexivity.
Qed.

Lemma sc_at_fold : forall sh l p, data_at sh t_scalar (u64s l) p = sc_at sh l p.
Proof. reflexivity. Qed.

(** Memory without a value is memory with nine limbs that are not defined. *)
Lemma sc_uninit_Vundef : forall sh p,
  data_at_ sh t_scalar p = data_at sh t_scalar (Zrepeat Vundef 9) p.
Proof. reflexivity. Qed.

(** ** The mask of secp521r1_scalar_reduce *)

(** [mask = -(uint64_t)overflow] and [~(x & mask)]. *)
Lemma not_and_mask : forall x (ov : bool), is_u64 x ->
  Int64.not (Int64.and (Int64.repr x)
               (Int64.neg (Int64.repr (Int.unsigned (Int.repr (if ov then 1 else 0))))))
  = Int64.repr (2^64 - 1 - (if ov then x else 0)).
Proof.
  intros x ov Hx. unfold is_u64 in Hx.
  rewrite Int64.not_neg.
  destruct ov.
  - change (Int64.neg (Int64.repr (Int.unsigned (Int.repr 1)))) with Int64.mone.
    rewrite Int64.and_mone, neg64_repr. change Int64.mone with (Int64.repr (-1)).
    rewrite add64_repr. apply Int64.eqm_samerepr. exists (-1).
    change Int64.modulus with (2^64). lia.
  - change (Int64.neg (Int64.repr (Int.unsigned (Int.repr 0)))) with Int64.zero.
    rewrite Int64.and_zero. reflexivity.
Qed.

Lemma reduce_addend_u64 : forall (ov : bool) i, 0 <= i < 9 ->
  Int64.not (Int64.and (Int64.repr (Znth i sc_order_limbs))
               (Int64.neg (Int64.repr (Int.unsigned (Int.repr (if ov then 1 else 0))))))
  = Int64.repr (Znth i (reduce_addend ov)).
Proof.
  intros ov i Hi. rewrite reduce_addend_Znth by assumption. apply not_and_mask.
  apply sublist.Forall_Znth; [change (Zlength sc_order_limbs) with 9; lia|].
  apply sc_order_limbs_is_u64.
Qed.

Lemma reduce_addend_is_u64 : forall ov, Forall is_u64 (reduce_addend ov).
Proof. exact reduce_addend_range. Qed.
