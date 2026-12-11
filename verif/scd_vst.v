(** For the Verifiable C proofs of secp521r1_scalar_negate and secp521r1_scalar_half: the machine
    operations in the terms of scd_chain.v, and the array of the result during the loops. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_scalar fv521.sc_lemmas.
Require Import fv521.scd_chain.

(** ** Limbs as 64-bit values *)

Lemma scd_is_u64_Znth : forall l i, Forall is_u64 l -> 0 <= i < Zlength l -> is_u64 (Znth i l).
Proof. intros l i H Hi. apply Forall_Znth; assumption. Qed.

Lemma is_u64_sc_limb : forall x i, 0 <= i < 9 -> is_u64 (Znth i (sc_limbs x)).
Proof.
  intros. apply scd_is_u64_Znth; [apply sc_limbs_is_u64 | rewrite sc_limbs_Zlength; lia].
Qed.

Lemma sc_order_limbs_Zlength : Zlength sc_order_limbs = 9.
Proof. reflexivity. Qed.

Lemma sc_order_half_limbs_Zlength : Zlength sc_order_half_limbs = 9.
Proof. reflexivity. Qed.

Lemma is_u64_order_limb : forall i, 0 <= i < 9 -> is_u64 (Znth i sc_order_limbs).
Proof.
  intros. apply scd_is_u64_Znth; [apply sc_order_limbs_is_u64 | rewrite sc_order_limbs_Zlength; lia].
Qed.

Lemma is_u64_order_half_limb : forall i, 0 <= i < 9 -> is_u64 (Znth i sc_order_half_limbs).
Proof.
  intros. apply scd_is_u64_Znth;
    [apply sc_order_half_limbs_is_u64 | rewrite sc_order_half_limbs_Zlength; lia].
Qed.

Lemma is_u64_half_add_limb : forall b i, 0 <= i < 9 -> is_u64 (Znth i (half_add_limbs b)).
Proof.
  intros. apply scd_is_u64_Znth;
    [apply half_add_limbs_range | rewrite half_add_limbs_Zlength; lia].
Qed.

(** The accumulator of [chain_inv] as a 64-bit value. *)
Lemma chain_inv_carry_u64 : forall c0 la lb i lr c, chain_inv c0 la lb i lr c -> is_u64 c.
Proof. intros c0 la lb i lr c H. exact (chain_inv_carry _ _ _ _ _ _ H). Qed.

(** ** The array of the result *)

(** [r] is not [a]: the limbs written so far, and the rest is not initialized. *)
Lemma sc_uninit_eq : forall sh p,
  data_at_ sh t_scalar p = data_at sh t_scalar (u64s [] ++ Zrepeat Vundef (9 - 0)) p.
Proof. intros. reflexivity. Qed.

Lemma upd_out_fresh : forall (lo : list Z) i v, Zlength lo = i -> 0 <= i < 9 ->
  upd_Znth i (u64s lo ++ Zrepeat Vundef (9 - i)) (u64 v) =
  u64s (lo ++ [v]) ++ Zrepeat Vundef (9 - (i + 1)).
Proof.
  intros lo i v Hlen Hi. unfold u64s. rewrite !map_app. cbn [map].
  rewrite upd_Znth_app2 by (rewrite !Zlength_map, Zlength_Zrepeat; lia).
  rewrite !Zlength_map, Hlen, Z.sub_diag, <- app_assoc. f_equal.
  replace (9 - i) with (1 + (9 - (i + 1))) by lia.
  rewrite <- Zrepeat_app by lia. change (Zrepeat Vundef 1) with [Vundef].
  cbn [app]. rewrite upd_Znth0. reflexivity.
Qed.

Lemma out_fresh_final : forall lo : list Z, u64s lo ++ Zrepeat Vundef (9 - 9) = u64s lo.
Proof. intro. change (Zrepeat Vundef (9 - 9)) with (@nil val). apply app_nil_r. Qed.

(** [r] is [a]: the limbs written so far, and the limbs of [a] that are still there. *)
Lemma upd_out_alias : forall (lo la : list Z) i v, Zlength lo = i -> Zlength la = 9 -> 0 <= i < 9 ->
  upd_Znth i (u64s (lo ++ sublist i 9 la)) (u64 v) = u64s ((lo ++ [v]) ++ sublist (i + 1) 9 la).
Proof.
  intros lo la i v Hlen Hla Hi. unfold u64s. rewrite !upd_Znth_map. do 2 f_equal.
  rewrite upd_Znth_app2 by (rewrite Zlength_sublist; lia).
  rewrite Hlen, Z.sub_diag, (sublist_next i 9 la), upd_Znth0, <- app_assoc by lia.
  reflexivity.
Qed.

Lemma Znth_out_alias : forall (lo la : list Z) i j,
  Zlength lo = i -> Zlength la = 9 -> 0 <= i <= j -> j < 9 ->
  Znth j (lo ++ sublist i 9 la) = Znth j la.
Proof.
  intros lo la i j Hlen Hla Hi Hj. rewrite app_Znth2 by lia.
  rewrite Znth_sublist by lia. f_equal. lia.
Qed.

Lemma out_alias_final : forall lo la : list Z, lo ++ sublist 9 9 la = lo.
Proof. intros. rewrite sublist_nil. apply app_nil_r. Qed.

(** ** The scalars after the loops *)

Lemma scalar_rep_refold : forall sh x p, 0 <= x < n521 ->
  data_at sh t_scalar (u64s (sc_limbs x)) p |-- scalar_rep sh x p.
Proof. intros. unfold scalar_rep, sc_at. entailer!. Qed.

Lemma scalar_rep_of_limbs : forall sh l x p,
  Zlength l = 9 -> Forall (fun a => 0 <= a < 2^64) l -> limbs_val l = x -> 0 <= x < n521 ->
  data_at sh t_scalar (u64s l) p |-- scalar_rep sh x p.
Proof. intros sh l x p Hlen Hl Hv Hx. apply (scalar_rep_intro sh l x p Hlen Hl Hv Hx). Qed.

(** ** secp521r1_scalar_negate *)

(** [~a] *)
Lemma not64_lnot : forall a, Int64.not (Int64.repr a) = Int64.repr (lnot64 a).
Proof.
  intro a. rewrite Int64.not_neg, Int64.neg_repr.
  change Int64.mone with (Int64.repr (-1)). rewrite add64_repr.
  apply Int64.eqm_samerepr. exists (-1). unfold lnot64. change Int64.modulus with (2^64). lia.
Qed.

(** Limb [i] of the first summand: [~a->d[i]]. *)
Lemma neg_summand_a : forall x i, 0 <= i < 9 ->
  Znth i (map lnot64 (sc_limbs x)) = lnot64 (Znth i (sc_limbs x)) /\
  is_u64 (Znth i (sc_limbs x)) /\ is_u64 (lnot64 (Znth i (sc_limbs x))).
Proof.
  intros x i Hi. pose proof (is_u64_sc_limb x i Hi) as H.
  split; [|split; [exact H | apply lnot64_range; exact H]].
  apply Znth_map. rewrite sc_limbs_Zlength. lia.
Qed.

(** ** secp521r1_scalar_half *)

(** mask = -(uint64_t)(a->d[0] & 1) *)
Lemma half_mask_val : forall x,
  Int64.neg (Int64.repr (Z.land (Znth 0 (sc_limbs x)) 1)) = Int64.repr (half_mask x).
Proof.
  intro. rewrite half_low_bit. unfold half_mask.
  destruct (Z.odd x); apply Int64.same_if_eq; reflexivity.
Qed.

(** [(a->d[i] >> 1) | (a->d[i + 1] << 63)] *)
Lemma half_shifted_val : forall x i, 0 <= x -> 0 <= i < 8 ->
  Int64.repr (Z.lor (Z.shiftr (Znth i (sc_limbs x)) 1) (Z.shiftl (Znth (i + 1) (sc_limbs x)) 63)) =
  Int64.repr (Znth i (sc_limbs (x / 2))).
Proof. intros x i Hx Hi. rewrite <- repr64_mod, half_shifted by lia. reflexivity. Qed.

(** [(secp521r1_scalar_order_half[i] + (i == 0)) & mask], as the argument of a call. *)
Lemma half_addend_val : forall x i, 0 <= i < 9 ->
  eval_binop Oand tulong tulong
    (eval_binop Oadd tulong tint (u64 (Znth i sc_order_half_limbs))
       (eval_binop Oeq tint tint (Vint (Int.repr i)) (Vint (Int.repr 0))))
    (u64 (half_mask x)) = u64 (Znth i (half_add_limbs (Z.odd x))).
Proof.
  intros x i Hi. rewrite <- (half_addend x i Hi), <- and64_u64, <- add64_u64.
  generalize (Znth i sc_order_half_limbs) (half_mask x). intros h m.
  assert (Hc : i = 0 \/ i = 1 \/ i = 2 \/ i = 3 \/ i = 4 \/ i = 5 \/ i = 6 \/ i = 7 \/ i = 8)
    by lia.
  repeat (destruct Hc as [Hc | Hc]; [subst i; reflexivity | ]). subst i; reflexivity.
Qed.
