(** secp521r1_ecmult_odd_multiples_table_gej: the table A, 3 A, ..., (2 n - 1) A. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.group_tac.
Require Import fv521.gb_spec fv521.gb_array fv521.spec_ecmult fv521.ecm_lemmas.
Require Import fv521.cg_group fv521.ea_table.

Definition Gprog : funspecs := [gej_double_var_spec; gej_copy_spec; gej_add_var_spec].

(** The first element of an array that is not initialized, and the rest. *)
Lemma gej_uninit_array_split : forall sh n p, 1 <= n ->
  data_at_ sh (tarray t_gej n) p
  |-- data_at_ sh t_gej p * data_at_ sh (tarray t_gej (n - 1)) (offset_val 224 p).
Proof.
  intros sh n p Hn.
  assert_PROP (field_compatible (tarray t_gej n) [] p) as FC by entailer!.
  rewrite (split2_data_at__Tarray_app 1 n sh t_gej p) by lia.
  rewrite arr_field_address0 by (auto; lia).
  rewrite (data_at__tarray sh t_gej 1).
  rewrite (data_at_singleton_array_eq sh t_gej (default_val t_gej)) by reflexivity.
  apply derives_refl.
Qed.

Lemma gej_uninit_array_0 : forall sh p, data_at_ sh (tarray t_gej 0) p |-- emp.
Proof.
  intros. rewrite data_at__tarray. apply data_at_zero_array_inv; reflexivity.
Qed.

Lemma gej_uninit_array_next : forall sh n i p, 0 <= i < n ->
  data_at_ sh (tarray t_gej (n - i)) (offset_val (224 * i) p)
  |-- data_at_ sh t_gej (offset_val (224 * i) p) *
      data_at_ sh (tarray t_gej (n - (i + 1))) (offset_val (224 * (i + 1)) p).
Proof.
  intros. sep_apply (gej_uninit_array_split sh (n - i) (offset_val (224 * i) p)); [lia|].
  rewrite offset_offset_val. replace (n - i - 1) with (n - (i + 1)) by lia.
  replace (224 * i + 224) with (224 * (i + 1)) by lia. apply derives_refl.
Qed.

(** One more element at the end of an array. *)
Lemma gej_elems_snoc : forall sh l X Y Zc inf i p, isptr p -> Zlength l = i ->
  (elems 224 (gej_at sh) l p * gej_rep sh X Y Zc inf (offset_val (224 * i) p))%logic
  |-- elems 224 (gej_at sh) (l ++ [(X, Y, Zc, inf)]) p.
Proof.
  intros. subst i. rewrite elems_app by assumption. cbn [elems gej_at]. cancel.
Qed.

(** The length of an array of group elements is less than 2^57. *)
Lemma gej_array_len : forall n p, field_compatible (tarray t_gej n) [] p -> n < 2 ^ 57.
Proof.
  intros n p (Hp & _ & Hs & _). destruct p; try contradiction.
  unfold size_compatible in Hs.
  change (sizeof (tarray t_gej n)) with (224 * Z.max 0 n) in Hs.
  pose proof (Ptrofs.unsigned_range i). change Ptrofs.modulus with (2 ^ 64) in *. lia.
Qed.

(** The table with one more multiple. *)
Lemma odd_table_snoc : forall A (l : list (Z * Z * Z * bool)) c i, Zlength l = i -> 0 <= i ->
  (forall k, 0 <= k < i -> gej_pt_of (pt_mul (2 * k + 1) A) (Znth k l)) ->
  gej_pt_of (pt_mul (2 * i + 1) A) c ->
  forall k, 0 <= k < i + 1 -> gej_pt_of (pt_mul (2 * k + 1) A) (Znth k (l ++ [c])).
Proof.
  intros A l c i Hl Hi Hk Hc k Hr. destruct (Z.eq_dec k i) as [->|].
  - rewrite app_Znth2 by lia. rewrite Hl, Z.sub_diag, Znth_0_cons. exact Hc.
  - rewrite app_Znth1 by lia. apply Hk. lia.
Qed.

Lemma body_ecmult_odd_multiples_table_gej : semax_body Vprog Gprog f_secp521r1_ecmult_odd_multiples_table_gej ecmult_odd_multiples_table_gej_spec.
Proof.
  start_function.
  rename H into Hn. rename H0 into HA. rename H1 into HAc.
  assert_PROP (field_compatible (tarray t_gej n) [] prej) as FC by entailer!.
  assert (Hp : isptr prej) by (destruct FC; assumption).
  pose proof (gej_array_len _ _ FC) as Hlen.
  (* d = 2 A *)
  forward_call (v_d, a, nullval, Tsh, sha, Tsh, X, Y, Zc, inf, false, false); [fe_side .. | ].
  Intros v. destruct v as [[[Xd Yd] Zd] zr]. cbn [fst snd] in *.
  match goal with Hx : forall P, gej_pt P X Y Zc inf -> _ |- _ =>
    pose proof (Hx A HA (on_curve_pt_odd A HAc)) as Hd; clear Hx end.
  (* prej[0] = A *)
  sep_apply (gej_uninit_array_split shr n prej Hn). Intros.
  forward_call (prej, a, shr, sha, X, Y, Zc, inf, false); [fe_side .. | ].
  (* prej[i] = prej[i - 1] + d *)
  forward_for_simple_bound n (EX i : Z, EX l : list (Z * Z * Z * bool),
    PROP (Zlength l = i; forall k, 0 <= k < i -> gej_pt_of (pt_mul (2 * k + 1) A) (Znth k l))
    LOCAL (lvar _d t_gej v_d; temp _n (Vlong (Int64.repr n)); temp _prej prej; temp _a a)
    SEP (gej_rep Tsh Xd Yd Zd inf v_d; elems 224 (gej_at shr) l prej;
         data_at_ shr (tarray t_gej (n - i)) (offset_val (224 * i) prej);
         gej_rep sha X Y Zc inf a)).
  - Exists [(X, Y, Zc, inf)]. cbn [elems gej_at]. change (224 * 1) with 224. entailer!.
    intros k Hk. assert (k = 0) as -> by lia. rewrite Znth_0_cons. cbn [gej_pt_of].
    apply (gej_pt_eq A); [symmetry; apply pt_mul_1 | assumption].
  - Intros.
    match goal with Hx : 1 <= i < n |- _ => rename Hx into Hi end.
    match goal with Hx : Zlength l = i |- _ => rename Hx into Hl end.
    match goal with Hx : forall k, 0 <= k < i -> _ |- _ => rename Hx into Hk end.
    sep_apply (gej_uninit_array_next shr n i prej); [lia|].
    rewrite (elems_take 224 (gej_at shr) l (i - 1) prej) by (auto; lia).
    pose proof (Hk (i - 1) ltac:(lia)) as H1.
    destruct (Znth (i - 1) l) as [[[X1 Y1] Z1] inf1] eqn:E1. cbn [gej_at gej_pt_of] in H1 |- *.
    Intros.
    forward_call (offset_val (224 * i) prej, offset_val (224 * (i - 1)) prej, v_d, nullval,
                  shr, shr, Tsh, Tsh, X1, Y1, Z1, inf1, Xd, Yd, Zd, inf, false, false);
      [fe_side .. | ].
    Intros v. destruct v as [[[[X3 Y3] Z3] inf3] zr3]. cbn [fst snd] in *.
    match goal with Hx : forall P Q, gej_pt P X1 Y1 Z1 inf1 -> _ |- _ =>
      pose proof (Hx _ _ H1 Hd (on_curve_pt_odd _ (pt_mul_on_curve _ A HAc))) as H3; clear Hx
    end.
    apply (gej_pt_eq _ _ _ _ _ _ (odd_multiple_step i A HAc)) in H3.
    pose proof (odd_table_snoc A l (X3, Y3, Z3, inf3) i Hl ltac:(lia) Hk H3) as Hk'.
    sep_apply (gej_elems_put shr l (i - 1) X1 Y1 Z1 inf1 prej Hp ltac:(lia) E1).
    sep_apply (gej_elems_snoc shr l X3 Y3 Z3 inf3 i prej Hp Hl).
    Exists (l ++ [(X3, Y3, Z3, inf3)]).
    entailer!.
    rewrite Zlength_app, Zlength_cons, Zlength_nil. lia.
  - Intros l.
    rewrite Z.sub_diag. sep_apply (gej_uninit_array_0 shr (offset_val (224 * n) prej)).
    sep_apply (gej_rep_forget Tsh Xd Yd Zd inf v_d).
    subst n. Exists l. unfold gej_array. entailer!.
Qed.
