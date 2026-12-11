(** secp521r1_fe_set_int_unchecked, secp521r1_fe_is_zero and secp521r1_fe_is_odd satisfy their
    specifications. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.ops_lemmas fv521.ops_base.

Lemma body_fe_is_odd : semax_body Vprog fe_specs f_secp521r1_fe_impl_is_odd fe_is_odd_spec.
Proof.
  start_function.
  unfold fe_rep, fe_at. Intros l.
  rename H into Hl, H0 into Hln, H1 into Hlv.
  pose proof (fe_mag_is_u64 _ _ Hl) as Ul.
  destruct (fe_is_odd_limbs l x (Hln eq_refl) Hlv)
    as (a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & -> & Ha0 & Hodd).
  split_Forall. unfold u64s; simpl map.
  fwd.
  forward.
  unfold fe_rep, fe_at.
  Exists [a0; a1; a2; a3; a4; a5; a6; a7; a8].
  unfold u64s; simpl map.
  rewrite Hodd.
  entailer!.
  destruct (Z.odd (x mod p521)); reflexivity.
Qed.

(** The array after iteration [i] of the loop of secp521r1_fe_set_int. *)
Lemma set_int_step : forall (v : val) i, 1 <= i < 9 ->
  upd_Znth i (v :: Zrepeat (u64 0) (i - 1) ++ Zrepeat Vundef (9 - i)) (u64 0) =
  v :: Zrepeat (u64 0) (i + 1 - 1) ++ Zrepeat Vundef (9 - (i + 1)).
Proof.
  intros v i Hi.
  assert (Hc : i = 1 \/ i = 2 \/ i = 3 \/ i = 4 \/ i = 5 \/ i = 6 \/ i = 7 \/ i = 8) by lia.
  repeat (destruct Hc as [Hc | Hc]; [subst i; reflexivity | ]). subst i; reflexivity.
Qed.

Lemma set_int_final : forall sh a r,
  data_at sh t_fe (u64 a :: Zrepeat (u64 0) (9 - 1) ++ Zrepeat Vundef (9 - 9)) r =
  fe_at sh [a; 0; 0; 0; 0; 0; 0; 0; 0] r.
Proof. intros. reflexivity. Qed.

Lemma body_fe_set_int :
  semax_body Vprog fe_specs f_secp521r1_fe_impl_set_int_unchecked fe_set_int_spec.
Proof.
  start_function.
  destruct (fe_set_int_limbs a H) as (Hmag & Hnorm & Hval).
  apply feq_of_eq in Hval.
  rewrite fe_uninit_eq.
  forward. norm_upd. norm64.
  forward_for_simple_bound 9
    (EX i : Z,
     PROP ()
     LOCAL (temp _r r)
     SEP (data_at sh t_fe (u64 a :: Zrepeat (u64 0) (i - 1) ++ Zrepeat Vundef (9 - i)) r))%assert.
  - entailer!.
  - forward. norm64. rewrite set_int_step by lia. entailer!.
  - rewrite set_int_final.
    sep_apply (fe_rep_intro sh (if a =? 0 then 0 else 1) true a [a; 0; 0; 0; 0; 0; 0; 0; 0] r);
      [auto|].
    entailer!.
Qed.

Lemma body_fe_is_zero : semax_body Vprog fe_specs f_secp521r1_fe_impl_is_zero fe_is_zero_spec.
Proof.
  start_function.
  unfold fe_rep, fe_at. Intros l.
  rename H into Hl, H0 into Hln, H1 into Hlv.
  pose proof (fe_mag_is_u64 _ _ Hl) as Ul.
  assert (Hlen : Zlength l = 9) by (destruct_fe_mag Hl; reflexivity).
  destruct (fe_is_zero_limbs l x (Hln eq_refl) Hlv) as (Hz & Hzero).
  unfold u64s.
  forward.
  forward_for_simple_bound 9
    (EX i : Z,
     PROP ()
     LOCAL (temp _z (u64 (fold_left Z.lor (sublist 0 i l) 0)); temp _a a)
     SEP (data_at sh t_fe (map Vlong (map Int64.repr l)) a))%assert.
  - entailer!.
  - forward. forward. rewrite or64_u64.
    rewrite (sublist_last_1 0 i l) by lia. rewrite fold_left_app. cbn [fold_left].
    entailer!.
  - rewrite sublist_same by lia.
    forward.
    rewrite eq64_zero by exact Hz. rewrite Hzero.
    unfold fe_rep, fe_at, u64s. Exists l.
    entailer!.
Qed.
