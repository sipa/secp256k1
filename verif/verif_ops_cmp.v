(** secp521r1_fe_cmp_var satisfies its specification. *)
Require Import fv521.base fv521.spec_fe fv521.ops_lemmas fv521.ops_base.

(** [Znth] in terms of the [nth] that ops_lemmas.v uses. *)
Lemma Znth_nth0 : forall i (l : list Z), 0 <= i -> Znth i l = nth (Z.to_nat i) l 0.
Proof. intros. unfold Znth. destruct (Z_lt_dec i 0); [lia | reflexivity]. Qed.

Lemma body_fe_cmp_var : semax_body Vprog fe_specs f_secp521r1_fe_impl_cmp_var fe_cmp_var_spec.
Proof.
  start_function.
  unfold fe_rep, fe_at. Intros la lb.
  rename H into Ha, H0 into Han, H1 into Hav, H2 into Hb, H3 into Hbn, H4 into Hbv.
  pose proof (fe_mag_is_u64 _ _ Ha) as Ua. pose proof (fe_mag_is_u64 _ _ Hb) as Ub.
  assert (Hlena : Zlength la = 9) by (destruct_fe_mag Ha; reflexivity).
  assert (Hlenb : Zlength lb = 9) by (destruct_fe_mag Hb; reflexivity).
  unfold u64s.
  forward_loop
    (EX i : Z,
     PROP (-1 <= i <= 8; limbs_eq_above i la lb)
     LOCAL (temp _i (Vint (Int.repr i)); temp _a a; temp _b b)
     SEP (data_at sha t_fe (map Vlong (map Int64.repr la)) a;
          data_at shb t_fe (map Vlong (map Int64.repr lb)) b))%assert
    break:
    (PROP (limbs_eq_above (-1) la lb)
     LOCAL (temp _a a; temp _b b)
     SEP (data_at sha t_fe (map Vlong (map Int64.repr la)) a;
          data_at shb t_fe (map Vlong (map Int64.repr lb)) b)).
  - forward. Exists 8. entailer!. apply limbs_eq_above_8.
  - Intros i.
    forward_if.
    + assert (Uai : is_u64 (Znth i la)) by (apply sublist.Forall_Znth; [lia | assumption]).
      assert (Ubi : is_u64 (Znth i lb)) by (apply sublist.Forall_Znth; [lia | assumption]).
      destruct (fe_cmp_limbs la lb xa xb i (Han eq_refl) (Hbn eq_refl) Hav Hbv H H0)
        as (_ & Hgt & Hlt).
      rewrite <- !Znth_nth0 in Hgt, Hlt by lia.
      forward. forward.
      forward_if.
      * rewrite ltu64_repr in H2 by assumption. apply Z.ltb_lt in H2.
        forward.
        rewrite Hgt by lia.
        unfold fe_rep, fe_at, u64s. Exists la lb.
        entailer!.
      * rewrite ltu64_repr in H2 by assumption. apply Z.ltb_ge in H2.
        forward. forward.
        forward_if.
        -- rewrite ltu64_repr in H3 by assumption. apply Z.ltb_lt in H3.
           forward.
           rewrite Hlt by lia.
           unfold fe_rep, fe_at, u64s. Exists la lb.
           entailer!.
        -- rewrite ltu64_repr in H3 by assumption. apply Z.ltb_ge in H3.
           assert (limbs_eq_above (i - 1) la lb)
             by (apply limbs_eq_above_step; [assumption | rewrite <- !Znth_nth0 by lia; lia]).
           forward.
           Exists (i - 1).
           entailer!.
    + assert (i = -1) by lia. subst i.
      forward.
      entailer!.
  - Intros.
    destruct (fe_cmp_limbs la lb xa xb (-1) (Han eq_refl) (Hbn eq_refl) Hav Hbv ltac:(lia) H)
      as (Heq & _ & _).
    forward.
    rewrite Heq by reflexivity.
    unfold fe_rep, fe_at, u64s. Exists la lb.
    entailer!.
Qed.
