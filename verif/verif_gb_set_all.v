(** secp521r1_ge_impl_set_all_gej_var and secp521r1_ge_set_all_gej_var: an array of points in
    Jacobian coordinates to affine coordinates, with one field inversion. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.group_tac.
Require Import fv521.gb_spec fv521.gb_array.

Definition Gprog : funspecs :=
  fe_specs ++ [ge_set_infinity_spec; ge_set_gej_zinv_spec;
               ge_set_all_gej_var_impl_spec].

(** Element [i] of the input array as its members, and the load of its member infinity. *)
Tactic Notation "load_infinity" constr(sha) constr(l) constr(a) constr(i)
    ident(X) ident(Y) ident(Zc) ident(inf) ident(Ec) :=
  rewrite (elems_take 224 (gej_at sha) l i a) by (auto; lia);
  destruct (Znth i l) as [[[X Y] Zc] inf] eqn:Ec;
  cbn [gej_at]; unfold gej_rep; Intros;
  rewrite (gej_inf_in_array sha (Zlength l) i _ a) by (auto; lia);
  forward;
  rewrite <- (gej_inf_in_array sha (Zlength l) i _ a) by (auto; lia).

(** The members of element [i] of the input array back into the array. *)
Ltac close_gej a i Ec :=
  gej_fold (offset_val (224 * i) a);
  lazymatch type of Ec with
  | Znth i ?l = (?X, ?Y, ?Zc, ?inf) =>
      lazymatch goal with
      | |- context [gej_rep ?sha X Y Zc inf (offset_val (224 * i) a)] =>
          sep_apply (gej_elems_put sha l i X Y Zc inf a ltac:(assumption) ltac:(lia) Ec)
      end
  end.

(** The cases of a test of the member infinity that cannot be. *)
Ltac inf_absurd :=
  solve [ discriminate | contradiction
        | match goal with Hx : Int.repr 0 <> Int.zero |- _ => exfalso; apply Hx; reflexivity end ].

Lemma body_ge_set_all_gej_var_impl :
  semax_body Vprog Gprog f_secp521r1_ge_impl_set_all_gej_var ge_set_all_gej_var_impl_spec.
Proof.
  start_function.
  unfold gej_array. Intros.
  assert_PROP (field_compatible (tarray t_ge (Zlength l)) [] r) as FCr by entailer!.
  pose proof (ge_array_len _ _ FCr) as Hlen.
  pose proof (Zlength_nonneg l) as Hlen0.
  assert (Hr : isptr r) by (destruct FCr; assumption).
  assert (Ha : isptr a)
    by (match goal with Hx : field_compatible (tarray t_gej _) _ a |- _ =>
          destruct Hx; assumption end).
  match goal with Hx : Forall2 gej_pt_of Ps l |- _ => pose proof (gej_pts_z_ok _ _ Hx) as Hok end.
  forward.
  sep_apply (ge_array_uninit shr (Zlength l) r).
  (* The first loop: r[i].x = the product of the z up to a[i]. *)
  forward_for_simple_bound (Zlength l) (EX i : Z, EX last : Z, EX sts : list ge_state,
    PROP (inv1 l i last sts)
    LOCAL (temp _last_i (Vlong (Int64.repr last)); lvar _u t_fe v_u; temp _r r; temp _a a;
           temp _len (Vlong (Int64.repr (Zlength l))); gvars gv)
    SEP (data_at_ Tsh t_fe v_u; elems 152 (ge_st shr) sts r; elems 224 (gej_at sha) l a;
         modinfo_fe_at gv; ctz64_table_at gv)).
  - Exists (-1) (Zrepeat GeUninit (Zlength l)). entailer!. apply inv1_init.
  - Intros.
    match goal with Hx : inv1 _ _ _ _ |- _ => rename Hx into Hinv end.
    match goal with Hx : 0 <= i < Zlength l |- _ => rename Hx into Hi end.
    pose proof (inv1_Zlength _ _ _ _ Hinv) as Hsts.
    pose proof (inv1_range _ _ _ _ Hinv) as Hlast.
    assert (Hi' : 0 <= i < Zlength sts) by lia.
    load_infinity sha l a i X Y Zc inf Ec.
    forward_if.
    + (* infinity *)
      destruct inf; [|inf_absurd].
      rewrite (elems_take 152 (ge_st shr) sts i r) by (auto; lia).
      rewrite (inv1_cur _ _ _ _ Hinv) by lia. cbn [ge_st]. Intros.
      forward_call (offset_val (152 * i) r, shr).
      sep_apply (ge_rep_m_mono shr 0 true 0 true 1 false 1 false 0 0 true
                   (offset_val (152 * i) r)); [ first [lia | discriminate] .. | ].
      close_gej a i Ec.
      sep_apply (ge_elems_put_val shr sts i 0 0 true r Hr Hi').
      assert (Hinv' : inv1 l (i + 1) last (upd_Znth i sts (GeVal (0, 0, true)))).
      { apply inv1_inf; auto. rewrite Ec. reflexivity. }
      Exists last (upd_Znth i sts (GeVal (0, 0, true))). entailer!.
    + destruct inf; [inf_absurd|].
      assert (Hf : jinf (Znth i l) = false) by (rewrite Ec; reflexivity).
      pose proof (inv1_prod _ _ _ _ Hinv Hi Hf) as Hprod.
      rewrite Ec in Hprod. cbn [jz fst snd] in Hprod.
      forward_if (PROP ()
        LOCAL (temp _i (Vlong (Int64.repr i)); temp _last_i (Vlong (Int64.repr last));
               lvar _u t_fe v_u; temp _r r; temp _a a;
               temp _len (Vlong (Int64.repr (Zlength l))); gvars gv)
        SEP (data_at_ Tsh t_fe v_u;
             elems 152 (ge_st shr) (upd_Znth i sts (GeScratch (zprod (sublist 0 (i + 1) l)))) r;
             elems 224 (gej_at sha) l a; modinfo_fe_at gv; ctz64_table_at gv)).
      * (* the first element that is not infinity: r[i].x = a[i].z *)
        match goal with Hx : Int64.eq _ _ = true |- _ => apply last_i_none in Hx; [|lia] end.
        subst last.
        assert (Hv : feq Zc (zprod (sublist 0 (i + 1) l))).
        { rewrite Hprod. change (-1 + 1) with 0. rewrite sublist_nil. cbn [zprod]. ring. }
        rewrite (elems_take 152 (ge_st shr) sts i r) by (auto; lia).
        rewrite (inv1_cur _ _ _ _ Hinv) by lia. cbn [ge_st].
        rewrite ge_uninit_eq. unfold ge_uninit. Intros.
        forward_call (offset_val 0 (offset_val (152 * i) r),
                      offset_val 144 (offset_val (224 * i) a), shr, sha, 1, false, Zc, false).
        sep_apply (ge_scratch_intro shr Zc (zprod (sublist 0 (i + 1) l))
                     (offset_val (152 * i) r) Hv).
        sep_apply (ge_elems_put_scratch shr sts i (zprod (sublist 0 (i + 1) l)) r Hr Hi').
        close_gej a i Ec.
        entailer!.
      * (* r[i].x = r[last_i].x * a[i].z *)
        match goal with Hx : Int64.repr last <> _ |- _ =>
          pose proof (last_i_some last ltac:(lia) Hx) as Hl0 end.
        pose proof (inv1_last _ _ _ _ Hinv Hl0) as Hlv.
        assert (Hv : feq (zprod (sublist 0 (last + 1) l) * Zc) (zprod (sublist 0 (i + 1) l)))
          by (rewrite Hprod; reflexivity).
        rewrite (elems_take2 152 (ge_st shr) sts i last r) by (auto; lia).
        rewrite (inv1_cur _ _ _ _ Hinv) by lia. rewrite Hlv. cbn [ge_st].
        rewrite ge_uninit_eq. unfold ge_uninit, ge_scratch. Intros.
        forward_call (offset_val 0 (offset_val (152 * i) r),
                      offset_val 0 (offset_val (152 * last) r),
                      offset_val 144 (offset_val (224 * i) a), shr, shr, sha,
                      1, false, zprod (sublist 0 (last + 1) l), 1, false, Zc, false).
        sep_apply (ge_scratch_intro shr (zprod (sublist 0 (last + 1) l) * Zc)
                     (zprod (sublist 0 (i + 1) l)) (offset_val (152 * i) r) Hv).
        sep_apply (ge_scratch_intro shr (zprod (sublist 0 (last + 1) l))
                     (zprod (sublist 0 (last + 1) l)) (offset_val (152 * last) r)
                     ltac:(reflexivity)).
        sep_apply (ge_elems_put2 shr sts i last (zprod (sublist 0 (i + 1) l))
                     (zprod (sublist 0 (last + 1) l)) r Hr ltac:(lia) ltac:(lia) Hlv).
        close_gej a i Ec.
        entailer!.
      * forward.
        pose proof (inv1_fin _ _ _ _ Hinv Hi Hf) as Hinv'.
        Exists i (upd_Znth i sts (GeScratch (zprod (sublist 0 (i + 1) l)))). entailer!.
  - Intros last sts.
    match goal with Hx : inv1 _ _ _ _ |- _ => rename Hx into Hinv end.
    pose proof (inv1_Zlength _ _ _ _ Hinv) as Hsts.
    pose proof (inv1_range _ _ _ _ Hinv) as Hlast.
    forward_if (PROP (0 <= last)
      LOCAL (temp _last_i (Vlong (Int64.repr last)); lvar _u t_fe v_u; temp _r r; temp _a a;
             temp _len (Vlong (Int64.repr (Zlength l))); gvars gv)
      SEP (data_at_ Tsh t_fe v_u; elems 152 (ge_st shr) sts r; elems 224 (gej_at sha) l a;
           modinfo_fe_at gv; ctz64_table_at gv)).
    + (* all elements are infinity *)
      match goal with Hx : Int64.eq _ _ = true |- _ => apply last_i_none in Hx; [|lia] end.
      subst last.
      rewrite (inv1_none _ _ Hinv).
      sep_apply (ge_array_done shr l r FCr).
      forward.
      Exists (map to_affine l). unfold gej_array. entailer!.
      apply to_affine_pts; assumption.
    + match goal with Hx : Int64.repr last <> _ |- _ =>
        pose proof (last_i_some last ltac:(lia) Hx) as Hl0 end.
      forward. entailer!.
    + Intros.
      match goal with Hx : 0 <= last |- _ => rename Hx into Hl0 end.
      pose proof (inv1_inv2 _ _ _ Hinv Hl0) as Hinv2. clear Hinv.
      destruct (inv2_range _ _ _ _ Hinv2) as (_ & Hl & Hfl).
      assert (Hl' : 0 <= last < Zlength sts) by lia.
      pose proof (inv2_prod _ _ _ _ last Hinv2 ltac:(lia) Hfl) as Hlv.
      (* u = the inverse of the product of all z *)
      rewrite (elems_take 152 (ge_st shr) sts last r) by (auto; lia).
      rewrite Hlv. cbn [ge_st]. unfold ge_scratch. Intros.
      forward_call (v_u, offset_val 0 (offset_val (152 * last) r), Tsh, shr, 1, false,
                    zprod (sublist 0 (last + 1) l), false, gv).
      sep_apply (fe_rep_not_normalized Tsh 1 true (finv (zprod (sublist 0 (last + 1) l))) v_u).
      sep_apply (ge_scratch_intro shr (zprod (sublist 0 (last + 1) l))
                   (zprod (sublist 0 (last + 1) l)) (offset_val (152 * last) r)
                   ltac:(reflexivity)).
      sep_apply (ge_elems_restore_scratch shr sts last _ r Hr Hl' Hlv).
      forward.
      (* The second loop: r[last_i].x = the inverse of a[last_i].z, and u = the inverse of
         the product of the z up to a[i]. *)
      rename last into last1. rename sts into sts1.
      forward_while (EX i : Z, EX last : Z, EX sts : list ge_state,
        PROP (inv2 l i last sts)
        LOCAL (temp _i (Vlong (Int64.repr i)); temp _last_i (Vlong (Int64.repr last));
               lvar _u t_fe v_u; temp _r r; temp _a a;
               temp _len (Vlong (Int64.repr (Zlength l))); gvars gv)
        SEP (fe_rep Tsh 1 false (finv (zprod (sublist 0 (last + 1) l))) v_u;
             elems 152 (ge_st shr) sts r; elems 224 (gej_at sha) l a; modinfo_fe_at gv;
             ctz64_table_at gv)).
      * Exists last1 last1 sts1. entailer!.
      * entailer!.
      * clear dependent last1. clear dependent sts1.
        match goal with Hx : inv2 _ _ _ _ |- _ => rename Hx into Hinv end.
        destruct (inv2_range _ _ _ _ Hinv) as (Hi & Hl & Hfl).
        pose proof (inv2_Zlength _ _ _ _ Hinv) as Hsts.
        rewrite Int64.unsigned_repr in HRE by rep_lia.
        forward.
        rewrite (Int.signed_repr 1) by rep_lia. rewrite sub64_repr.
        load_infinity sha l a (i - 1) X Y Zc inf Ec.
        close_gej a (i - 1) Ec.
        forward_if.
        -- destruct inf; [inf_absurd|].
           assert (Hf : jinf (Znth (i - 1) l) = false) by (rewrite Ec; reflexivity).
           pose proof (inv2_prod _ _ _ _ (i - 1) Hinv ltac:(lia) Hf) as Hiv.
           pose proof (inv2_prod _ _ _ _ last Hinv ltac:(lia) Hfl) as Hlv.
           destruct (inv2_inv_step _ _ _ _ (finv (zprod (sublist 0 (last + 1) l))) Hinv Hok
                       ltac:(lia) ltac:(reflexivity)) as [Hs1 Hs2].
           pose proof (inv2_step _ _ _ _ Hinv ltac:(lia) Hf) as Hinv'.
           (* r[last_i].x = r[i].x * u *)
           rewrite (elems_take2 152 (ge_st shr) sts last (i - 1) r) by (auto; lia).
           rewrite Hiv, Hlv. cbn [ge_st]. unfold ge_scratch. Intros.
           sep_apply (fe_rep_forget shr 1 false (zprod (sublist 0 (last + 1) l))
                        (offset_val 0 (offset_val (152 * last) r))).
           forward_call (offset_val 0 (offset_val (152 * last) r),
                         offset_val 0 (offset_val (152 * (i - 1)) r), v_u, shr, shr, Tsh,
                         1, false, zprod (sublist 0 (i - 1 + 1) l),
                         1, false, finv (zprod (sublist 0 (last + 1) l)), false).
           (* u = u * a[last_i].z *)
           rewrite (elems_take 224 (gej_at sha) l last a) by (auto; lia).
           destruct (Znth last l) as [[[Xl Yl] Zl] infl] eqn:El.
           cbn [jinf jz fst snd] in Hfl, Hs1, Hs2, Hinv'. subst infl.
           cbn [gej_at]. unfold gej_rep. Intros.
           forward_call (v_u, v_u, offset_val 144 (offset_val (224 * last) a), Tsh, Tsh, sha,
                         1, false, finv (zprod (sublist 0 (last + 1) l)), 1, false, Zl, true);
             [fe_side .. | ].
           close_gej a last El.
           forward.
           sep_apply (ge_scratch_intro shr
                        (zprod (sublist 0 (i - 1 + 1) l) * finv (zprod (sublist 0 (last + 1) l)))
                        (finv Zl) (offset_val (152 * last) r) Hs1).
           sep_apply (ge_scratch_intro shr (zprod (sublist 0 (i - 1 + 1) l))
                        (zprod (sublist 0 (i - 1 + 1) l)) (offset_val (152 * (i - 1)) r)
                        ltac:(reflexivity)).
           sep_apply (ge_elems_put2 shr sts last (i - 1) (finv Zl)
                        (zprod (sublist 0 (i - 1 + 1) l)) r Hr ltac:(lia) ltac:(lia) Hiv).
           sep_apply (fe_rep_feq Tsh 1 false (finv (zprod (sublist 0 (last + 1) l)) * Zl)
                        (finv (zprod (sublist 0 (i - 1 + 1) l))) v_u Hs2).
           Exists (i - 1, i - 1, upd_Znth last sts (GeScratch (finv Zl))). cbn [fst snd].
           entailer!.
        -- destruct inf; [|inf_absurd].
           forward.
           assert (Hinv' : inv2 l (i - 1) last sts).
           { apply inv2_skip; [assumption | lia | rewrite Ec; reflexivity]. }
           Exists (i - 1, last, sts). cbn [fst snd]. entailer!.
      * clear dependent last1. clear dependent sts1.
        match goal with Hx : inv2 _ _ _ _ |- _ => rename Hx into Hinv end.
        destruct (inv2_range _ _ _ _ Hinv) as (Hi & Hl & Hfl).
        pose proof (inv2_Zlength _ _ _ _ Hinv) as Hsts.
        rewrite Int64.unsigned_repr in HRE by rep_lia.
        assert (i = 0) by lia. subst i.
        pose proof (inv2_prod _ _ _ _ last Hinv ltac:(lia) Hfl) as Hlv.
        assert (Hv : feq (finv (zprod (sublist 0 (last + 1) l))) (finv (jz (Znth last l))))
          by (apply (inv2_inv_first _ _ _ _ Hinv); reflexivity).
        pose proof (inv2_inv3 _ _ _ Hinv) as Hinv3.
        (* r[last_i].x = u, the inverse of the z of the first element that is not infinity *)
        rewrite (elems_take 152 (ge_st shr) sts last r) by (auto; lia).
        rewrite Hlv. cbn [ge_st]. unfold ge_scratch. Intros.
        sep_apply (fe_rep_forget shr 1 false (zprod (sublist 0 (last + 1) l))
                     (offset_val 0 (offset_val (152 * last) r))).
        forward_call (offset_val 0 (offset_val (152 * last) r), v_u, shr, Tsh, 1, false,
                      finv (zprod (sublist 0 (last + 1) l)), false).
        sep_apply (ge_scratch_intro shr (finv (zprod (sublist 0 (last + 1) l)))
                     (finv (jz (Znth last l))) (offset_val (152 * last) r) Hv).
        sep_apply (ge_elems_put_scratch shr sts last (finv (jz (Znth last l))) r Hr
                     ltac:(lia)).
        sep_apply (fe_rep_forget Tsh 1 false (finv (zprod (sublist 0 (last + 1) l))) v_u).
        (* The third loop: r[i] = (x, y) of a[i] with the inverse of z in r[i].x. *)
        rename sts into sts2.
        apply <- semax_seq_skip.
        forward_for_simple_bound (Zlength l) (EX i : Z, EX sts : list ge_state,
          PROP (inv3 l i sts)
          LOCAL (lvar _u t_fe v_u; temp _r r; temp _a a;
                 temp _len (Vlong (Int64.repr (Zlength l))); gvars gv)
          SEP (data_at_ Tsh t_fe v_u; elems 152 (ge_st shr) sts r;
               elems 224 (gej_at sha) l a; modinfo_fe_at gv; ctz64_table_at gv)).
        -- Exists (upd_Znth last sts2 (GeScratch (finv (jz (Znth last l))))). entailer!.
        -- clear dependent sts2. clear dependent last.
           Intros.
           match goal with Hx : inv3 _ _ _ |- _ => rename Hx into Hinv end.
           match goal with Hx : 0 <= i < Zlength l |- _ => rename Hx into Hi end.
           pose proof (inv3_Zlength _ _ _ Hinv) as Hsts.
           load_infinity sha l a i X Y Zc inf Ec.
           gej_fold (offset_val (224 * i) a).
           forward_if.
           ++ destruct inf; [inf_absurd|].
              assert (Hf : jinf (Znth i l) = false) by (rewrite Ec; reflexivity).
              pose proof (inv3_cur _ _ _ Hinv Hi Hf) as Hc.
              pose proof (inv3_step _ _ _ Hinv Hi) as Hinv'.
              rewrite Ec in Hc, Hinv'. cbn [jz fst snd to_affine] in Hc, Hinv'.
              rewrite (elems_take 152 (ge_st shr) sts i r) by (auto; lia).
              rewrite Hc. cbn [ge_st]. unfold ge_scratch. Intros.
              forward_call (offset_val (152 * i) r, offset_val (224 * i) a,
                            offset_val 0 (offset_val (152 * i) r), shr, sha, shr,
                            X, Y, Zc, false, 1, false, finv Zc, true); [fe_side .. | ].
              Intros v. destruct v as [x y]. simpl fst in *. simpl snd in *.
              sep_apply (ge_rep_m_feq shr 1 false 1 false x y (X * finv Zc ^ 2)
                           (Y * finv Zc ^ 3) false (offset_val (152 * i) r)).
              sep_apply (ge_elems_put_val shr sts i (X * finv Zc ^ 2) (Y * finv Zc ^ 3) false r
                           Hr ltac:(lia)).
              sep_apply (gej_elems_put sha l i X Y Zc false a Ha Hi Ec).
              Exists (upd_Znth i sts (GeVal (X * finv Zc ^ 2, Y * finv Zc ^ 3, false))).
              entailer!.
           ++ destruct inf; [|inf_absurd].
              forward.
              sep_apply (gej_elems_put sha l i X Y Zc true a Ha Hi Ec).
              assert (Hinv' : inv3 l (i + 1) sts).
              { apply inv3_skip; [assumption | lia | rewrite Ec; reflexivity]. }
              Exists sts. entailer!.
        -- Intros sts3.
           match goal with Hx : inv3 _ (Zlength _) _ |- _ => rewrite (inv3_done _ _ Hx) end.
           sep_apply (ge_array_done shr l r FCr).
           Exists (map to_affine l). unfold gej_array. entailer!.
           apply to_affine_pts; assumption.
Qed.

(** The function that calls it. *)
Lemma body_ge_set_all_gej_var :
  semax_body Vprog Gprog f_secp521r1_ge_set_all_gej_var ge_set_all_gej_var_spec.
Proof.
  start_function.
  forward_call (r, a, shr, sha, Ps, l, gv).
  Intros l'. Exists l'. entailer!.
Qed.
