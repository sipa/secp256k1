(** secp521r1_ecmult_strauss_wnaf (src/secp521r1/ecmult_impl.h): the sum of multiples of points
    and of a multiple of G. The sums that the loops hold are in ec_strauss.v, the lemmas about
    the memory in ec_mem.v. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.gb_spec.
Require Import fv521.gb_array fv521.spec_modinv fv521.spec_scalar fv521.sc_lemmas.
Require Import fv521.spec_ecmult fv521.ecm_lemmas fv521.cg_group fv521.ec_strauss fv521.ec_mem.

Definition Gprog : funspecs :=
  [scalar_is_zero_spec; gej_is_infinity_spec; ecmult_wnaf_small_spec;
   ecmult_odd_multiples_table_gej_spec; ge_set_all_gej_var_spec; scalar_split_261_spec;
   ecmult_wnaf_spec; gej_set_infinity_spec; gej_double_var_spec; ecmult_table_get_ge_spec;
   gej_add_ge_var_spec; ecmult_table_get_ge_storage_spec].

(** A conditional that only changes the variable bits. *)
Ltac repl_bits Q v :=
  lazymatch Q with
  | temp _bits _ :: ?T => constr:(temp _bits v :: T)
  | ?h :: ?T => let T' := repl_bits T v in constr:(h :: T')
  end.
Ltac forward_if_bits v :=
  match goal with |- semax _ (PROPx ?P (LOCALx ?Q (SEPx ?R))) _ _ =>
    let Q' := repl_bits Q v in forward_if (PROPx P (LOCALx Q' (SEPx R)))
  end.

(** The test of a digit, after the conditional on it. *)
Ltac zero_test :=
  match goal with Hx : Int.repr 0 <> Int.zero |- _ => contradiction Hx; reflexivity end.
Ltac digit_nonzero Hn :=
  match goal with Hx : (if Int.eq _ _ then _ else _) <> _ |- _ =>
    apply digit_test_true in Hx; rename Hx into Hn end.
Ltac digit_zero Hn :=
  match goal with Hx : (if Int.eq _ _ then _ else _) = _ |- _ =>
    apply digit_test_false in Hx; [rename Hx into Hn | rep_lia] end.

(** The coordinates of the group element r, and the result of an addition to r. *)
Tactic Notation "open_r" ident(X) ident(Y) ident(Zc) ident(inf) ident(Hc) :=
  let c := fresh "c" in
  unfold gej_is at 1; Intros c; destruct c as [[[X Y] Zc] inf]; cbn [gej_at];
  match goal with Hx : gej_pt_of _ _ |- _ => cbn [gej_pt_of] in Hx; rename Hx into Hc end.
Tactic Notation "add_result" ident(X3) ident(Y3) ident(Z3) ident(inf3) ident(Hadd) :=
  let vret := fresh "vret" in
  Intros vret; destruct vret as [[[[X3 Y3] Z3] inf3] ?zr];
  match goal with Hx : forall P Q : point, _ |- _ =>
    cbn [fst snd] in Hx; rename Hx into Hadd end;
  cbn [fst snd].

Lemma body_ecmult_strauss_wnaf : semax_body Vprog Gprog f_secp521r1_ecmult_strauss_wnaf ecmult_strauss_wnaf_spec.
Proof.
  start_function.
  rename H into Hlen. rename H0 into Hla. rename H1 into HPs. rename H2 into Hal.
  unfold ecmult_consts, pre_g_at, pre_g_261_at. Intros lg lg261.
  rename H into Hlg. rename H0 into Hlg261.
  unfold gej_array, sc_array. Intros. rename H into FCa. rename H0 into FCna.
  assert_PROP (field_compatible (tarray t_gej (8 * Zlength la)) [] prej) as FCprej by entailer!.
  assert_PROP (field_compatible (tarray t_ge (8 * Zlength la)) [] pre_a) as FCprea by entailer!.
  assert_PROP (field_compatible (tarray t_strauss_point_state (Zlength la)) [] ps) as FCps
    by entailer!.
  assert (Ha : isptr a) by (destruct FCa; assumption).
  assert (Hna : isptr na) by (destruct FCna; assumption).
  assert (Hprej : isptr prej) by (destruct FCprej; assumption).
  assert (Hprea : isptr pre_a) by (destruct FCprea; assumption).
  assert (Hps : isptr ps) by (destruct FCps; assumption).
  pose proof (Zlength_nonneg la) as Hn0.
  pose proof (Forall2_Zlength Hla) as HlenP.
  assert (HnB : Zlength la < 2 ^ 57).
  { clear - FCa Ha. destruct FCa as (_ & _ & Hs & _). destruct a; try contradiction.
    unfold size_compatible in Hs.
    change (sizeof (tarray t_gej (Zlength la))) with (224 * Z.max 0 (Zlength la)) in Hs.
    pose proof (Ptrofs.unsigned_range i). change Ptrofs.modulus with (2 ^ 64) in *. lia. }
  assert (SHa : readable_share (if alias then shr else sha)) by (destruct alias; auto).
  forward. forward. forward. forward.
  norm64.
  (* The scalars and the tables of the points that are not skipped. *)
  forward_for_simple_bound (Zlength la) (EX np : Z, EX kept : list (list Z * point),
      EX tab : list (Z * Z * Z * bool), EX bits : Z,
    PROP (inv1 Ps xs np kept tab bits)
    LOCAL (temp _no (Vlong (Int64.repr (Zlength kept))); temp _bits (Vint (Int.repr bits));
           temp _bits_ng_261 (Vint (Int.repr 0)); temp _bits_ng_1 (Vint (Int.repr 0));
           lvar _ng_261 t_scalar v_ng_261; lvar _ng_1 t_scalar v_ng_1;
           lvar _wnaf_ng_261 (tarray tint 262) v_wnaf_ng_261;
           lvar _wnaf_ng_1 (tarray tint 262) v_wnaf_ng_1;
           lvar _tmpa t_ge v_tmpa; gvars gv; temp _state state; temp _r r;
           temp _num (Vlong (Int64.repr (Zlength la)));
           temp _a a; temp _na na; temp _ng (if has_ng then ng else nullval))
    SEP (data_at_ Tsh t_scalar v_ng_261; data_at_ Tsh t_scalar v_ng_1;
         data_at_ Tsh (tarray tint 262) v_wnaf_ng_261; data_at_ Tsh (tarray tint 262) v_wnaf_ng_1;
         data_at_ Tsh t_ge v_tmpa;
         data_at shs t_strauss_state (prej, (pre_a, ps)) state;
         elems 224 (gej_at Tsh) tab prej;
         data_at_ Tsh (tarray t_gej (8 * (Zlength la - Zlength kept)))
           (offset_val (224 * (8 * Zlength kept)) prej);
         data_at_ Tsh (tarray t_ge (8 * Zlength la)) pre_a;
         data_at Tsh (tarray t_strauss_point_state (Zlength la)) (sps_vals kept (Zlength la)) ps;
         if alias then emp else data_at_ shr t_gej r;
         elems 224 (gej_at (if alias then shr else sha)) la a;
         elems 72 (scalar_rep shn) xs na;
         if has_ng then scalar_rep shg g ng else emp;
         ge_storage_array Ers lg (gv _secp521r1_pre_g);
         ge_storage_array Ers lg261 (gv _secp521r1_pre_g_261);
         modinfo_fe_at gv; ctz64_table_at gv; sc_order_at gv))%assert.
  - Exists (@nil (list Z * point)) (@nil (Z * Z * Z * bool)) 0.
    rewrite sps_vals_nil, Zlength_nil, Z.sub_0_r. change (224 * (8 * 0)) with 0.
    rewrite isptr_offset_val_zero by assumption. cbn [elems].
    entailer!.
    apply inv1_init.
  - cbv beta. Intros kept tab bits.
    rename i into np. rename H into Hnp.
    match goal with Hx : inv1 _ _ _ _ _ _ |- _ => rename Hx into Hinv end.
    pose proof (inv1_le _ _ _ _ _ _ Hinv) as Hno.
    pose proof (inv1_tab_Zlength _ _ _ _ _ _ Hinv) as Htab.
    pose proof (inv1_range _ _ _ _ _ _ Hinv) as Hbits.
    pose proof (Zlength_nonneg kept) as Hno0.
    rewrite (elems_take 72 (scalar_rep shn) xs np na) by (auto; lia).
    Intros.
    forward_call (offset_val (72 * np) na, shn, Znth np xs).
    rewrite (elems_take 224 (gej_at (if alias then shr else sha)) la np a) by (auto; lia).
    destruct (Znth np la) as [[[X Y] Zc] inf] eqn:Ec. cbn [gej_at]. Intros.
    forward_if (PROP ()
      LOCAL (temp _t'2 (bool_int (orb (Znth np xs =? 0) inf));
             temp _np (Vlong (Int64.repr np)); temp _no (Vlong (Int64.repr (Zlength kept)));
             temp _bits (Vint (Int.repr bits)); temp _bits_ng_261 (Vint (Int.repr 0));
             temp _bits_ng_1 (Vint (Int.repr 0)); lvar _ng_261 t_scalar v_ng_261;
             lvar _ng_1 t_scalar v_ng_1;
             lvar _wnaf_ng_261 (tarray tint 262) v_wnaf_ng_261;
             lvar _wnaf_ng_1 (tarray tint 262) v_wnaf_ng_1;
             lvar _tmpa t_ge v_tmpa; gvars gv; temp _state state;
             temp _r r; temp _num (Vlong (Int64.repr (Zlength la))); temp _a a;
             temp _na na; temp _ng (if has_ng then ng else nullval))
      SEP (data_at_ Tsh t_scalar v_ng_261; data_at_ Tsh t_scalar v_ng_1;
           data_at_ Tsh (tarray tint 262) v_wnaf_ng_261;
           data_at_ Tsh (tarray tint 262) v_wnaf_ng_1;
           data_at_ Tsh t_ge v_tmpa;
           data_at shs t_strauss_state (prej, (pre_a, ps)) state;
           elems 224 (gej_at Tsh) tab prej;
           data_at_ Tsh (tarray t_gej (8 * (Zlength la - Zlength kept)))
             (offset_val (224 * (8 * Zlength kept)) prej);
           data_at_ Tsh (tarray t_ge (8 * Zlength la)) pre_a;
           data_at Tsh (tarray t_strauss_point_state (Zlength la))
             (sps_vals kept (Zlength la)) ps;
           if alias then emp else data_at_ shr t_gej r;
           gej_rep (if alias then shr else sha) X Y Zc inf (offset_val (224 * np) a);
           hole 224 (gej_at (if alias then shr else sha)) np la a;
           scalar_rep shn (Znth np xs) (offset_val (72 * np) na);
           hole 72 (scalar_rep shn) np xs na;
           if has_ng then scalar_rep shg g ng else emp;
           ge_storage_array Ers lg (gv _secp521r1_pre_g);
           ge_storage_array Ers lg261 (gv _secp521r1_pre_g_261);
           modinfo_fe_at gv; ctz64_table_at gv; sc_order_at gv)).
    + forward.
      destruct (Znth np xs =? 0) eqn:Ez; [|congruence].
      entailer!.
    + forward_call (offset_val (224 * np) a, (if alias then shr else sha), X, Y, Zc, inf).
      forward.
      destruct (Znth np xs =? 0) eqn:Ez; [discriminate H|].
      destruct inf; entailer!.
    + forward_if.
      * forward. Exists kept tab bits.
        rewrite (elems_take 72 (scalar_rep shn) xs np na) by (auto; lia).
        rewrite (elems_take 224 (gej_at (if alias then shr else sha)) la np a) by (auto; lia).
        rewrite Ec. cbn [gej_at].
        entailer!.
        apply (inv1_skip Ps xs la np kept tab bits); auto; try lia.
        rewrite Ec. cbn [jinf]. clear - H'.
        destruct (Znth np xs =? 0) eqn:Ez; [left; apply Z.eqb_eq, Ez|].
        destruct inf; [right; reflexivity | contradiction H'; reflexivity].
      * assert (Hx0 : Znth np xs <> 0 /\ inf = false).
        { clear - H. destruct (Znth np xs =? 0) eqn:Ez; [discriminate H|].
          destruct inf; [discriminate H|]. split; [apply Z.eqb_neq, Ez | reflexivity]. }
        destruct Hx0 as [Hx0 ->]. clear H.
        assert (Hlt : Zlength kept < Zlength la) by lia.
        forward.
        sep_apply (sps_take_new (Zlength la) kept ps).
        assert_PROP (0 <= Znth np xs < n521) as Hxr by entailer!.
        forward_call (offset_val (528 * Zlength kept) ps, offset_val (72 * np) na, Tsh, shn,
                      Znth np xs, 521, 5, gv).
        { cancel. }
        { pose proof (wnaf_scalar_range _ Hxr). change (2 ^ (521 - 1)) with (2 ^ 520). lia. }
        Intros ds. rename H into Hds. rename H0 into Hdig. rename H1 into Hval.
        pose proof (wnaf_bits_range ds) as Hwb. rewrite <- Zlength_correct, Hds in Hwb.
        sep_apply (sps_put_new (Zlength la) kept ds ps).
        forward.
        forward.
        rewrite upd_Znth_same by (rewrite sps_vals_Zlength; lia).
        cbn [fst].
        rewrite upd_Znth_twice by (rewrite sps_vals_Zlength; lia).
        change (map Vint (map Int.repr ds), Vint (Int.repr (wnaf_bits ds)))
          with (sps_val (ds, Znth np Ps)).
        rewrite sps_vals_upd by lia.
        forward.
        forward.
        { rewrite sps_vals_Znth_last. entailer!. }
        rewrite sps_vals_Znth_last. unfold sps_val at 1. cbv iota beta. cbn [fst].
        forward_if (PROP ()
          LOCAL (temp _np (Vlong (Int64.repr np)); temp _no (Vlong (Int64.repr (Zlength kept)));
                 temp _bits (Vint (Int.repr (Z.max bits (wnaf_bits ds))));
                 temp _bits_ng_261 (Vint (Int.repr 0));
                 temp _bits_ng_1 (Vint (Int.repr 0)); lvar _ng_261 t_scalar v_ng_261;
                 lvar _ng_1 t_scalar v_ng_1;
                 lvar _wnaf_ng_261 (tarray tint 262) v_wnaf_ng_261;
                 lvar _wnaf_ng_1 (tarray tint 262) v_wnaf_ng_1;
                 lvar _tmpa t_ge v_tmpa; gvars gv; temp _state state;
                 temp _r r; temp _num (Vlong (Int64.repr (Zlength la))); temp _a a;
                 temp _na na; temp _ng (if has_ng then ng else nullval))
          SEP (data_at Tsh (tarray t_strauss_point_state (Zlength la))
                 (sps_vals (kept ++ [(ds, Znth np Ps)]) (Zlength la)) ps;
               scalar_rep shn (Znth np xs) (offset_val (72 * np) na);
               sc_order_at gv; data_at_ Tsh t_scalar v_ng_261;
               data_at_ Tsh t_scalar v_ng_1;
               data_at_ Tsh (tarray tint 262) v_wnaf_ng_261;
               data_at_ Tsh (tarray tint 262) v_wnaf_ng_1; data_at_ Tsh t_ge v_tmpa;
               data_at shs t_strauss_state (prej, (pre_a, ps)) state;
               elems 224 (gej_at Tsh) tab prej;
               data_at_ Tsh (tarray t_gej (8 * (Zlength la - Zlength kept)))
                 (offset_val (224 * (8 * Zlength kept)) prej);
               data_at_ Tsh (tarray t_ge (8 * Zlength la)) pre_a;
               if alias then emp else data_at_ shr t_gej r;
               gej_rep (if alias then shr else sha) X Y Zc false (offset_val (224 * np) a);
               hole 224 (gej_at (if alias then shr else sha)) np la a;
               hole 72 (scalar_rep shn) np xs na;
               if has_ng then scalar_rep shg g ng else emp;
               ge_storage_array Ers lg (gv _secp521r1_pre_g);
               ge_storage_array Ers lg261 (gv _secp521r1_pre_g_261);
               modinfo_fe_at gv; ctz64_table_at gv)).
        { forward. forward.
          { rewrite sps_vals_Znth_last. entailer!. }
          rewrite sps_vals_Znth_last. unfold sps_val at 1. cbv iota beta. cbn [fst].
          entailer!. rewrite Z.max_r by lia. reflexivity. }
        { forward. entailer!. rewrite Z.max_l by lia. reflexivity. }
        forward.
        assert (HP : on_curve (Znth np Ps)).
        { rewrite Forall_forall in HPs. apply HPs, Znth_In. lia. }
        assert (HPc : gej_pt (Znth np Ps) X Y Zc false).
        { pose proof (Forall2_Znth _ _ _ Hla np ltac:(lia)) as Hc. rewrite Ec in Hc. exact Hc. }
        sep_apply (gej_uninit_take8 (Zlength la) (Zlength kept) prej); [lia|].
        forward_call (8, offset_val (224 * (8 * Zlength kept)) prej, offset_val (224 * np) a,
                      Tsh, (if alias then shr else sha), Znth np Ps, X, Y, Zc, false).
        { apply prop_right. destruct prej; try contradiction. destruct a; try contradiction.
          simpl. rewrite table_offset by lia. unfold Ptrofs.of_int64.
          rewrite Int64.unsigned_repr by rep_lia. rewrite ptrofs_mul_repr. reflexivity. }
        { cancel. }
        Intros l8. rename H into Hl8. rename H0 into Hl8pt.
        forward.
        Exists (kept ++ [(ds, Znth np Ps)]) (tab ++ l8) (Z.max bits (wnaf_bits ds)).
        rewrite (elems_take 72 (scalar_rep shn) xs np na) by (auto; lia).
        rewrite (elems_take 224 (gej_at (if alias then shr else sha)) la np a) by (auto; lia).
        rewrite Ec. cbn [gej_at].
        rewrite elems_app by assumption. rewrite Htab.
        rewrite Zlength_app, Zlength_cons, Zlength_nil.
        unfold gej_array.
        entailer!.
        apply inv1_keep; auto; lia.
  - Intros kept tab bits. rename H into Hinv.
    pose proof (inv1_le _ _ _ _ _ _ Hinv) as Hno.
    pose proof (inv1_tab_Zlength _ _ _ _ _ _ Hinv) as Htab.
    pose proof (inv1_range _ _ _ _ _ _ Hinv) as Hbits.
    pose proof (inv1_ok _ _ _ _ _ _ Hinv) as Hkept.
    pose proof (inv1_tab _ _ _ _ _ _ Hinv) as Htabpt.
    pose proof (inv1_bits _ _ _ _ _ _ Hinv) as Hkbits.
    pose proof (Zlength_nonneg kept) as Hno0.
    forward. forward.
    sep_apply (ge_uninit_take (Zlength la) (Zlength kept) pre_a); [lia|].
    sep_apply (gej_array_intro Tsh tab (8 * Zlength la) prej); [lia|].
    rewrite <- Htab.
    forward_call (pre_a, prej, Tsh, Tsh, tab_pts kept, tab, gv).
    { apply prop_right. destruct pre_a; try contradiction. destruct prej; try contradiction.
      simpl. rewrite table_size, mul64_repr, Htab. reflexivity. }
    Intros l'. rename H into Hl'.
    rewrite Htab.
    (* The digits of the scalar of G. *)
    forward_if (EX ds1 : list Z, EX ds261 : list Z, EX bits' : Z,
      PROP (g_ok has_ng g ds1 ds261; bits <= bits' <= 521; wnaf_bits ds1 <= bits';
            wnaf_bits ds261 <= bits')
      LOCAL (temp _no (Vlong (Int64.repr (Zlength kept))); temp _bits (Vint (Int.repr bits'));
             temp _bits_ng_261 (Vint (Int.repr (wnaf_bits ds261)));
             temp _bits_ng_1 (Vint (Int.repr (wnaf_bits ds1)));
             lvar _ng_261 t_scalar v_ng_261; lvar _ng_1 t_scalar v_ng_1;
             lvar _wnaf_ng_261 (tarray tint 262) v_wnaf_ng_261;
             lvar _wnaf_ng_1 (tarray tint 262) v_wnaf_ng_1;
             lvar _tmpa t_ge v_tmpa; gvars gv; temp _state state; temp _r r;
             temp _num (Vlong (Int64.repr (Zlength la))); temp _a a; temp _na na;
             temp _ng (if has_ng then ng else nullval))
      SEP (ge_array_m Tsh 1 false 1 false l' pre_a; gej_array Tsh tab prej; modinfo_fe_at gv;
           ctz64_table_at gv;
           data_at_ Tsh (tarray t_ge (8 * (Zlength la - Zlength kept)))
             (offset_val (152 * (8 * Zlength kept)) pre_a);
           data_at_ Tsh t_scalar v_ng_261; data_at_ Tsh t_scalar v_ng_1;
           (if has_ng
            then data_at Tsh (tarray tint 262) (map Vint (map Int.repr ds261)) v_wnaf_ng_261
            else data_at_ Tsh (tarray tint 262) v_wnaf_ng_261);
           (if has_ng
            then data_at Tsh (tarray tint 262) (map Vint (map Int.repr ds1)) v_wnaf_ng_1
            else data_at_ Tsh (tarray tint 262) v_wnaf_ng_1);
           data_at_ Tsh t_ge v_tmpa;
           data_at shs t_strauss_state (prej, (pre_a, ps)) state;
           data_at_ Tsh (tarray t_gej (8 * (Zlength la - Zlength kept)))
             (offset_val (224 * (8 * Zlength kept)) prej);
           data_at Tsh (tarray t_strauss_point_state (Zlength la)) (sps_vals kept (Zlength la)) ps;
           if alias then emp else data_at_ shr t_gej r;
           elems 224 (gej_at (if alias then shr else sha)) la a;
           elems 72 (scalar_rep shn) xs na;
           if has_ng then scalar_rep shg g ng else emp;
           ge_storage_array Ers lg (gv _secp521r1_pre_g);
           ge_storage_array Ers lg261 (gv _secp521r1_pre_g_261);
           sc_order_at gv))%assert.
    { destruct has_ng; entailer!. }
    { destruct has_ng; [|contradiction H]. clear H.
      assert_PROP (0 <= g < n521) as Hg by entailer!.
      forward_call (v_ng_1, v_ng_261, ng, Tsh, Tsh, shg, g, SplitNone).
      { cancel. }
      rewrite <- seq_assoc.
      forward_call (v_wnaf_ng_1, v_ng_1, Tsh, Tsh, g mod 2 ^ 261, 262, 14, gv).
      { apply split_wnaf_1, Hg. }
      Intros ds1. rename H into Hl1. rename H0 into Hd1. rename H1 into Hv1.
      forward.
      rewrite <- seq_assoc.
      forward_call (v_wnaf_ng_261, v_ng_261, Tsh, Tsh, g / 2 ^ 261, 262, 14, gv).
      { apply split_wnaf_261, Hg. }
      Intros ds261. rename H into Hl261. rename H0 into Hd261. rename H1 into Hv261.
      forward.
      pose proof (g_ok_intro g ds1 ds261 Hg Hl1 Hd1 Hv1 Hl261 Hd261 Hv261) as Hgok.
      destruct (g_ok_bits _ _ _ _ Hgok) as [Hb1 Hb261].
      forward_if_bits (Vint (Int.repr (Z.max bits (wnaf_bits ds1)))).
      { forward. entailer!. rewrite Z.max_r by lia. reflexivity. }
      { forward. entailer!. rewrite Z.max_l by lia. reflexivity. }
      forward_if_bits (Vint (Int.repr (Z.max (Z.max bits (wnaf_bits ds1)) (wnaf_bits ds261)))).
      { forward. entailer!. rewrite Z.max_r by lia. reflexivity. }
      { forward. entailer!. rewrite Z.max_l by lia. reflexivity. }
      Exists ds1 ds261 (Z.max (Z.max bits (wnaf_bits ds1)) (wnaf_bits ds261)).
      sep_apply (scalar_rep_data_at_ Tsh (g mod 2 ^ 261) v_ng_1).
      sep_apply (scalar_rep_data_at_ Tsh (g / 2 ^ 261) v_ng_261).
      entailer!. }
    { forward. Exists (@nil Z) (@nil Z) bits. cbn [wnaf_bits].
      destruct has_ng.
      - assert_PROP (field_compatible t_scalar [] ng) as Hp by (clear H; entailer!).
        destruct Hp as [Hp _]. rewrite H in Hp. contradiction Hp.
      - entailer!. apply g_ok_nil. }
    Intros ds1 ds261 bits'.
    rename H into Hgok. rename H0 into Hbits'. rename H1 into Hb1. rename H2 into Hb261.
    pose proof (kept_bits_mono kept bits bits' Hkbits ltac:(lia)) as Hkbits'.
    sep_apply (gej_array_intro (if alias then shr else sha) la (Zlength la) a).
    sep_apply (alias_r_uninit alias shr sha la a r Hal).
    Intros.
    forward_call (r, shr).
    sep_apply (gej_is_intro shr Inf 0 0 0 true r eq_refl).
    sep_apply (gej_is_eq shr Inf (acc bits' (sterms kept ds1 ds261)) r
                 (st_start kept ds1 ds261 bits' ltac:(lia) Hkbits' Hb1 Hb261)).
    pose (INV := fun (C : Prop) (i : Z) (Q : point) =>
      PROP (C)
      LOCAL (temp _i (Vint (Int.repr i)); temp _no (Vlong (Int64.repr (Zlength kept)));
             temp _bits (Vint (Int.repr bits'));
             temp _bits_ng_261 (Vint (Int.repr (wnaf_bits ds261)));
             temp _bits_ng_1 (Vint (Int.repr (wnaf_bits ds1)));
             lvar _ng_261 t_scalar v_ng_261; lvar _ng_1 t_scalar v_ng_1;
             lvar _wnaf_ng_261 (tarray tint 262) v_wnaf_ng_261;
             lvar _wnaf_ng_1 (tarray tint 262) v_wnaf_ng_1;
             lvar _tmpa t_ge v_tmpa; gvars gv; temp _state state; temp _r r;
             temp _num (Vlong (Int64.repr (Zlength la))); temp _a a; temp _na na;
             temp _ng (if has_ng then ng else nullval))
      SEP (gej_is shr Q r; if alias then emp else gej_array sha la a;
           ge_array_m Tsh 1 false 1 false l' pre_a; gej_array Tsh tab prej; modinfo_fe_at gv;
           ctz64_table_at gv;
           data_at_ Tsh (tarray t_ge (8 * (Zlength la - Zlength kept)))
             (offset_val (152 * (8 * Zlength kept)) pre_a);
           data_at_ Tsh t_scalar v_ng_261; data_at_ Tsh t_scalar v_ng_1;
           (if has_ng
            then data_at Tsh (tarray tint 262) (map Vint (map Int.repr ds261)) v_wnaf_ng_261
            else data_at_ Tsh (tarray tint 262) v_wnaf_ng_261);
           (if has_ng
            then data_at Tsh (tarray tint 262) (map Vint (map Int.repr ds1)) v_wnaf_ng_1
            else data_at_ Tsh (tarray tint 262) v_wnaf_ng_1);
           data_at_ Tsh t_ge v_tmpa;
           data_at shs t_strauss_state (prej, (pre_a, ps)) state;
           data_at_ Tsh (tarray t_gej (8 * (Zlength la - Zlength kept)))
             (offset_val (224 * (8 * Zlength kept)) prej);
           data_at Tsh (tarray t_strauss_point_state (Zlength la)) (sps_vals kept (Zlength la)) ps;
           elems 72 (scalar_rep shn) xs na;
           if has_ng then scalar_rep shg g ng else emp;
           ge_storage_array Ers lg (gv _secp521r1_pre_g);
           ge_storage_array Ers lg261 (gv _secp521r1_pre_g_261);
           sc_order_at gv)).
    let I1 := eval cbv beta delta [INV] in
      (EX i : Z, INV (-1 <= i < bits') i (acc (i + 1) (sterms kept ds1 ds261)))%assert in
    let I2 := eval cbv beta delta [INV] in
      (EX i : Z, INV (0 <= i < bits') i (acc i (sterms kept ds1 ds261)))%assert in
    let I3 := eval cbv beta delta [INV] in (INV True (-1) (acc 0 (sterms kept ds1 ds261))) in
    forward_loop I1 continue: I2 break: I3.
    { forward. Exists (bits' - 1). replace (bits' - 1 + 1) with bits' by lia. entailer!. }
    { Intros i. rename H into Hi.
      forward_if.
      2: { forward. assert (i = -1) by lia. subst i. change (-1 + 1) with 0. entailer!. }
      assert (Hi0 : 0 <= i < bits') by lia. clear H Hi.
      (* The doubling. *)
      open_r X Y Zc inf Hc.
      forward_call (r, r, nullval, shr, shr, Tsh, X, Y, Zc, inf, true, false).
      { cancel. }
      Intros vret. destruct vret as [[[X3 Y3] Z3] zr]. cbn [fst snd] in *.
      rename H0 into Hdbl. clear H.
      sep_apply (gej_is_double shr (acc (i + 1) (sterms kept ds1 ds261))
                   (mid i 0 (sterms kept ds1 ds261)) X Y Zc inf X3 Y3 Z3 r Hc
                   (st_acc_on_curve kept ds1 ds261 Hkept (i + 1)) Hdbl
                   (st_double kept ds1 ds261 Hkept i)).
      clear Hc Hdbl X Y Zc inf X3 Y3 Z3 zr.
      (* The multiples of the points. *)
      let I := eval cbv beta delta [INV] in
        (EX j : Z, INV True i (mid i j (sterms kept ds1 ds261)))%assert in
      forward_for_simple_bound (Zlength kept) I.
      { entailer!. }
      { rename i0 into j. rename H into Hj.
        assert (Hkj := kept_Znth_ok kept j Hkept Hj).
        forward. forward.
        { rewrite sps_vals_Znth by lia. entailer!. }
        rewrite sps_vals_Znth by lia.
        pose proof (st_step_kept kept ds1 ds261 Hkept i j ltac:(lia) Hj) as Hstep.
        pose proof (fun H => st_skip_kept kept ds1 ds261 Hkept i j ltac:(lia) Hj H) as Hskip.
        destruct (Znth j kept) as [ds P] eqn:Ej. destruct Hkj as (HP & Hds & Hdig).
        cbn [fst snd] in HP, Hds, Hdig, Hstep, Hskip.
        unfold sps_val at 1. cbv iota beta. cbn [fst].
        pose proof (wnaf_bits_range ds) as Hwb. rewrite <- Zlength_correct, Hds in Hwb.
        apply semax_if_seq. forward_if.
        { assert (Hd : wnaf_digit 5 (Znth i ds))
            by (rewrite Forall_forall in Hdig; apply Hdig, Znth_In; lia).
          pose proof (wnaf_digit_5_range _ Hd) as Hdr.
          forward. forward.
          { rewrite sps_vals_Znth by lia. rewrite Ej. unfold sps_val. cbv iota beta. cbn [fst].
            rewrite !Znth_map by (rewrite ?Zlength_map; lia). entailer!. rep_lia. }
          rewrite sps_vals_Znth by lia. rewrite Ej. unfold sps_val at 1. cbv iota beta. cbn [fst].
          rewrite !Znth_map by (rewrite ?Zlength_map; lia).
          forward. forward. forward.
          forward_if.
          { digit_nonzero Hd0.
            destruct (wnaf_digit_5_idx _ Hd Hd0) as (Hodd & _ & Hidx).
            forward.
            pose proof (Forall2_Zlength Hl') as Hl'len. rewrite tab_pts_Zlength in Hl'len.
            sep_apply (ge_array_m_suffix Tsh 1 false 1 false l' (8 * j) pre_a ltac:(lia)).
            forward_call (v_tmpa, offset_val (152 * (8 * j)) pre_a, Tsh, Tsh,
                          sublist (8 * j) (Zlength l') l', Znth i ds, 5).
            { apply prop_right. destruct pre_a; try contradiction. simpl.
              rewrite table_offset by lia. reflexivity. }
            { cancel. }
            { rewrite Zlength_sublist by lia. lia. }
            destruct (ge_tab_entry (sublist (8 * j) (Zlength l') l') (Znth i ds))
              as [[x y] inf2] eqn:Ee.
            cbn [ge_at_m].
            pose proof (kept_entry_pt kept l' j (Znth i ds) x y inf2 Hl' Hj Hd Hd0 Ee) as Hq.
            rewrite Ej in Hq. cbn [snd] in Hq.
            sep_apply (ge_array_m_join Tsh 1 false 1 false l' (8 * j) pre_a ltac:(lia)).
            { apply (fc_prefix t_ge (8 * Zlength la)); [lia | assumption]. }
            open_r X1 Y1 Z1 inf1 Hc.
            forward_call (r, r, v_tmpa, nullval, shr, shr, Tsh, Tsh, X1, Y1, Z1, inf1,
                          1, false, 2, false, x, y, inf2, true, false).
            { cancel. }
            add_result X3 Y3 Z3 inf3 Hadd.
            sep_apply (gej_is_add shr _ _ _ X1 Y1 Z1 inf1 x y inf2 X3 Y3 Z3 inf3 r Hc
                         (st_mid_on_curve kept ds1 ds261 Hkept i j) Hq Hadd Hstep).
            sep_apply (ge_rep_m_forget Tsh 1 false 2 false x y inf2 v_tmpa).
            entailer!. }
          { digit_zero Hd0.
            forward. sep_apply (gej_is_eq shr _ _ r (Hskip Hd0)). entailer!. } }
        { forward. forward_if.
          { zero_test. }
          forward.
          sep_apply (gej_is_eq shr _ _ r (Hskip (wnaf_bits_Znth0 ds i ltac:(lia) ltac:(lia)))).
          entailer!. } }
      (* The multiple of G. *)
      destruct (g_ok_bits _ _ _ _ Hgok) as [Hb1' Hb261'].
      let I := eval cbv beta delta [INV] in
        (INV True i (mid i (Zlength kept + 1) (sterms kept ds1 ds261))) in
      apply semax_seq' with (P' := I); [|abbreviate_semax].
      { apply semax_if_seq. forward_if.
        { assert (Hng : has_ng = true) by (apply (g_ok_has_ng has_ng g ds1 ds261 i Hgok); lia).
          destruct has_ng; [clear Hng | discriminate Hng].
          assert (Hd : wnaf_digit 14 (Znth i ds1)) by (apply (g_ok_digit1 g ds1 ds261 i Hgok); lia).
          pose proof (wnaf_digit_14_range _ Hd) as Hdr.
          pose proof Hgok as (Hl1 & _).
          forward. forward. forward. forward.
          forward_if.
          { digit_nonzero Hd0.
            destruct (wnaf_digit_14_idx _ Hd Hd0) as (Hodd & _ & Hidx).
            pose proof (g_entry_pt pre_g_pt lg (Znth i ds1) G521 Hlg pre_g_pt_mul Hd Hd0) as Hq.
            destruct Hlg as [Hlglen _].
            forward_call (v_tmpa, gv _secp521r1_pre_g, Tsh, Ers, lg, Znth i ds1, 14).
            open_r X1 Y1 Z1 inf1 Hc.
            forward_call (r, r, v_tmpa, nullval, shr, shr, Tsh, Tsh, X1, Y1, Z1, inf1,
                          1, true, 2, false, fst (Znth ((Z.abs (Znth i ds1) - 1) / 2) lg),
                          (if 0 <? Znth i ds1 then snd (Znth ((Z.abs (Znth i ds1) - 1) / 2) lg)
                           else - snd (Znth ((Z.abs (Znth i ds1) - 1) / 2) lg)),
                          false, true, false).
            { cancel. }
            add_result X3 Y3 Z3 inf3 Hadd.
            sep_apply (gej_is_add shr _ _ _ X1 Y1 Z1 inf1 _ _ false X3 Y3 Z3 inf3 r Hc
                         (st_mid_on_curve kept ds1 ds261 Hkept i (Zlength kept)) Hq Hadd
                         (st_step_g1 kept ds1 ds261 Hkept i ltac:(lia))).
            sep_apply (ge_rep_m_forget Tsh 1 true 2 false
                         (fst (Znth ((Z.abs (Znth i ds1) - 1) / 2) lg))
                         (if 0 <? Znth i ds1 then snd (Znth ((Z.abs (Znth i ds1) - 1) / 2) lg)
                          else - snd (Znth ((Z.abs (Znth i ds1) - 1) / 2) lg)) false v_tmpa).
            entailer!. }
          { digit_zero Hd0.
            forward.
            sep_apply (gej_is_eq shr _ _ r (st_skip_g1 kept ds1 ds261 Hkept i ltac:(lia) Hd0)).
            entailer!. } }
        { forward. forward_if.
          { zero_test. }
          forward.
          sep_apply (gej_is_eq shr _ _ r (st_skip_g1 kept ds1 ds261 Hkept i ltac:(lia)
                       (wnaf_bits_Znth0 ds1 i ltac:(lia) ltac:(lia)))).
          entailer!. } }
      (* The multiple of 2^261 G. *)
      apply semax_if_seq. forward_if.
      { assert (Hng : has_ng = true) by (apply (g_ok_has_ng has_ng g ds1 ds261 i Hgok); lia).
        destruct has_ng; [clear Hng | discriminate Hng].
        assert (Hd : wnaf_digit 14 (Znth i ds261))
          by (apply (g_ok_digit261 g ds1 ds261 i Hgok); lia).
        pose proof (wnaf_digit_14_range _ Hd) as Hdr.
        pose proof Hgok as (_ & Hl261 & _).
        forward. forward. forward. forward.
        forward_if.
        { digit_nonzero Hd0.
          destruct (wnaf_digit_14_idx _ Hd Hd0) as (Hodd & _ & Hidx).
          pose proof (g_entry_pt pre_g_261_pt lg261 (Znth i ds261) G261 Hlg261
                        pre_g_261_pt_mul Hd Hd0) as Hq.
          destruct Hlg261 as [Hlglen _].
          forward_call (v_tmpa, gv _secp521r1_pre_g_261, Tsh, Ers, lg261, Znth i ds261, 14).
          open_r X1 Y1 Z1 inf1 Hc.
          forward_call (r, r, v_tmpa, nullval, shr, shr, Tsh, Tsh, X1, Y1, Z1, inf1,
                        1, true, 2, false, fst (Znth ((Z.abs (Znth i ds261) - 1) / 2) lg261),
                        (if 0 <? Znth i ds261
                         then snd (Znth ((Z.abs (Znth i ds261) - 1) / 2) lg261)
                         else - snd (Znth ((Z.abs (Znth i ds261) - 1) / 2) lg261)),
                        false, true, false).
          { cancel. }
          add_result X3 Y3 Z3 inf3 Hadd.
          sep_apply (gej_is_add shr _ _ _ X1 Y1 Z1 inf1 _ _ false X3 Y3 Z3 inf3 r Hc
                       (st_mid_on_curve kept ds1 ds261 Hkept i (Zlength kept + 1)) Hq Hadd
                       (st_step_g261 kept ds1 ds261 Hkept i ltac:(lia))).
          sep_apply (ge_rep_m_forget Tsh 1 true 2 false
                       (fst (Znth ((Z.abs (Znth i ds261) - 1) / 2) lg261))
                       (if 0 <? Znth i ds261
                        then snd (Znth ((Z.abs (Znth i ds261) - 1) / 2) lg261)
                        else - snd (Znth ((Z.abs (Znth i ds261) - 1) / 2) lg261)) false v_tmpa).
          Exists i. entailer!. }
        { digit_zero Hd0.
          forward.
          sep_apply (gej_is_eq shr _ _ r (st_skip_g261 kept ds1 ds261 Hkept i ltac:(lia) Hd0)).
          Exists i. entailer!. } }
      { forward. forward_if.
        { zero_test. }
        forward.
        sep_apply (gej_is_eq shr _ _ r (st_skip_g261 kept ds1 ds261 Hkept i ltac:(lia)
                     (wnaf_bits_Znth0 ds261 i ltac:(lia) ltac:(lia)))).
        Exists i. entailer!. } }
    { Intros i. forward. Exists (i - 1). replace (i - 1 + 1) with i by lia. entailer!. }
    (* The end of the function. *)
    unfold POSTCONDITION, abbreviate.
    rewrite normal_ret_assert_elim.
    sep_apply (gej_is_eq shr _ _ r
                 (st_result kept ds1 ds261 Hkept Ps xs has_ng g HPs
                    (inv1_done Ps xs kept tab bits ltac:(rewrite HlenP; exact Hinv) ltac:(lia))
                    Hgok)).
    pose proof (Forall2_Zlength Hl') as Hl'len. rewrite tab_pts_Zlength in Hl'len.
    sep_apply (gej_tab_forget (Zlength la) (Zlength kept) tab prej FCprej ltac:(lia) Htab).
    sep_apply (ge_tab_forget (Zlength la) (Zlength kept) l' pre_a FCprea ltac:(lia)
                 (eq_sym Hl'len)).
    sep_apply (sc_array_intro shn xs na FCna).
    sep_apply (ecmult_consts_intro gv lg lg261 Hlg Hlg261).
    sep_apply (wnaf_ng_forget has_ng ds1 v_wnaf_ng_1).
    sep_apply (wnaf_ng_forget has_ng ds261 v_wnaf_ng_261).
    forward.
    cancel.
Qed.
