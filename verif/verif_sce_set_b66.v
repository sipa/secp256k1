(** secp521r1_scalar_set_b66 (src/secp521r1/scalar_9x64_impl.h) satisfies [scalar_set_b66_spec],
    given the specifications of secp256k1_read_be64, secp521r1_scalar_check_overflow,
    secp521r1_scalar_reduce and the int128 functions.

    The limbs that the first loop reads are [b66_limbs bs]; the second loop is the carry chain
    [fold_inv] (sce_b66.v). *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_int128 fv521.spec_scalar
  fv521.sc_lemmas fv521.conv_base fv521.conv_b66_lemmas fv521.sce_b66 fv521.sce_bytes.

Definition Gprog : funspecs := int128_specs ++ sc_helper_specs ++ scalar_specs.

Lemma body_scalar_set_b66 : semax_body Vprog Gprog f_secp521r1_scalar_set_b66 scalar_set_b66_spec.
Proof.
  start_function.
  rename H into Lbs, H0 into Hbs, H1 into Hovf.
  destruct (b66_limbs_range bs Lbs Hbs) as [Ul Utop].
  pose proof (b66_limbs_val bs Lbs) as Vl.
  pose proof (b66_limbs_top bs Lbs Hbs) as Etop.
  pose proof (b66_limbs_Zlength bs) as Ll.
  pose proof (b66_limbs_Znth bs) as Enth.
  pose proof (fun lr t => set_b66_fold bs lr t Lbs Hbs) as Hfold.
  set (l := b66_limbs bs) in *. clearbody l.
  assert_PROP (field_compatible (tarray tuchar (Zlength bs)) [] b66) as FCb
    by (unfold bytes_at; entailer!).
  (* r->d[i] = secp256k1_read_be64(&b66[58 - 8*i]) *)
  forward_for_simple_bound 8 (EX i : Z,
    PROP ()
    LOCAL (temp _r r; temp _b66 b66; temp _overflow ovf; lvar _t t_u128 v_t; gvars gv)
    SEP (data_at_ Tsh t_u128 v_t;
         data_at shr t_scalar
           (map Vlong (map Int64.repr (sublist 0 i l)) ++ Zrepeat Vundef (9 - i)) r;
         bytes_at shb bs b66;
         if has_ovf then data_at_ sho tint ovf else emp;
         sc_order_at gv; sc_order_c_at gv))%assert.
  - entailer!.
  - rename H into Hi.
    rewrite (bytes_at_split8 shb bs b66 (58 - 8 * i)) by (auto; lia).
    Intros.
    forward_call (offset_val (58 - 8 * i) b66, shb, sublist (58 - 8 * i) (58 - 8 * i + 8) bs).
    { split; [rewrite Zlength_sublist by lia; lia | apply Forall_sublist; exact Hbs]. }
    forward.
    rewrite <- (Enth i Hi), upd_Znth_next_limb by lia.
    sep_apply (bytes_at_join8 shb bs b66 (58 - 8 * i)); [lia | lia |].
    entailer!.
  - (* r->d[8] = ((uint64_t)b66[0] << 8) | b66[1] *)
    pose proof (is_bytes_Znth bs 0 Hbs ltac:(lia)) as Hb0.
    pose proof (is_bytes_Znth bs 1 Hbs ltac:(lia)) as Hb1.
    unfold bytes_at. rewrite Lbs.
    fwd_byte. fwd_byte.
    forward.
    cnorm64. rewrite <- Etop, upd_Znth_next_limb by lia.
    change (8 + 1) with 9. change (9 - 9) with 0. rewrite sublist_same by lia.
    change (Zrepeat Vundef 0) with (@nil val). rewrite app_nil_r.
    clear Hb0 Hb1 Etop Enth.
    assert (Ul0 : Forall is_u64 l) by exact Ul.
    assert (U8 : is_u64 (Znth 8 l)) by (unfold is_u64; lia).
    (* over = secp521r1_scalar_check_overflow(r): the call and the assignment one by one,
       because forward_call on both needs two minutes for the identifier [_over]. *)
    rewrite sc_at_fold.
    rewrite <- seq_assoc.
    forward_call (r, shr, l, gv).
    forward.
    rewrite Vl.
    (* high = r->d[8] >> 9; r->d[8] &= 0x1FF *)
    unfold sc_at, u64s.
    fwd. fwd. fwd. forward.
    cnorm64. rewrite !upd_Znth_map.
    destruct (top_split_range l Ll Ul) as (Ll' & Ul' & Hhigh).
    set (l' := upd_Znth 8 l (Z.land (Znth 8 l) 511)) in *.
    set (high := Z.shiftr (Znth 8 l) 9) in *.
    deadvars!.
    clearbody l' high. clear U8 Utop Vl Ll Ul Ul0 l.
    (* secp256k1_u128_from_u64(&t, 0) *)
    forward_call (v_t, Tsh, 0).
    { unfold is_u64; lia. }
    (* The fold *)
    forward_for_simple_bound 9 (EX i : Z, EX lr : list Z, EX t : Z,
      PROP (fold_inv l' high i lr t)
      LOCAL (temp _high (u64 high);
             temp _over (Vint (Int.repr (if n521 <=? be_val bs then 1 else 0)));
             temp _r r; temp _overflow ovf; lvar _t t_u128 v_t; gvars gv)
      SEP (u128_at Tsh t v_t;
           data_at shr t_scalar (map Vlong (map Int64.repr lr)) r;
           sc_order_at gv; sc_order_c_at gv;
           data_at shb (tarray tuchar 66) (map Vint (map Int.repr bs)) b66;
           if has_ovf then data_at_ sho tint ovf else emp))%assert.
    { Exists l' 0. entailer!. apply fold_inv_init; assumption. }
    { Intros. rename H into Hi, H0 into Hinv.
      pose proof (fold_inv_Zlength _ _ _ _ _ Hinv) as Llr.
      pose proof (fold_inv_range _ _ _ _ _ Hinv) as Ulr.
      assert (Ui : is_u64 (Znth i lr)) by (apply (is_u64_Znth lr i Ulr); lia).
      assert (Uh : is_u64 high) by exact Hhigh.
      pose proof (fold_inv_step l' high i lr t Ll' Hhigh Hi Hinv) as Hstep.
      cbv zeta in Hstep.
      forward.
      forward_call (v_t, Tsh, t, Znth i lr).
      set (t1 := u128_accum_u64 t (Znth i lr)) in *.
      forward_if
        (PROP ()
         LOCAL (temp _i (Vint (Int.repr i)); temp _high (u64 high);
                temp _over (Vint (Int.repr (if n521 <=? be_val bs then 1 else 0)));
                temp _r r; temp _overflow ovf; lvar _t t_u128 v_t; gvars gv)
         SEP (u128_at Tsh (if i <? 5 then u128_accum_mul t1 high (Znth i sc_order_c_limbs)
                           else t1) v_t;
              data_at shr t_scalar (map Vlong (map Int64.repr lr)) r;
              sc_order_at gv; sc_order_c_at gv;
              data_at shb (tarray tuchar 66) (map Vint (map Int.repr bs)) b66;
              if has_ovf then data_at_ sho tint ovf else emp)).
      { assert (Uc : is_u64 (Znth i sc_order_c_limbs)) by (apply sc_order_c_limbs_Znth; lia).
        assert (Lc : Zlength sc_order_c_limbs = 5) by reflexivity.
        unfold sc_order_c_at, u64s.
        forward.
        forward_call (v_t, Tsh, t1, high, Znth i sc_order_c_limbs).
        entailer!.
        destruct (Z.ltb_spec i 5); [|lia].
        unfold sc_order_c_at, u64s. cancel. }
      { forward. entailer!. destruct (Z.ltb_spec i 5); [lia|]. cancel. }
      set (t2 := if i <? 5 then u128_accum_mul t1 high (Znth i sc_order_c_limbs) else t1) in *.
      forward_call (v_t, Tsh, t2).
      forward.
      forward_call (v_t, Tsh, t2, 64).
      Exists (upd_Znth i lr (u128_to_u64 t2)) (u128_rshift t2 64).
      rewrite !upd_Znth_map.
      entailer!. }
    Intros lr t. rename H into Hinv.
    pose proof (fold_inv_Zlength _ _ _ _ _ Hinv) as Llr.
    pose proof (fold_inv_range _ _ _ _ _ Hinv) as Ulr.
    assert (Ulr' : Forall is_u64 lr) by exact Ulr.
    sep_apply (u128_at_data_at_ Tsh t v_t).
    (* secp521r1_scalar_reduce(r, secp521r1_scalar_check_overflow(r)) *)
    rewrite sc_at_fold.
    forward_call (r, shr, lr, gv).
    forward_call (r, shr, lr, (n521 <=? limbs_val lr), gv).
    rewrite (Hfold lr t Hinv).
    assert (Hrep : sc_at shr (sc_limbs (be_val bs mod n521)) r
                   |-- scalar_rep shr (be_val bs mod n521) r).
    { pose proof (Z.mod_pos_bound (be_val bs) n521 n521_pos). unfold scalar_rep. entailer!. }
    sep_apply Hrep. clear Hrep.
    deadvars!.
    (* if (overflow) *overflow = over *)
    destruct has_ovf.
    + forward_if
        (PROP ()
         LOCAL (temp _r r; lvar _t t_u128 v_t; gvars gv)
         SEP (scalar_rep shr (be_val bs mod n521) r; sc_order_at gv;
              data_at_ Tsh t_u128 v_t; sc_order_c_at gv;
              data_at shb (tarray tuchar 66) (map Vint (map Int.repr bs)) b66;
              data_at sho tint (bool_int (n521 <=? be_val bs)) ovf)).
      * forward. entailer!.
      * assert_PROP False by entailer!. contradiction.
      * forward_call r.
        unfold bytes_at. rewrite Lbs.
        entailer!.
    + rewrite (Hovf eq_refl).
      forward_if
        (PROP ()
         LOCAL (temp _r r; lvar _t t_u128 v_t; gvars gv)
         SEP (scalar_rep shr (be_val bs mod n521) r; sc_order_at gv;
              data_at_ Tsh t_u128 v_t; sc_order_c_at gv;
              data_at shb (tarray tuchar 66) (map Vint (map Int.repr bs)) b66)).
      * destruct H.
      * forward. entailer!.
      * forward_call r.
        unfold bytes_at. rewrite Lbs.
        entailer!.
Qed.
