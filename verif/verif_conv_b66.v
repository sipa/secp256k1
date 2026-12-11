(** secp521r1_fe_set_b66_mod, secp521r1_fe_set_b66_limit and secp521r1_fe_get_b66 satisfy their
    specifications. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.conv_base fv521.conv_b66_lemmas.

Definition Gprog : funspecs := fe_specs.

Lemma body_fe_set_b66_mod :
  semax_body Vprog Gprog f_secp521r1_fe_impl_set_b66_mod fe_set_b66_mod_spec.
Proof.
  start_function.
  rename H into Lbs, H0 into Hbs.
  destruct (set_b66_limbs bs Lbs Hbs)
    as (l0 & l1 & l2 & l3 & l4 & l5 & l6 & l7 & l8 & r0 & r8
        & E0 & E1 & E2 & E3 & E4 & E5 & E6 & E7 & E8 & Ul & Er0 & Er8 & Hmag & Hval).
  assert (Ul' : Forall is_u64 [l0; l1; l2; l3; l4; l5; l6; l7; l8]) by exact Ul.
  clear Ul. split_Forall.
  unfold bytes_at. rewrite Lbs. rewrite fe_uninit.
  (* Limb j: 8 loads of bytes, and the assignment, which gives the value lj. *)
  pose_ranges bs Hbs 58 8%nat.
  do 8 fwd_byte. forward. simpl_upd. cnorm64. rewrite <- E0. clear E0. clear_ranges bs. deadvars!.
  pose_ranges bs Hbs 51 8%nat.
  do 8 fwd_byte. forward. simpl_upd. cnorm64. rewrite <- E1. clear E1. clear_ranges bs. deadvars!.
  pose_ranges bs Hbs 44 8%nat.
  do 8 fwd_byte. forward. simpl_upd. cnorm64. rewrite <- E2. clear E2. clear_ranges bs. deadvars!.
  pose_ranges bs Hbs 37 8%nat.
  do 8 fwd_byte. forward. simpl_upd. cnorm64. rewrite <- E3. clear E3. clear_ranges bs. deadvars!.
  pose_ranges bs Hbs 29 8%nat.
  do 8 fwd_byte. forward. simpl_upd. cnorm64. rewrite <- E4. clear E4. clear_ranges bs. deadvars!.
  pose_ranges bs Hbs 22 8%nat.
  do 8 fwd_byte. forward. simpl_upd. cnorm64. rewrite <- E5. clear E5. clear_ranges bs. deadvars!.
  pose_ranges bs Hbs 15 8%nat.
  do 8 fwd_byte. forward. simpl_upd. cnorm64. rewrite <- E6. clear E6. clear_ranges bs. deadvars!.
  pose_ranges bs Hbs 8 8%nat.
  do 8 fwd_byte. forward. simpl_upd. cnorm64. rewrite <- E7. clear E7. clear_ranges bs. deadvars!.
  pose_ranges bs Hbs 0 8%nat.
  do 8 fwd_byte. forward. simpl_upd. cnorm64. rewrite <- E8. clear E8. clear_ranges bs. deadvars!.
  (* r->n[0] += r->n[8] >> 57; r->n[8] &= M57 *)
  fwd. fwd. forward. simpl_upd. cnorm64. rewrite <- Er0.
  fwd. forward. simpl_upd. cnorm64. rewrite <- Er8.
  assert (Hrep : data_at shr t_fe
                    [u64 r0; u64 l1; u64 l2; u64 l3; u64 l4; u64 l5; u64 l6; u64 l7; u64 r8] r
                  |-- fe_rep shr 1 false (be_val bs) r).
  { change (fe_at shr [r0; l1; l2; l3; l4; l5; l6; l7; r8] r
            |-- fe_rep shr 1 false (be_val bs) r).
    apply fe_rep_intro; [assumption | discriminate | assumption]. }
  sep_apply Hrep.
  forward_call (r, shr, 1, false, be_val bs).
  unfold bytes_at. rewrite Lbs.
  entailer!.
Qed.

Lemma body_fe_set_b66_limit :
  semax_body Vprog Gprog f_secp521r1_fe_impl_set_b66_limit fe_set_b66_limit_spec.
Proof.
  start_function.
  rename H into Lbs, H0 into Hbs.
  destruct (b66_limit_flag bs Lbs Hbs) as (Hall & Hflag).
  unfold bytes_at. rewrite Lbs.
  forward.
  forward_for_simple_bound 66 (EX i : Z,
    PROP ()
    LOCAL (temp _all (Vint (Int.repr (fold_left Z.land (sublist 1 i bs) 255)));
           temp _r r; temp _a a)
    SEP (data_at_ shr t_fe r; data_at sha (tarray tuchar 66) (map Vint (map Int.repr bs)) a)).
  - entailer!. rewrite sublist_nil. reflexivity.
  - pose proof (is_bytes_Znth bs i Hbs ltac:(lia)).
    fwd_byte.
    forward.
    entailer!.
    f_equal. f_equal.
    rewrite (sublist_split 1 i (i + 1)) by lia. rewrite sublist_len_1 by lia.
    rewrite fold_left_app. reflexivity.
  - (* overflow *)
    pose proof (is_bytes_Znth bs 0 Hbs ltac:(lia)).
    fwd_byte. fwd_byte.
    forward.
    rewrite ?int_eq_255 by exact Hall.
    rewrite overflow_val, ?zlt_ltb, ?zeq_eqb.
    match goal with |- context [temp _overflow (Vint (Int.repr (Z.b2z ?b)))] =>
      set (ov := b) in *
    end.
    replace (data_at sha (tarray tuchar 66) (map Vint (map Int.repr bs)) a)
      with (bytes_at sha bs a) by (unfold bytes_at; rewrite Lbs; reflexivity).
    forward_call (r, a, shr, sha, bs).
    forward.
    entailer!.
    rewrite ?b2z_eq_zero, ?negb_involutive, Hflag.
    unfold bool_int. destruct ov; reflexivity.
Qed.

Lemma body_fe_get_b66 :
  semax_body Vprog Gprog f_secp521r1_fe_impl_get_b66 fe_get_b66_spec.
Proof.
  start_function.
  unfold fe_rep, fe_at. Intros l.
  rename H into Hm, H0 into Hn, H1 into Hv.
  pose proof (Hn eq_refl) as Hn'.
  pose proof (fe_mag_is_u64 _ _ Hm) as Ul.
  pose proof (fe_mag_Zlength _ _ Hm) as Ll.
  destruct (b66_bytes_spec l Hn') as (Lb & Rb & Vb).
  assert (Hx : be_val (b66_bytes l) = x mod p521).
  { rewrite Vb, <- Hv. symmetry. apply Z.mod_small, fe_norm_range. assumption. }
  unfold u64s.
  forward_for_simple_bound 66 (EX i : Z,
    PROP ()
    LOCAL (temp _r r; temp _a a)
    SEP (data_at shr (tarray tuchar 66)
           (Zrepeat Vundef (66 - i)
            ++ map Vint (map Int.repr (sublist (66 - i) 66 (b66_bytes l)))) r;
         data_at sha t_fe (map Vlong (map Int64.repr l)) a))%assert.
  - entailer!.
  - rename H into Hi.
    destruct (get_b66_byte l i Hn' Hi) as (Hlimb & Hshift & _).
    pose proof (b66_bytes_Znth l i Hn' Hi) as Hb.
    (* limb, shift *)
    forward; [tc_div58|].
    rewrite ?mul_repr, divs_repr by rep_lia.
    forward; [tc_div58|].
    rewrite ?mul_repr, mods_repr by rep_lia.
    set (limb := 8 * i / 58) in *. set (shift := (8 * i) mod 58) in *.
    assert (Ulimb : is_u64 (Znth limb l)) by (apply (is_u64_Znth l limb Ul); lia).
    (* v = a->n[limb] >> shift *)
    forward.
    forward; [tc_shift64|].
    cnorm64.
    (* shift > 50 && limb < 8 *)
    forward_if (temp _t'1 (Vint (Int.repr (if andb (50 <? shift) (limb <? 8) then 1 else 0)))).
    { forward. entailer!.
      destruct (Z.ltb_spec 50 shift); [|lia].
      destruct (zlt limb 8); destruct (Z.ltb_spec limb 8); try lia; reflexivity. }
    { forward. entailer!. destruct (Z.ltb_spec 50 shift); [lia|]. reflexivity. }
    forward_if (temp _v (u64 (if andb (50 <? shift) (limb <? 8)
                              then Z.lor (Z.shiftr (Znth limb l) shift)
                                         (Z.shiftl (Znth (limb + 1) l) (58 - shift))
                              else Z.shiftr (Znth limb l) shift))).
    { clear H. revert H'.
      destruct (Z.ltb_spec 50 shift); destruct (Z.ltb_spec limb 8); cbn [andb]; intro H';
        try (exfalso; lia).
      assert (Ulimb1 : is_u64 (Znth (limb + 1) l)) by (apply (is_u64_Znth l _ Ul); lia).
      forward.
      forward; [tc_shift64|].
      rewrite sub_repr. cnorm64.
      entailer!. }
    { assert (Hc : andb (50 <? shift) (limb <? 8) = false).
      { destruct (andb (50 <? shift) (limb <? 8)); [|reflexivity].
        apply (f_equal Int.unsigned) in H. vm_compute in H. discriminate H. }
      forward. entailer!. rewrite Hc. reflexivity. }
    (* r[65 - i] = v & 0xFF *)
    forward.
    rewrite byte_store_val, <- Hb.
    entailer!.
    apply derives_refl'. f_equal.
    replace (65 - i) with (66 - i - 1) by lia. replace (66 - (i + 1)) with (66 - i - 1) by lia.
    apply upd_Znth_fill_bytes; lia.
  - change (66 - 66) with 0. rewrite sublist_same by lia.
    change (Zrepeat Vundef 0) with (@nil val). rewrite app_nil_l.
    assert (Hrep : data_at sha t_fe (map Vlong (map Int64.repr l)) a |-- fe_rep sha m true x a).
    { change (fe_at sha l a |-- fe_rep sha m true x a).
      apply fe_rep_intro; assumption. }
    sep_apply Hrep.
    Exists (b66_bytes l).
    unfold bytes_at. rewrite Lb.
    entailer!.
Qed.
