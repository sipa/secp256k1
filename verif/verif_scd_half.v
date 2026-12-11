(** secp521r1_scalar_half (src/secp521r1/scalar_9x64_impl.h) satisfies its specification. The
    arithmetic of the loop is in scd_chain.v. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_int128 fv521.spec_scalar.
Require Import fv521.ops_base fv521.sc_lemmas fv521.scd_chain fv521.scd_vst.

Definition Gprog : funspecs := int128_specs ++ sc_helper_specs ++ scalar_specs.

Lemma body_scalar_half : semax_body Vprog Gprog f_secp521r1_scalar_half scalar_half_spec.
Proof.
  start_function.
  pose proof (sc_limbs_Zlength x) as Hla.
  pose proof (is_u64_sc_limb x 0 ltac:(lia)) as U0.
  destruct alias.
  - (* r is a *)
    rewrite (H eq_refl) in *. clear H.
    unfold scalar_rep, sc_at, sc_order_half_at. Intros. rename H into Hx.
    unfold u64s.
    forward.                               (* a->d[0] *)
    forward. norm64. rewrite half_mask_val. (* mask *)
    forward_call r.                        (* SECP521R1_SCALAR_VERIFY(a) *)
    forward_call (v_t, Tsh, 0); [solve_u64|].
    deadvars!.
    forward_for_simple_bound 9
      (EX i : Z, EX lr : list Z, EX c : Z,
       PROP (chain_inv 0 (sc_limbs (x / 2)) (half_add_limbs (Z.odd x)) i lr c)
       LOCAL (temp _mask (u64 (half_mask x)); lvar _t t_u128 v_t; gvars gv;
              temp _r r; temp _a r)
       SEP (u128_at Tsh c v_t;
            data_at shr t_scalar (u64s (lr ++ sublist i 9 (sc_limbs x))) r;
            data_at Ers (tarray tulong 9) (u64s sc_order_half_limbs)
              (gv _secp521r1_scalar_order_half)))%assert.
    { Exists (@nil Z) 0. entailer!. apply chain_inv_init. lia. }
    { Intros. rename H into Hi, H0 into Hinv.
      pose proof (chain_inv_Zlength _ _ _ _ _ _ Hinv) as Hlen.
      pose proof (chain_inv_carry_u64 _ _ _ _ _ _ Hinv) as Hc.
      pose proof (is_u64_sc_limb x i Hi) as Ua.
      pose proof (is_u64_sc_limb (x / 2) i Hi) as Us.
      pose proof (is_u64_order_half_limb i Hi) as Uh.
      pose proof (is_u64_half_add_limb (Z.odd x) i Hi) as Ub.
      pose proof (chain_inv_step _ _ _ _ _ _ Hinv) as Hstep.
      rewrite sc_limbs_Zlength, half_add_limbs_Zlength in Hstep.
      specialize (Hstep ltac:(lia) ltac:(lia) Us Ub).
      set (la := sc_limbs x) in *.
      unfold u64s.
      forward.                             (* a->d[i] *)
      rewrite (Znth_out_alias lr la i i) by lia.
      fwds.                                (* shifted = a->d[i] >> 1 *)
      forward_if (temp _shifted (u64 (Znth i (sc_limbs (x / 2))))).
      { pose proof (is_u64_sc_limb x (i + 1) ltac:(lia)) as Ua1. fold la in Ua1.
        forward.                           (* a->d[i + 1] *)
        rewrite (Znth_out_alias lr la i (i + 1)) by lia.
        fwds.                              (* shifted |= a->d[i + 1] << 63 *)
        unfold la. rewrite half_shifted_val by lia.
        entailer!. }
      { assert (E8 : Z.shiftr (Znth i la) 1 = Znth i (sc_limbs (x / 2))).
        { replace i with 8 by lia. apply half_shifted_top. pose proof n521_lt_576. lia. }
        rewrite E8. forward. entailer!. }
      forward_call (v_t, Tsh, c, Znth i (sc_limbs (x / 2))).
      forward.                             (* secp521r1_scalar_order_half[i] *)
      forward_call (v_t, Tsh, u128_accum_u64 c (Znth i (sc_limbs (x / 2))),
                    Znth i (half_add_limbs (Z.odd x))).
      { apply prop_right. cbn [typeof]. rewrite half_addend_val by lia. reflexivity. }
      forward_call (v_t, Tsh, u128_accum_u64 (u128_accum_u64 c (Znth i (sc_limbs (x / 2))))
                                (Znth i (half_add_limbs (Z.odd x)))).
      forward.                             (* r->d[i] *)
      forward_call (v_t, Tsh, u128_accum_u64 (u128_accum_u64 c (Znth i (sc_limbs (x / 2))))
                                (Znth i (half_add_limbs (Z.odd x))), 64).
      set (s := u128_accum_u64 (u128_accum_u64 c (Znth i (sc_limbs (x / 2))))
                  (Znth i (half_add_limbs (Z.odd x)))) in *.
      rewrite (upd_out_alias lr la i) by lia.
      Exists (lr ++ [u128_to_u64 s]) (u128_rshift s 64).
      unfold u64s.
      entailer!. }
    Intros lr c. rename H into Hinv.
    destruct (half_chain_final x lr c Hx Hinv) as (L & U & V).
    rewrite out_alias_final.
    forward_call r.                        (* SECP521R1_SCALAR_VERIFY(r) *)
    sep_apply (u128_at_data_at_ Tsh c v_t).
    sep_apply (scalar_rep_of_limbs shr lr (sc_half x) r).
    { apply sc_half_range. }
    unfold sc_order_half_at.
    entailer!.
  - (* r is not a *)
    clear H.
    unfold scalar_rep, sc_at, sc_order_half_at. Intros. rename H into Hx.
    unfold u64s.
    rewrite sc_uninit_eq.
    forward.                               (* a->d[0] *)
    forward. norm64. rewrite half_mask_val. (* mask *)
    forward_call a.                        (* SECP521R1_SCALAR_VERIFY(a) *)
    forward_call (v_t, Tsh, 0); [solve_u64|].
    deadvars!.
    forward_for_simple_bound 9
      (EX i : Z, EX lr : list Z, EX c : Z,
       PROP (chain_inv 0 (sc_limbs (x / 2)) (half_add_limbs (Z.odd x)) i lr c)
       LOCAL (temp _mask (u64 (half_mask x)); lvar _t t_u128 v_t; gvars gv;
              temp _r r; temp _a a)
       SEP (u128_at Tsh c v_t;
            data_at shr t_scalar (u64s lr ++ Zrepeat Vundef (9 - i)) r;
            data_at sha t_scalar (u64s (sc_limbs x)) a;
            data_at Ers (tarray tulong 9) (u64s sc_order_half_limbs)
              (gv _secp521r1_scalar_order_half)))%assert.
    { Exists (@nil Z) 0. entailer!. apply chain_inv_init. lia. }
    { Intros. rename H into Hi, H0 into Hinv.
      pose proof (chain_inv_Zlength _ _ _ _ _ _ Hinv) as Hlen.
      pose proof (chain_inv_carry_u64 _ _ _ _ _ _ Hinv) as Hc.
      pose proof (is_u64_sc_limb x i Hi) as Ua.
      pose proof (is_u64_sc_limb (x / 2) i Hi) as Us.
      pose proof (is_u64_order_half_limb i Hi) as Uh.
      pose proof (is_u64_half_add_limb (Z.odd x) i Hi) as Ub.
      pose proof (chain_inv_step _ _ _ _ _ _ Hinv) as Hstep.
      rewrite sc_limbs_Zlength, half_add_limbs_Zlength in Hstep.
      specialize (Hstep ltac:(lia) ltac:(lia) Us Ub).
      set (la := sc_limbs x) in *.
      unfold u64s.
      forward.                             (* a->d[i] *)
      fwds.                                (* shifted = a->d[i] >> 1 *)
      forward_if (temp _shifted (u64 (Znth i (sc_limbs (x / 2))))).
      { pose proof (is_u64_sc_limb x (i + 1) ltac:(lia)) as Ua1. fold la in Ua1.
        forward.                           (* a->d[i + 1] *)
        fwds.                              (* shifted |= a->d[i + 1] << 63 *)
        unfold la. rewrite half_shifted_val by lia.
        entailer!. }
      { assert (E8 : Z.shiftr (Znth i la) 1 = Znth i (sc_limbs (x / 2))).
        { replace i with 8 by lia. apply half_shifted_top. pose proof n521_lt_576. lia. }
        rewrite E8. forward. entailer!. }
      forward_call (v_t, Tsh, c, Znth i (sc_limbs (x / 2))).
      forward.                             (* secp521r1_scalar_order_half[i] *)
      forward_call (v_t, Tsh, u128_accum_u64 c (Znth i (sc_limbs (x / 2))),
                    Znth i (half_add_limbs (Z.odd x))).
      { apply prop_right. cbn [typeof]. rewrite half_addend_val by lia. reflexivity. }
      forward_call (v_t, Tsh, u128_accum_u64 (u128_accum_u64 c (Znth i (sc_limbs (x / 2))))
                                (Znth i (half_add_limbs (Z.odd x)))).
      forward.                             (* r->d[i] *)
      forward_call (v_t, Tsh, u128_accum_u64 (u128_accum_u64 c (Znth i (sc_limbs (x / 2))))
                                (Znth i (half_add_limbs (Z.odd x))), 64).
      set (s := u128_accum_u64 (u128_accum_u64 c (Znth i (sc_limbs (x / 2))))
                  (Znth i (half_add_limbs (Z.odd x)))) in *.
      rewrite (upd_out_fresh lr i) by lia.
      Exists (lr ++ [u128_to_u64 s]) (u128_rshift s 64).
      unfold u64s.
      entailer!. }
    Intros lr c. rename H into Hinv.
    destruct (half_chain_final x lr c Hx Hinv) as (L & U & V).
    rewrite out_fresh_final.
    forward_call r.                        (* SECP521R1_SCALAR_VERIFY(r) *)
    sep_apply (u128_at_data_at_ Tsh c v_t).
    sep_apply (scalar_rep_of_limbs shr lr (sc_half x) r).
    { apply sc_half_range. }
    sep_apply (scalar_rep_refold sha x a).
    unfold sc_order_half_at.
    entailer!.
Qed.
