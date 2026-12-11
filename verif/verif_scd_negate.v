(** secp521r1_scalar_negate (src/secp521r1/scalar_9x64_impl.h) satisfies its specification. The
    arithmetic of the loop is in scd_chain.v. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_int128 fv521.spec_scalar.
Require Import fv521.sc_lemmas fv521.scd_chain fv521.scd_vst.

Definition Gprog : funspecs := int128_specs ++ sc_helper_specs ++ scalar_specs.

(** nonzero = 0xFFFFFFFFFFFFFFFF * (secp521r1_scalar_is_zero(a) == 0) *)
Lemma neg_mask_val : forall x,
  Int64.mul (Int64.repr (-1))
    (Int64.repr (Int.signed (Int.repr (Z.b2z (Int.eq (Int.repr (if x =? 0 then 1 else 0))
                                                     (Int.repr 0)))))) =
  Int64.repr (neg_mask x).
Proof. intro. unfold neg_mask. destruct (x =? 0); apply Int64.same_if_eq; reflexivity. Qed.

Lemma body_scalar_negate : semax_body Vprog Gprog f_secp521r1_scalar_negate scalar_negate_spec.
Proof.
  start_function.
  pose proof (sc_limbs_Zlength x) as Hla.
  destruct alias.
  - (* r is a *)
    rewrite (H eq_refl) in *. clear H.
    forward_call (r, shr, x).              (* secp521r1_scalar_is_zero(a) *)
    forward. rewrite neg_mask_val.         (* nonzero *)
    forward_call r.                        (* SECP521R1_SCALAR_VERIFY(a) *)
    forward_call (v_t, Tsh, 1); [solve_u64|].
    unfold scalar_rep, sc_at, sc_order_at. Intros. rename H into Hx.
    deadvars!.
    forward_for_simple_bound 9
      (EX i : Z, EX lr : list Z, EX c : Z,
       PROP (chain_inv 1 (map lnot64 (sc_limbs x)) sc_order_limbs i lr c)
       LOCAL (temp _nonzero (u64 (neg_mask x)); lvar _t t_u128 v_t; gvars gv;
              temp _r r; temp _a r)
       SEP (u128_at Tsh c v_t;
            data_at shr t_scalar
              (u64s (map (fun v => Z.land v (neg_mask x)) lr ++ sublist i 9 (sc_limbs x))) r;
            data_at Ers (tarray tulong 9) (u64s sc_order_limbs)
              (gv _secp521r1_scalar_order)))%assert.
    { Exists (@nil Z) 1. entailer!. apply chain_inv_init. lia. }
    { Intros. rename H into Hi, H0 into Hinv.
      pose proof (chain_inv_Zlength _ _ _ _ _ _ Hinv) as Hlen.
      pose proof (chain_inv_carry_u64 _ _ _ _ _ _ Hinv) as Hc.
      destruct (neg_summand_a x i Hi) as (Ea & Ua & Una).
      pose proof (is_u64_order_limb i Hi) as Un.
      pose proof (chain_inv_step _ _ _ _ _ _ Hinv) as Hstep.
      rewrite Zlength_map, Ea, Hla, sc_order_limbs_Zlength in Hstep.
      specialize (Hstep ltac:(lia) ltac:(lia) Una Un).
      set (la := sc_limbs x) in *.
      set (lo := map (fun v => Z.land v (neg_mask x)) lr).
      assert (Hlo : Zlength lo = i) by (unfold lo; rewrite Zlength_map; exact Hlen).
      unfold u64s.
      forward.                             (* a->d[i] *)
      rewrite (Znth_out_alias lo la i i) by lia.
      forward_call (v_t, Tsh, c, lnot64 (Znth i la)).
      { entailer!. simpl. rewrite not64_lnot. reflexivity. }
      forward.                             (* secp521r1_scalar_order[i] *)
      forward_call (v_t, Tsh, u128_accum_u64 c (lnot64 (Znth i la)), Znth i sc_order_limbs).
      forward_call (v_t, Tsh, u128_accum_u64 (u128_accum_u64 c (lnot64 (Znth i la)))
                                (Znth i sc_order_limbs)).
      forward.                             (* r->d[i] = ... & nonzero *)
      forward_call (v_t, Tsh, u128_accum_u64 (u128_accum_u64 c (lnot64 (Znth i la)))
                                (Znth i sc_order_limbs), 64).
      set (s := u128_accum_u64 (u128_accum_u64 c (lnot64 (Znth i la))) (Znth i sc_order_limbs))
        in *.
      rewrite and64_u64, (upd_out_alias lo la i) by lia.
      Exists (lr ++ [u128_to_u64 s]) (u128_rshift s 64).
      rewrite map_app. cbn [map]. fold lo. unfold u64s.
      entailer!. }
    Intros lr c. rename H into Hinv.
    destruct (neg_chain_final x lr c Hx Hinv) as (L & U & V).
    rewrite out_alias_final.
    forward_call r.                        (* SECP521R1_SCALAR_VERIFY(r) *)
    sep_apply (u128_at_data_at_ Tsh c v_t).
    sep_apply (scalar_rep_of_limbs shr (map (fun v => Z.land v (neg_mask x)) lr)
                 ((- x) mod n521) r).
    { apply Z.mod_pos_bound, n521_pos. }
    unfold sc_order_at.
    entailer!.
  - (* r is not a *)
    clear H.
    forward_call (a, sha, x).              (* secp521r1_scalar_is_zero(a) *)
    forward. rewrite neg_mask_val.         (* nonzero *)
    forward_call a.                        (* SECP521R1_SCALAR_VERIFY(a) *)
    forward_call (v_t, Tsh, 1); [solve_u64|].
    unfold scalar_rep, sc_at, sc_order_at. Intros. rename H into Hx.
    rewrite sc_uninit_eq.
    deadvars!.
    forward_for_simple_bound 9
      (EX i : Z, EX lr : list Z, EX c : Z,
       PROP (chain_inv 1 (map lnot64 (sc_limbs x)) sc_order_limbs i lr c)
       LOCAL (temp _nonzero (u64 (neg_mask x)); lvar _t t_u128 v_t; gvars gv;
              temp _r r; temp _a a)
       SEP (u128_at Tsh c v_t;
            data_at shr t_scalar
              (u64s (map (fun v => Z.land v (neg_mask x)) lr) ++ Zrepeat Vundef (9 - i)) r;
            data_at sha t_scalar (u64s (sc_limbs x)) a;
            data_at Ers (tarray tulong 9) (u64s sc_order_limbs)
              (gv _secp521r1_scalar_order)))%assert.
    { Exists (@nil Z) 1. entailer!. apply chain_inv_init. lia. }
    { Intros. rename H into Hi, H0 into Hinv.
      pose proof (chain_inv_Zlength _ _ _ _ _ _ Hinv) as Hlen.
      pose proof (chain_inv_carry_u64 _ _ _ _ _ _ Hinv) as Hc.
      destruct (neg_summand_a x i Hi) as (Ea & Ua & Una).
      pose proof (is_u64_order_limb i Hi) as Un.
      pose proof (chain_inv_step _ _ _ _ _ _ Hinv) as Hstep.
      rewrite Zlength_map, Ea, Hla, sc_order_limbs_Zlength in Hstep.
      specialize (Hstep ltac:(lia) ltac:(lia) Una Un).
      set (la := sc_limbs x) in *.
      set (lo := map (fun v => Z.land v (neg_mask x)) lr).
      assert (Hlo : Zlength lo = i) by (unfold lo; rewrite Zlength_map; exact Hlen).
      unfold u64s.
      forward.                             (* a->d[i] *)
      forward_call (v_t, Tsh, c, lnot64 (Znth i la)).
      { entailer!. simpl. rewrite not64_lnot. reflexivity. }
      forward.                             (* secp521r1_scalar_order[i] *)
      forward_call (v_t, Tsh, u128_accum_u64 c (lnot64 (Znth i la)), Znth i sc_order_limbs).
      forward_call (v_t, Tsh, u128_accum_u64 (u128_accum_u64 c (lnot64 (Znth i la)))
                                (Znth i sc_order_limbs)).
      forward.                             (* r->d[i] = ... & nonzero *)
      forward_call (v_t, Tsh, u128_accum_u64 (u128_accum_u64 c (lnot64 (Znth i la)))
                                (Znth i sc_order_limbs), 64).
      set (s := u128_accum_u64 (u128_accum_u64 c (lnot64 (Znth i la))) (Znth i sc_order_limbs))
        in *.
      rewrite and64_u64, (upd_out_fresh lo i) by lia.
      Exists (lr ++ [u128_to_u64 s]) (u128_rshift s 64).
      rewrite map_app. cbn [map]. fold lo. unfold u64s.
      entailer!. }
    Intros lr c. rename H into Hinv.
    destruct (neg_chain_final x lr c Hx Hinv) as (L & U & V).
    rewrite out_fresh_final.
    forward_call r.                        (* SECP521R1_SCALAR_VERIFY(r) *)
    sep_apply (u128_at_data_at_ Tsh c v_t).
    sep_apply (scalar_rep_of_limbs shr (map (fun v => Z.land v (neg_mask x)) lr)
                 ((- x) mod n521) r).
    { apply Z.mod_pos_bound, n521_pos. }
    sep_apply (scalar_rep_refold sha x a).
    unfold sc_order_at.
    entailer!.
Qed.
