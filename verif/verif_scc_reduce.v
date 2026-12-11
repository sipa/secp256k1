(** secp521r1_scalar_reduce (src/secp521r1/scalar_9x64_impl.h) satisfies [scalar_reduce_spec].

    The loop adds [~(n_i & mask)] and the carry, which is 1 at the start, to the limbs of r, and
    overwrites them one by one: the limbs that are not written yet are the first ones
    (scc_lemmas.v), and the carry chain is that of scc_chain.v with [reduce_addend overflow] as
    the second number. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_int128 fv521.spec_scalar
  fv521.sc_lemmas.
Require Import fv521.scc_chain fv521.scc_lemmas.

Definition Gprog : funspecs := int128_specs ++ sc_helper_specs ++ scalar_specs.

Lemma body_scalar_reduce : semax_body Vprog Gprog f_secp521r1_scalar_reduce scalar_reduce_spec.
Proof.
  start_function.
  rename H into Hlen, H0 into Hl, H1 into Hov.
  unfold sc_at, sc_order_at.
  forward.                                   (* mask = -(uint64_t)overflow *)
  forward_call (v_t, Tsh, 1).
  { solve_u64. }
  rewrite (partial_init (u64s l)) by (rewrite u64s_Zlength; assumption).
  forward_for_simple_bound 9
    (EX i : Z, EX lres : list Z, EX t : Z,
     PROP (chain_inv 1 l (reduce_addend overflow) i lres t)
     LOCAL (temp _mask (Vlong (Int64.neg (Int64.repr
                          (Int.unsigned (Int.repr (if overflow then 1 else 0))))));
            lvar _t t_u128 v_t; temp _r r; temp _overflow (bool_int overflow); gvars gv)
     SEP (u128_at Tsh t v_t;
          data_at sh t_scalar (u64s lres ++ sublist i 9 (u64s l)) r;
          data_at Ers (tarray tulong 9) (u64s sc_order_limbs) (gv _secp521r1_scalar_order)))%assert.
  { Exists (@nil Z) 1. entailer!. apply chain_inv_init. lia. }
  { Intros. rename H into Hi, H0 into Hc.
    pose proof (chain_inv_Zlength _ _ _ _ _ _ Hc) as Hlr.
    assert (Uli : is_u64 (Znth i l)) by (apply sublist.Forall_Znth; [lia | assumption]).
    assert (Umi : is_u64 (Znth i (reduce_addend overflow))).
    { apply sublist.Forall_Znth; [rewrite reduce_addend_Zlength; lia | apply reduce_addend_is_u64]. }
    forward.                                 (* r->d[i] *)
    { rewrite Znth_partial by assumption. entailer!. }
    rewrite Znth_partial by assumption.
    forward_call (v_t, Tsh, t, Znth i l).
    forward.                                 (* secp521r1_scalar_order[i] *)
    { rewrite Znth_order by assumption. entailer!. }
    rewrite Znth_order by assumption.
    forward_call (v_t, Tsh, u128_accum_u64 t (Znth i l), Znth i (reduce_addend overflow)).
    { (* the argument ~(secp521r1_scalar_order[i] & mask) *)
      apply prop_right. simpl. rewrite <- reduce_addend_u64 by assumption. reflexivity. }
    forward_call (v_t, Tsh,
                  u128_accum_u64 (u128_accum_u64 t (Znth i l)) (Znth i (reduce_addend overflow))).
    forward.                                 (* r->d[i] = ... *)
    forward_call (v_t, Tsh,
                  u128_accum_u64 (u128_accum_u64 t (Znth i l)) (Znth i (reduce_addend overflow)),
                  64).
    rewrite upd_Znth_partial by (rewrite ?u64s_Zlength; assumption).
    Exists (lres ++ [u128_to_u64 (u128_accum_u64 (u128_accum_u64 t (Znth i l))
                                    (Znth i (reduce_addend overflow)))])
           (u128_rshift (u128_accum_u64 (u128_accum_u64 t (Znth i l))
                           (Znth i (reduce_addend overflow))) 64).
    entailer!.
    apply chain_inv_step; try assumption; try lia.
    - rewrite reduce_addend_Zlength; lia.
    - apply reduce_addend_range. }
  Intros lres t. rename H into Hc.
  rewrite partial_final.
  (* The limbs are those of l - n, or of l. *)
  pose proof (reduce_final l overflow lres t Hlen Hl Hov Hc) as Er.
  forward_call (r).                          (* verify *)
  forward.
  unfold sc_at, sc_order_at.
  sep_apply (u128_at_data_at_ Tsh t v_t).
  entailer!.
Qed.
