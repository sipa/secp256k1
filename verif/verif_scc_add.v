(** secp521r1_scalar_add (src/secp521r1/scalar_9x64_impl.h) satisfies [scalar_add_spec], given
    the specifications of secp521r1_scalar_check_overflow and secp521r1_scalar_reduce.

    The loop writes the limbs of a + b to r, which can be a, b or both: the limbs of r that are
    not written yet are its first contents [v0] (scc_lemmas.v), and the carry chain is that of
    scc_chain.v. The four cases of [sc_alias] differ in [v0] and in the scalars besides r. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_int128 fv521.spec_scalar
  fv521.sc_lemmas.
Require Import fv521.scc_chain fv521.scc_lemmas.

Definition Gprog : funspecs := int128_specs ++ sc_helper_specs ++ scalar_specs.

(** The loop. [frame] is the memory of the scalars besides r. *)
Ltac add_loop xa xb shr r a b v_t gv v0 frame :=
  forward_for_simple_bound 9
    (EX i : Z, EX lres : list Z, EX t : Z,
     PROP (chain_inv 0 (sc_limbs xa) (sc_limbs xb) i lres t)
     LOCAL (lvar _t t_u128 v_t; temp _r r; temp _a a; temp _b b; gvars gv)
     (SEPx (u128_at Tsh t v_t :: data_at shr t_scalar (u64s lres ++ sublist i 9 v0) r
            :: sc_order_at gv :: frame)))%assert.

(** The invariant holds before the loop. *)
Ltac add_init := Exists (@nil Z) 0; entailer!; apply chain_inv_init; lia.

(** Reads limb [i] of a or b, from its own memory or from that of r. *)
Ltac load_limb :=
  forward;
  rewrite ?Znth_partial, ?Znth_u64s
    by first [assumption | apply sc_limbs_Zlength | rewrite sc_limbs_Zlength; lia];
  lazymatch goal with |- semax _ _ _ _ => idtac | |- _ => entailer! end.

(** The body of the loop. *)
Ltac add_step :=
  Intros;
  lazymatch goal with
  | Hc : chain_inv _ ?la ?lb ?i ?lres ?t |- _ =>
      pose proof (chain_inv_Zlength _ _ _ _ _ _ Hc);
      assert (is_u64 (Znth i la))
        by (apply sublist.Forall_Znth; [rewrite sc_limbs_Zlength; lia | apply sc_limbs_is_u64]);
      assert (is_u64 (Znth i lb))
        by (apply sublist.Forall_Znth; [rewrite sc_limbs_Zlength; lia | apply sc_limbs_is_u64]);
      load_limb; call128;                    (* t += a->d[i] *)
      load_limb; call128;                    (* t += b->d[i] *)
      call128; forward;                      (* r->d[i] = (uint64_t)t *)
      call128;                               (* t >>= 64 *)
      rewrite upd_Znth_partial
        by first [assumption | reflexivity | rewrite u64s_Zlength; apply sc_limbs_Zlength];
      Exists (lres ++ [u128_to_u64 (u128_accum_u64 (u128_accum_u64 t (Znth i la)) (Znth i lb))])
             (u128_rshift (u128_accum_u64 (u128_accum_u64 t (Znth i la)) (Znth i lb)) 64);
      entailer!;
      apply chain_inv_step;
      first [assumption | rewrite sc_limbs_Zlength; lia | apply sc_limbs_range]
  end.

(** After the loop: r is a + b, from which the two calls subtract n if it is n or more. *)
Ltac add_tail shr r gv v_t :=
  let lres := fresh "lres" in
  let t := fresh "t" in
  Intros lres t;
  rewrite partial_final;
  lazymatch goal with
  | Hc : chain_inv 0 (sc_limbs ?xa) (sc_limbs ?xb) 9 lres t |- _ =>
      let Hlen := fresh "Hlen" in
      let Ures := fresh "Ures" in
      let Hval := fresh "Hval" in
      destruct (add_final xa xb lres t ltac:(assumption) ltac:(assumption) Hc)
        as (Hlen & Ures & Hval & _);
      rewrite !sc_at_fold;
      forward_call (r, shr, lres, gv);       (* check_overflow *)
      forward_call (r, shr, lres, n521 <=? limbs_val lres, gv);  (* reduce *)
      rewrite Hval, add_mod_n by assumption;
      forward_call (r);                      (* verify *)
      forward;
      unfold sc_result, scalar_rep;
      sep_apply (u128_at_data_at_ Tsh t v_t);
      pose proof (Z.mod_pos_bound (xa + xb) n521 n521_pos);
      entailer!
  end.

Lemma body_scalar_add : semax_body Vprog Gprog f_secp521r1_scalar_add scalar_add_spec.
Proof.
  start_function.
  rename H into Hal.
  forward_call (a).                          (* verify *)
  forward_call (b).
  forward_call (v_t, Tsh, 0).
  { solve_u64. }
  destruct al; unfold sc_args, sc_alias_ok in *.
  - (* r is another scalar than a and b *)
    unfold scalar_rep, sc_at. Intros.
    rewrite sc_uninit_Vundef, (partial_init (Zrepeat Vundef 9)) by reflexivity.
    add_loop xa xb shr r a b v_t gv (Zrepeat Vundef 9)
             [data_at sha t_scalar (u64s (sc_limbs xa)) a;
              data_at shb t_scalar (u64s (sc_limbs xb)) b].
    { add_init. }
    { add_step. }
    add_tail shr r gv v_t.
  - (* r = a *)
    subst a. unfold scalar_rep, sc_at. Intros.
    rewrite (partial_init (u64s (sc_limbs xa))) by (rewrite u64s_Zlength; apply sc_limbs_Zlength).
    add_loop xa xb shr r r b v_t gv (u64s (sc_limbs xa))
             [data_at shb t_scalar (u64s (sc_limbs xb)) b].
    { add_init. }
    { add_step. }
    add_tail shr r gv v_t.
  - (* r = b *)
    subst b. unfold scalar_rep, sc_at. Intros.
    rewrite (partial_init (u64s (sc_limbs xb))) by (rewrite u64s_Zlength; apply sc_limbs_Zlength).
    add_loop xa xb shr r a r v_t gv (u64s (sc_limbs xb))
             [data_at sha t_scalar (u64s (sc_limbs xa)) a].
    { add_init. }
    { add_step. }
    add_tail shr r gv v_t.
  - (* r = a = b *)
    destruct Hal as (-> & -> & ->). unfold scalar_rep, sc_at. Intros.
    rewrite (partial_init (u64s (sc_limbs xa))) by (rewrite u64s_Zlength; apply sc_limbs_Zlength).
    add_loop xa xa shr r r r v_t gv (u64s (sc_limbs xa)) (@nil mpred).
    { add_init. }
    { add_step. }
    add_tail shr r gv v_t.
Qed.
