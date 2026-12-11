(** secp521r1_scalar_mul_512 (src/secp521r1/scalar_9x64_impl.h) satisfies its specification,
    given those of the int128 functions that it calls. *)
Require Import fv521.base fv521.spec_int128 fv521.spec_scalar fv521.sc_lemmas.
Require Import fv521.scg_mul.

Definition Gprog : funspecs := int128_specs ++ sc_helper_specs ++ scalar_specs.

(** The array after iteration [i] of the loop that sets it to 0. *)
Lemma zero_step : forall i, 0 <= i < 18 ->
  upd_Znth i (u64s (Zrepeat 0 i) ++ Zrepeat Vundef (18 - i)) (u64 0) =
  u64s (Zrepeat 0 (i + 1)) ++ Zrepeat Vundef (18 - (i + 1)).
Proof.
  intros i Hi. unfold u64s. list_solve.
Qed.

Lemma zero_final :
  u64s (Zrepeat 0 18) ++ Zrepeat Vundef (18 - 18) = map Vlong (map Int64.repr (Zrepeat 0 18)).
Proof. reflexivity. Qed.

Lemma is_u64_Znth_limb : forall l k, Forall is_u64 l -> 0 <= k < Zlength l -> is_u64 (Znth k l).
Proof. intros l k Hl Hk. exact (Forall_u64_Znth l k Hl Hk). Qed.

Lemma body_scalar_mul_512 : semax_body Vprog Gprog f_secp521r1_scalar_mul_512 scalar_mul_512_spec.
Proof.
  start_function.
  rename H into Hla, H0 into Ula, H1 into Hlb, H2 into Ulb.
  unfold sc_at, u64s.
  (* l = 0 *)
  forward_for_simple_bound 18 (EX i : Z,
    PROP ()
    LOCAL (lvar _t t_u128 v_t; temp _l l; temp _a a; temp _b b)
    SEP (data_at_ Tsh t_u128 v_t;
         data_at shl (tarray tulong 18) (u64s (Zrepeat 0 i) ++ Zrepeat Vundef (18 - i)) l;
         data_at sha t_scalar (map Vlong (map Int64.repr la)) a;
         data_at shb t_scalar (map Vlong (map Int64.repr lb)) b))%assert.
  - entailer!.
  - forward. rewrite zero_step by lia. entailer!.
  - rewrite zero_final.
    (* The rows. *)
    forward_for_simple_bound 9 (EX i : Z, EX ll : list Z,
      PROP (rows_inv la lb i ll)
      LOCAL (lvar _t t_u128 v_t; temp _l l; temp _a a; temp _b b)
      SEP (data_at_ Tsh t_u128 v_t;
           data_at shl (tarray tulong 18) (map Vlong (map Int64.repr ll)) l;
           data_at sha t_scalar (map Vlong (map Int64.repr la)) a;
           data_at shb t_scalar (map Vlong (map Int64.repr lb)) b))%assert.
    + Exists (Zrepeat 0 18). entailer!. apply rows_inv_init.
    + Intros.
      match goal with H : 0 <= i < 9 |- _ => rename H into Hi end.
      match goal with H : rows_inv _ _ _ _ |- _ => rename H into Hrows end.
      forward.
      (* Row i. *)
      forward_for_simple_bound 9 (EX j : Z, EX ll' : list Z, EX carry : Z,
        PROP (row_inv la lb ll i j ll' carry)
        LOCAL (temp _carry (u64 carry); temp _i (Vint (Int.repr i));
               lvar _t t_u128 v_t; temp _l l; temp _a a; temp _b b)
        SEP (data_at_ Tsh t_u128 v_t;
             data_at shl (tarray tulong 18) (map Vlong (map Int64.repr ll')) l;
             data_at sha t_scalar (map Vlong (map Int64.repr la)) a;
             data_at shb t_scalar (map Vlong (map Int64.repr lb)) b))%assert.
      * Exists ll 0. entailer!. apply row_inv_init. assumption.
      * Intros.
        lazymatch goal with
        | |- semax _ (PROPx _ (LOCALx (temp _j (Vint (Int.repr ?x)) :: _) _)) _ _ =>
            rename x into j
        end.
        match goal with H : 0 <= j < 9 |- _ => rename H into Hj end.
        match goal with H : row_inv _ _ _ _ _ _ _ |- _ => rename H into Hrow end.
        destruct (row_inv_facts _ _ _ _ _ _ _ Hrow) as (Hlen' & Ull' & Hcarry).
        assert (Uai : is_u64 (Znth i la)) by (apply is_u64_Znth_limb; [assumption | lia]).
        assert (Ubj : is_u64 (Znth j lb)) by (apply is_u64_Znth_limb; [assumption | lia]).
        assert (Ux : is_u64 (Znth (i + j) ll')) by (apply is_u64_Znth_limb; [assumption | lia]).
        forward. forward.
        forward_call (v_t, Tsh, Znth i la, Znth j lb).
        forward.
        forward_call (v_t, Tsh, u128_mul (Znth i la) (Znth j lb), Znth (i + j) ll').
        forward_call (v_t, Tsh,
                      u128_accum_u64 (u128_mul (Znth i la) (Znth j lb)) (Znth (i + j) ll'),
                      carry).
        pose proof (row_inv_step la lb ll i j ll' carry Hla Ula Hlb Ulb Hi Hj Hrow) as Hrow'.
        cbv zeta in Hrow'.
        set (c := u128_accum_u64
                    (u128_accum_u64 (u128_mul (Znth i la) (Znth j lb)) (Znth (i + j) ll'))
                    carry) in *.
        forward_call (v_t, Tsh, c).
        forward.
        forward_call (v_t, Tsh, c).
        forward.
        sep_apply (u128_at_data_at_ Tsh c v_t).
        rewrite !upd_Znth_map.
        Exists (upd_Znth (i + j) ll' (u128_to_u64 c)) (c / 2^64).
        entailer!.
      * Intros ll' carry.
        match goal with H : row_inv _ _ _ _ _ _ _ |- _ => rename H into Hrow end.
        destruct (row_inv_facts _ _ _ _ _ _ _ Hrow) as (Hlen' & Ull' & Hcarry).
        pose proof (rows_inv_step la lb i ll ll' carry Hla Hlb Hi Hrows Hrow) as Hrows'.
        forward.
        rewrite !upd_Znth_map.
        Exists (upd_Znth (i + 9) ll' carry).
        entailer!.
    + Intros ll.
      match goal with H : rows_inv _ _ _ _ |- _ => rename H into Hrows end.
      destruct (rows_inv_final la lb ll Hla Hrows) as (Hlen & Ull & Hv).
      Exists ll. unfold sc_at, u64s.
      entailer!.
Qed.
