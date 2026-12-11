(** secp521r1_scalar_fold (src/secp521r1/scalar_9x64_impl.h) satisfies [scalar_fold_spec] of
    spec_scalar.v. The arithmetic is in scf_lemmas.v. *)
Require Import fv521.base fv521.Sc fv521.conv_base fv521.spec_int128 fv521.spec_scalar.
Require Import fv521.scf_lemmas.

Definition Gprog : funspecs := int128_specs ++ sc_helper_specs ++ scalar_specs.

(** The store r[i] = v of the first loop. *)
Lemma upd_Znth_next : forall (lr : list Z) (v : Z) (i out : Z),
  Zlength lr = i -> i < out ->
  upd_Znth i (map Vlong (map Int64.repr lr) ++ Zrepeat Vundef (out - i)) (Vlong (Int64.repr v))
  = map Vlong (map Int64.repr (lr ++ [v])) ++ Zrepeat Vundef (out - (i + 1)).
Proof.
  intros lr v i out Hlen Hi.
  pose proof (Zlength_nonneg lr).
  rewrite upd_Znth_app2 by (rewrite !Zlength_map, Zlength_Zrepeat by lia; lia).
  rewrite !Zlength_map, Hlen, Z.sub_diag.
  rewrite !map_app, <- app_assoc. f_equal.
  replace (Zrepeat Vundef (out - i)) with (Vundef :: Zrepeat Vundef (out - (i + 1))).
  - rewrite upd_Znth0. reflexivity.
  - change (Vundef :: Zrepeat Vundef (out - (i + 1)))
      with (Zrepeat Vundef 1 ++ Zrepeat Vundef (out - (i + 1))).
    rewrite Zrepeat_app by lia. f_equal. lia.
Qed.

(** The 64 bits of l from bit 521 + 64 i, as the C code computes them. *)
Lemma fold_high_repr : forall ll i, Forall is_u64 ll -> 0 <= i -> i + 9 < Zlength ll ->
  Int64.repr (Z.lor (Z.shiftr (Znth (i + 8) ll) 9) (Z.shiftl (Znth (i + 9) ll) 55))
  = Int64.repr (fold_high (limbs_val ll) i).
Proof.
  intros ll i Hu Hi Hl. rewrite <- (fold_high_eq ll i Hu Hi Hl). symmetry. apply repr64_mod.
Qed.

Lemma body_scalar_fold : semax_body Vprog Gprog f_secp521r1_scalar_fold scalar_fold_spec.
Proof.
  start_function.
  rename H into Hhigh, H0 into Hout9, H1 into Hout, H2 into Hmax, H3 into Hmax',
         H4 into Hlen, H5 into Hu, H6 into HL, H7 into Hfit.
  assert (HL0 : 0 <= limbs_val ll) by (apply lv_range; assumption).
  set (L := limbs_val ll) in *.
  unfold sc_order_c_at, u64s.
  rewrite data_at__tarray. change (default_val tulong) with Vundef.
  (* The first loop: the low 8 limbs of l, and zeros. *)
  forward_for_simple_bound out (EX i : Z,
    PROP ()
    LOCAL (lvar _t t_u128 v_t; gvars gv; temp _r r; temp _l l;
           temp _high_limbs (Vint (Int.repr high)); temp _out_limbs (Vint (Int.repr out)))
    SEP (data_at_ Tsh t_u128 v_t;
         data_at shr (tarray tulong out)
           (map Vlong (map Int64.repr (fold_copy ll i)) ++ Zrepeat Vundef (out - i)) r;
         data_at shl (tarray tulong (high + 9)) (map Vlong (map Int64.repr ll)) l;
         data_at Ers (tarray tulong 5) (map Vlong (map Int64.repr sc_order_c_limbs))
           (gv _secp521r1_scalar_order_c)))%assert.
  { rewrite fold_copy_0, Z.sub_0_r. entailer!. }
  { rename H into Hi.
    pose proof (fold_copy_Zlength ll i ltac:(lia) ltac:(lia)) as Hci.
    forward_if (temp _t'1 (u64 (if i <? 8 then Znth i ll else 0))).
    - forward. forward. entailer!.
      destruct (Z.ltb_spec i 8); [reflexivity | lia].
    - forward. entailer!.
      destruct (Z.ltb_spec i 8); [lia | reflexivity].
    - forward.
      rewrite (upd_Znth_next _ _ i out Hci ltac:(lia)).
      rewrite <- fold_copy_step by lia.
      entailer!. }
  (* r[8] = l[8] & 0x1FF *)
  rewrite Z.sub_diag. change (Zrepeat Vundef 0) with (@nil val). rewrite app_nil_r.
  pose proof (fold_copy_Zlength ll out ltac:(lia) ltac:(lia)) as Hco.
  assert (U8 : is_u64 (Znth 8 ll)) by (apply is_u64_Znth; [assumption | lia]).
  fwd. fwd.
  rewrite !upd_Znth_map. fold (fold_start ll out).
  pose proof (fold_inv_start ll out ltac:(lia) Hout9 Hu) as Hinv0. fold L in Hinv0.
  deadvars!.
  (* The second loop: one limb of l / 2^521 times c for each iteration. *)
  forward_for_simple_bound high (EX i : Z, EX lr : list Z,
    PROP (fold_inv L out i lr)
    LOCAL (lvar _t t_u128 v_t; gvars gv; temp _r r; temp _l l;
           temp _high_limbs (Vint (Int.repr high)); temp _out_limbs (Vint (Int.repr out)))
    SEP (data_at_ Tsh t_u128 v_t;
         data_at shr (tarray tulong out) (map Vlong (map Int64.repr lr)) r;
         data_at shl (tarray tulong (high + 9)) (map Vlong (map Int64.repr ll)) l;
         data_at Ers (tarray tulong 5) (map Vlong (map Int64.repr sc_order_c_limbs))
           (gv _secp521r1_scalar_order_c)))%assert.
  { Exists (fold_start ll out). entailer!. }
  { Intros. rename H into Hi, H0 into Hinv.
    assert (Ua : is_u64 (Znth (i + 8) ll)) by (apply is_u64_Znth; [assumption | lia]).
    assert (Ub : is_u64 (Znth (i + 9) ll)) by (apply is_u64_Znth; [assumption | lia]).
    pose proof (fold_high_range L i) as Uh. fold (is_u64 (fold_high L i)) in Uh.
    fwd. fwd. forward. cnorm64.
    rewrite (fold_high_repr ll i Hu ltac:(lia) ltac:(lia)). fold L.
    fwd.
    (* The first inner loop: r[i .. i + 4] += high * c *)
    forward_for_simple_bound 5 (EX j : Z, EX lr' : list Z, EX carry : Z,
      PROP (fold_mul_inv L out i j lr' carry)
      LOCAL (temp _carry (u64 carry); temp _high (u64 (fold_high L i));
             temp _i (Vint (Int.repr i)); lvar _t t_u128 v_t; gvars gv; temp _r r; temp _l l;
             temp _high_limbs (Vint (Int.repr high)); temp _out_limbs (Vint (Int.repr out)))
      SEP (data_at_ Tsh t_u128 v_t;
           data_at shr (tarray tulong out) (map Vlong (map Int64.repr lr')) r;
           data_at shl (tarray tulong (high + 9)) (map Vlong (map Int64.repr ll)) l;
           data_at Ers (tarray tulong 5) (map Vlong (map Int64.repr sc_order_c_limbs))
             (gv _secp521r1_scalar_order_c)))%assert.
    { Exists lr 0. entailer!. apply fold_mul_init. assumption. }
    { Intros. rename H into Hj, H0 into Hm.
      match goal with Hx : 0 <= ?x < 5 |- _ => rename x into j end.
      pose proof Hm as (Hlr' & Ur' & Uc & _).
      fold (is_u64 carry) in Uc.
      pose proof (sc_order_c_Znth_range j Hj) as Ucj.
      fold (is_u64 (Znth j sc_order_c_limbs)) in Ucj.
      assert (Urj : is_u64 (Znth (i + j) lr')) by (apply is_u64_Znth; [assumption | lia]).
      pose proof (fold_mul_step L out i j lr' carry Hm ltac:(lia) Hj ltac:(lia)) as Hs.
      cbv zeta in Hs.
      forward.                             (* c[j] *)
      forward_call (v_t, Tsh, fold_high L i, Znth j sc_order_c_limbs).
      forward.                             (* r[i + j] *)
      forward_call (v_t, Tsh, u128_mul (fold_high L i) (Znth j sc_order_c_limbs),
                    Znth (i + j) lr').
      forward_call (v_t, Tsh,
                    u128_accum_u64 (u128_mul (fold_high L i) (Znth j sc_order_c_limbs))
                      (Znth (i + j) lr'), carry).
      set (t := u128_accum_u64
                  (u128_accum_u64 (u128_mul (fold_high L i) (Znth j sc_order_c_limbs))
                     (Znth (i + j) lr')) carry) in *.
      forward_call (v_t, Tsh, t).
      forward.                             (* r[i + j] = ... *)
      rewrite !upd_Znth_map.
      forward_call (v_t, Tsh, t).
      forward.                             (* carry = ... *)
      Exists (upd_Znth (i + j) lr' (u128_to_u64 t)) (t / 2^64).
      sep_apply (u128_at_data_at_ Tsh t v_t).
      entailer!. }
    Intros lr1 carry1. rename H into Hm.
    (* The second inner loop: the carry through r[i + 5 .. out - 1] *)
    forward_for_simple_bound out (EX j : Z, EX lr' : list Z, EX carry : Z,
      PROP (i + 5 <= j; fold_carry_inv L out i j lr' carry)
      LOCAL (temp _carry (u64 carry); temp _high (u64 (fold_high L i));
             temp _i (Vint (Int.repr i)); lvar _t t_u128 v_t; gvars gv; temp _r r; temp _l l;
             temp _high_limbs (Vint (Int.repr high)); temp _out_limbs (Vint (Int.repr out)))
      SEP (data_at_ Tsh t_u128 v_t;
           data_at shr (tarray tulong out) (map Vlong (map Int64.repr lr')) r;
           data_at shl (tarray tulong (high + 9)) (map Vlong (map Int64.repr ll)) l;
           data_at Ers (tarray tulong 5) (map Vlong (map Int64.repr sc_order_c_limbs))
             (gv _secp521r1_scalar_order_c)))%assert.
    { forward. Exists (i + 5) lr1 carry1. entailer!.
      apply fold_carry_init; [lia | assumption]. }
    { Intros. rename H into Hj, H0 into Hj5, H1 into Hc.
      match goal with Hx : _ <= ?x < out |- _ => rename x into j end.
      pose proof Hc as (Hlr' & Ur' & Uc & _).
      fold (is_u64 carry) in Uc.
      assert (Urj : is_u64 (Znth j lr')) by (apply is_u64_Znth; [assumption | lia]).
      pose proof (fold_carry_step L out i j lr' carry Hc ltac:(lia)) as Hs.
      cbv zeta in Hs.
      forward.                             (* r[j] *)
      forward_call (v_t, Tsh, Znth j lr').
      forward_call (v_t, Tsh, Znth j lr', carry).
      set (t := u128_accum_u64 (Znth j lr') carry) in *.
      forward_call (v_t, Tsh, t).
      forward.                             (* r[j] = ... *)
      rewrite !upd_Znth_map.
      forward_call (v_t, Tsh, t).
      forward.                             (* carry = ... *)
      Exists (upd_Znth j lr' (u128_to_u64 t)) (t / 2^64).
      sep_apply (u128_at_data_at_ Tsh t v_t).
      entailer!. }
    Intros lr2 carry2. rename H0 into Hc.
    assert (Hinv' : fold_inv L out (i + 1) lr2)
      by (apply (fold_carry_final L out i lr2 carry2); try assumption; lia).
    Exists lr2. entailer!. }
  Intros lr. rename H into Hinv.
  destruct (fold_inv_final L out high lr Hinv Hhigh ltac:(lia)) as (Hlr & Ur & Hv).
  Exists lr. unfold sc_order_c_at, u64s.
  entailer!.
Qed.
