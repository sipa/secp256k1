(** secp256k1_modinv64_521_update_fg_62_var (src/modinv64_impl.h) satisfies
    [update_fg_62_var_spec] of spec_modinv_inner.v. *)
Require Import fv521.base fv521.spec_modinv_inner fv521.mi4_lemmas.

Definition Gprog : funspecs := i128s_specs.

Lemma body_update_fg_62_var :
  semax_body Vprog Gprog f_secp256k1_modinv64_521_update_fg_62_var update_fg_62_var_spec.
Proof.
  start_function.
  rename H into Hlen, H0 into Hlf, H1 into Hlg, H2 into Hfg, H3 into Hgg, H4 into Ht,
         H5 into Hdf, H6 into Hdg, H7 into Hrf, H8 into Hrg.
  destruct (trans_ok_is_i64 _ _ _ _ Ht) as (Iu & Iv & Iq & Ir).
  destruct Ht as [Huv Hqr].
  unfold trans_at, signed62_at.
  forward.                                 (* M62 *)
  rewrite M62_val.
  do 4 forward.                            (* u, v, q, r *)
  (* The first loop only has VERIFY_CHECKs. *)
  forward.
  forward_loop
    (EX i : Z, PROP (0 <= i <= len)
     LOCAL (temp _i (Vint (Int.repr i));
            temp _r (u64 r); temp _q (u64 q); temp _v (u64 v); temp _u (u64 u);
            temp _M62 (u64 4611686018427387903);
            lvar _cg t_u128 v_cg; lvar _cf t_u128 v_cf; temp _len (Vint (Int.repr len));
            temp _f f; temp _g g; temp _t t)
     SEP (data_at_ Tsh t_u128 v_cg; data_at_ Tsh t_u128 v_cf;
          data_at sh t_signed62 (map Vlong (map Int64.repr lf)) f;
          data_at sh t_signed62 (map Vlong (map Int64.repr lg)) g;
          data_at sht t_trans (u64 u, (u64 v, (u64 q, u64 r))) t))%assert
    continue:
    (EX i : Z, PROP (0 <= i < len)
     LOCAL (temp _i (Vint (Int.repr i));
            temp _r (u64 r); temp _q (u64 q); temp _v (u64 v); temp _u (u64 u);
            temp _M62 (u64 4611686018427387903);
            lvar _cg t_u128 v_cg; lvar _cf t_u128 v_cf; temp _len (Vint (Int.repr len));
            temp _f f; temp _g g; temp _t t)
     SEP (data_at_ Tsh t_u128 v_cg; data_at_ Tsh t_u128 v_cf;
          data_at sh t_signed62 (map Vlong (map Int64.repr lf)) f;
          data_at sh t_signed62 (map Vlong (map Int64.repr lg)) g;
          data_at sht t_trans (u64 u, (u64 v, (u64 q, u64 r))) t))%assert
    break:
    (PROP ()
     LOCAL (temp _r (u64 r); temp _q (u64 q); temp _v (u64 v); temp _u (u64 u);
            temp _M62 (u64 4611686018427387903);
            lvar _cg t_u128 v_cg; lvar _cf t_u128 v_cf; temp _len (Vint (Int.repr len));
            temp _f f; temp _g g; temp _t t)
     SEP (data_at_ Tsh t_u128 v_cg; data_at_ Tsh t_u128 v_cf;
          data_at sh t_signed62 (map Vlong (map Int64.repr lf)) f;
          data_at sh t_signed62 (map Vlong (map Int64.repr lg)) g;
          data_at sht t_trans (u64 u, (u64 v, (u64 q, u64 r))) t))%assert.
  { Exists 0. entailer!. }
  { Intros i. forward_if.
    - forward. Exists i. entailer!.
    - forward. entailer!. }
  { Intros i. forward. Exists (i + 1). entailer!. }
  (* Limb 0 *)
  pose proof (fg_limbs_Znth lf len 0 ltac:(lia) ltac:(lia) Hfg) as Hf0.
  pose proof (fg_limbs_Znth lg len 0 ltac:(lia) ltac:(lia) Hgg) as Hg0.
  pose proof (limb_is_i64 _ Hf0) as If0. pose proof (limb_is_i64 _ Hg0) as Ig0.
  pose proof (accum_bounds_0 u v _ _ Huv Hf0 Hg0) as Bf0.
  pose proof (accum_bounds_0 q r _ _ Hqr Hf0 Hg0) as Bg0.
  forward.                                 (* fi = f->v[0] *)
  forward.                                 (* gi = g->v[0] *)
  forward_call (v_cf, Tsh, u, Znth 0 lf).
  forward_call (v_cf, Tsh, u * Znth 0 lf, v, Znth 0 lg).
  forward_call (v_cg, Tsh, q, Znth 0 lf).
  forward_call (v_cg, Tsh, q * Znth 0 lf, r, Znth 0 lg).
  forward_call (v_cf, Tsh, u * Znth 0 lf + v * Znth 0 lg, 62).
  forward_call (v_cg, Tsh, q * Znth 0 lf + r * Znth 0 lg, 62).
  pose proof (row_inv_init u v lf lg lf len Hlen Hlf Hlg Hlf Hdf) as Hif.
  pose proof (row_inv_init q r lf lg lg len Hlen Hlf Hlg Hlg Hdg) as Hig.
  deadvars!.
  (* Limbs 1 to len - 1 *)
  forward_for_simple_bound len
    (EX i : Z, EX lf' : list Z, EX lg' : list Z, EX cf : Z, EX cg : Z,
     PROP (row_inv u v lf lg lf i lf' cf; row_inv q r lf lg lg i lg' cg)
     LOCAL (temp _r (u64 r); temp _q (u64 q); temp _v (u64 v); temp _u (u64 u);
            temp _M62 (u64 4611686018427387903);
            lvar _cg t_u128 v_cg; lvar _cf t_u128 v_cf; temp _len (Vint (Int.repr len));
            temp _f f; temp _g g)
     SEP (i128_at Tsh cg v_cg; i128_at Tsh cf v_cf;
          data_at sh t_signed62 (map Vlong (map Int64.repr lf')) f;
          data_at sh t_signed62 (map Vlong (map Int64.repr lg')) g;
          data_at sht t_trans (u64 u, (u64 v, (u64 q, u64 r))) t))%assert.
  { Exists lf lg ((u * Znth 0 lf + v * Znth 0 lg) / 2^62) ((q * Znth 0 lf + r * Znth 0 lg) / 2^62).
    entailer!. }
  { Intros. rename H into Hi, H0 into Rf, H1 into Rg.
    pose proof (row_inv_Zlength _ _ _ _ _ _ _ _ Rf) as Hlf'.
    pose proof (row_inv_Zlength _ _ _ _ _ _ _ _ Rg) as Hlg'.
    pose proof (row_inv_Znth u v lf lg lf i lf' cf i Rf Hlf ltac:(lia) ltac:(lia)) as Ef.
    pose proof (row_inv_Znth q r lf lg lg i lg' cg i Rg Hlg ltac:(lia) ltac:(lia)) as Eg.
    pose proof (fg_limbs_Znth lf len i ltac:(lia) ltac:(lia) Hfg) as Hfi.
    pose proof (fg_limbs_Znth lg len i ltac:(lia) ltac:(lia) Hgg) as Hgi.
    pose proof (limb_is_i64 _ Hfi) as Ifi. pose proof (limb_is_i64 _ Hgi) as Igi.
    pose proof (row_inv_bound u v lf lg lf len i lf' cf Hlf Hlg ltac:(lia) ltac:(lia)
                  Hfg Hgg Huv Rf) as Bcf.
    pose proof (row_inv_bound q r lf lg lg len i lg' cg Hlf Hlg ltac:(lia) ltac:(lia)
                  Hfg Hgg Hqr Rg) as Bcg.
    destruct (accum_bounds cf u v _ _ Bcf Huv Hfi Hgi) as [Bf1 Bf2].
    destruct (accum_bounds cg q r _ _ Bcg Hqr Hfi Hgi) as [Bg1 Bg2].
    forward.                               (* fi = f->v[i] *)
    forward.                               (* gi = g->v[i] *)
    rewrite Ef, Eg.
    forward_call (v_cf, Tsh, cf, u, Znth i lf).
    forward_call (v_cf, Tsh, cf + u * Znth i lf, v, Znth i lg).
    forward_call (v_cg, Tsh, cg, q, Znth i lf).
    forward_call (v_cg, Tsh, cg + q * Znth i lf, r, Znth i lg).
    forward_call (v_cf, Tsh, cf + u * Znth i lf + v * Znth i lg).
    forward.                               (* f->v[i - 1] = ... & M62 *)
    change (Z.pow_pos 2 64) with (2^64). rewrite store_M62.
    forward_call (v_cf, Tsh, cf + u * Znth i lf + v * Znth i lg, 62).
    forward_call (v_cg, Tsh, cg + q * Znth i lf + r * Znth i lg).
    forward.                               (* g->v[i - 1] = ... & M62 *)
    change (Z.pow_pos 2 64) with (2^64). rewrite store_M62.
    forward_call (v_cg, Tsh, cg + q * Znth i lf + r * Znth i lg, 62).
    Exists (upd_Znth (i - 1) lf' ((cf + u * Znth i lf + v * Znth i lg) mod 2^62))
           (upd_Znth (i - 1) lg' ((cg + q * Znth i lf + r * Znth i lg) mod 2^62))
           ((cf + u * Znth i lf + v * Znth i lg) / 2^62)
           ((cg + q * Znth i lf + r * Znth i lg) / 2^62).
    pose proof (row_inv_step u v lf lg lf i lf' cf Hlf Hlg ltac:(lia) Rf) as Rf'.
    pose proof (row_inv_step q r lf lg lg i lg' cg Hlf Hlg ltac:(lia) Rg) as Rg'.
    entailer!. }
  (* The top limb *)
  Intros lf' lg' cf cg.
  rename H into Rf, H0 into Rg.
  pose proof (row_inv_Zlength _ _ _ _ _ _ _ _ Rf) as Hlf'.
  pose proof (row_inv_Zlength _ _ _ _ _ _ _ _ Rg) as Hlg'.
  forward_call (v_cf, Tsh, cf).
  forward.                                 (* f->v[len - 1] = ... *)
  forward_call (v_cg, Tsh, cg).
  forward.                                 (* g->v[len - 1] = ... *)
  rewrite !store_i64.
  destruct (row_inv_final u v lf lg lf len lf' cf Hlen Rf Hrf) as (P1 & P2 & P3 & P4 & P5).
  destruct (row_inv_final q r lf lg lg len lg' cg Hlen Rg Hrg) as (Q1 & Q2 & Q3 & Q4 & Q5).
  Exists (upd_Znth (len - 1) lf' cf) (upd_Znth (len - 1) lg' cg).
  unfold signed62_at, trans_at, i128_at.
  entailer!.
Qed.
