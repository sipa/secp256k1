(** secp256k1_modinv64_521_var (src/modinv64_impl.h) satisfies its specification, given those of
    the functions that it calls. Nothing is assumed about the number of iterations of its loop.

    The invariant of the loop is [mi7_inv] of mi7_lemmas.v for the values of eta, f, g, d, e,
    with f and g the first [len] limbs, both in [-2^(62 len), 2^(62 len)). *)
Require Import fv521.base fv521.spec_modinv_inner fv521.mi7_lemmas fv521.mi7_glue.

(* The tactics of Verifiable C must not unfold the 62 divsteps. *)
#[local] Opaque edivsteps.

Definition Gprog : funspecs :=
  [signed62_copy_spec; divsteps_62_var_spec; update_de_62_spec; update_fg_62_var_spec;
   normalize_62_spec].

Lemma body_modinv64_521_var :
  semax_body Vprog Gprog f_secp256k1_modinv64_521_var modinv64_521_var_spec.
Proof.
  start_function.
  destruct H as (Hlen & Hv & HM & Hodd & HX & Hcop).
  (* d = 0, e = 1, len = 9, eta = -1 *)
  do 18 forward.
  forward. forward.
  match goal with |- context [data_at Tsh (Tstruct _secp256k1_modinv64_521_signed62 noattr) ?l v_d] =>
    replace l with (map Vlong (map Int64.repr [0;0;0;0;0;0;0;0;0])) by reflexivity end.
  match goal with |- context [data_at Tsh (Tstruct _secp256k1_modinv64_521_signed62 noattr) ?l v_e] =>
    replace l with (map Vlong (map Int64.repr [1;0;0;0;0;0;0;0;0])) by reflexivity end.
  change (Int.signed (Int.neg (Int.repr 1))) with (-1).
  fold t_signed62 t_trans.
  fold (signed62_at Tsh [0;0;0;0;0;0;0;0;0] v_d) (signed62_at Tsh [1;0;0;0;0;0;0;0;0] v_e).
  (* f = modulus, g = x *)
  unfold modinfo_at. Intros lm minv.
  rename H into Hlm, H0 into Hlmr, H1 into HlmM, H2 into Hminv, H3 into Hminv1.
  assert_PROP (field_compatible t_modinfo [StructField _modulus] modinfo) as FCm by entailer!.
  rewrite mi7_modinfo_split. Intros.
  fold (signed62_at shm lm (field_address t_modinfo [StructField _modulus] modinfo)).
  forward_call (v_f, field_address t_modinfo [StructField _modulus] modinfo, Tsh, shm, lm).
  { entailer!. simpl. rewrite field_address_offset by assumption. reflexivity. }
  sep_apply (mi7_modinfo_fold shm M lm minv modinfo).
  forward_call (v_g, x, Tsh, shx, v).
  set (X := signed62_val v) in *.
  pose proof (mi7_init_facts M X lm v HM Hodd HX Hlm Hlen Hlmr Hv HlmM eq_refl)
    as (I1 & I2 & I3 & I4 & I5 & I6 & I7 & I8 & I9).
  clear HlmM Hminv Hminv1 FCm Hlmr.
  forward_loop
  (EX len : Z, EX eta : Z, EX ld : list Z, EX le : list Z, EX lf : list Z, EX lg : list Z,
   PROP (1 <= len <= 9; Zlength lf = 9; Zlength lg = 9;
         fg_limbs_ok (sublist 0 len lf); fg_limbs_ok (sublist 0 len lg);
         de_limbs_ok ld; de_limbs_ok le;
         (- 2 * M < s62_val ld < M)%Z; (- 2 * M < s62_val le < M)%Z;
         - 2^(62 * len) <= s62_val (sublist 0 len lf) < 2^(62 * len);
         - 2^(62 * len) <= s62_val (sublist 0 len lg) < 2^(62 * len);
         mi7_inv M X eta (s62_val (sublist 0 len lf)) (s62_val (sublist 0 len lg))
                 (s62_val ld) (s62_val le);
         -521 <= eta <= 520)
   LOCAL (temp _eta (u64 eta); temp _len (Vint (Int.repr len));
          lvar _t t_trans v_t; lvar _g t_signed62 v_g; lvar _f t_signed62 v_f;
          lvar _e t_signed62 v_e; lvar _d t_signed62 v_d; temp _x x; temp _modinfo modinfo;
          gvars gv)
   SEP (data_at_ Tsh t_trans v_t; signed62_at Tsh lg v_g; signed62_at Tsh lf v_f;
        signed62_at Tsh le v_e; signed62_at Tsh ld v_d; signed62_at shx v x;
        modinfo_at shm M modinfo; ctz64_table_at gv))%assert
  break:
  (EX len : Z, EX eta : Z, EX ld : list Z, EX le : list Z, EX lf : list Z, EX lg : list Z,
   PROP (1 <= len <= 9; Zlength lf = 9;
         de_limbs_ok ld; (- 2 * M < s62_val ld < M)%Z;
         Forall (fun a => 0 <= a < 2^62) (sublist 0 (len - 1) lf);
         fg_limbs_ok (sublist 0 len lf);
         mi7_inv M X eta (s62_val (sublist 0 len lf)) 0 (s62_val ld) (s62_val le))
   LOCAL (temp _len (Vint (Int.repr len));
          lvar _t t_trans v_t; lvar _g t_signed62 v_g; lvar _f t_signed62 v_f;
          lvar _e t_signed62 v_e; lvar _d t_signed62 v_d; temp _x x; temp _modinfo modinfo;
          gvars gv)
   SEP (data_at_ Tsh t_trans v_t; signed62_at Tsh lg v_g; signed62_at Tsh lf v_f;
        signed62_at Tsh le v_e; signed62_at Tsh ld v_d; signed62_at shx v x;
        modinfo_at shm M modinfo; ctz64_table_at gv))%assert.
  - Exists 9 (-1) [0;0;0;0;0;0;0;0;0] [1;0;0;0;0;0;0;0;0] lm v.
    entailer!.
  - (* the body of the loop *)
    Intros len eta ld le lf lg.
    rename H into Hlenr, H0 into Hlf, H1 into Hlg, H2 into Hlfr, H3 into Hlgr, H4 into Hld,
           H5 into Hle, H6 into HD, H7 into HE, H8 into HFr, H9 into HGr, H10 into Hinv,
           H11 into Heta.
    (* 62 divsteps, the update of d and e, the update of f and g *)
    unfold signed62_at at 1 2.
    forward.
    forward.
    set (F := s62_val (sublist 0 len lf)) in *.
    set (G := s62_val (sublist 0 len lg)) in *.
    forward_call (eta, Znth 0 lf, Znth 0 lg, F, G, v_t, Tsh, gv).
    { split3; [eapply mi7_inv_odd; eassumption | apply mi7_fg_mod; assumption
              | apply mi7_fg_mod; assumption]. }
    Intros vret. destruct vret as [[[u v0] q] r]; cbn [fst snd] in *.
    rename H into Ht, H0 into HF1, H1 into HG1.
    remember (dst_e (edivsteps 62 (eta, F, G))) as eta' eqn:Eeta'.
    forward.
    forward_call (v_d, v_e, v_t, modinfo, Tsh, Tsh, shm, ld, le, u, v0, q, r, M).
    Intros vret. destruct vret as [ld' le']; cbn [fst snd] in *.
    rename H into Hld', H0 into Hle', H1 into HD', H2 into HE', H3 into HDc, H4 into HEc.
    fold (signed62_at Tsh lf v_f) (signed62_at Tsh lg v_g).
    pose proof (mi7_fg_pre _ eta F G u v0 q r HFr HGr HF1 HG1) as (Hdv1 & Hdv2 & Hrg1 & Hrg2).
    forward_call (len, v_f, v_g, v_t, Tsh, Tsh, lf, lg, u, v0, q, r).
    Intros vret. destruct vret as [lf' lg']; cbn [fst snd] in *.
    rename H into Hlf', H0 into Hlg', H1 into Hlfr', H2 into Hlgr', H3 into Hlfl', H4 into Hlgl',
           H5 into HF2, H6 into HG2, H7 into Hlft, H8 into Hlgt.
    pose proof (mi7_loop_step M X _ eta F G _ _ u v0 q r eta' _ _ _ _ HM Hodd Hinv HFr HGr
                  (proj1 Ht) HF1 HG1 Eeta' HF2 HG2 HDc HEc) as (Hinv' & HFr' & HGr').
    clear Hdv1 Hdv2 Hrg1 Hrg2 HF1 HG1 HF2 HG2 HDc HEc Eeta' Hinv HFr HGr Hlft Hlgt Heta
          Hlfr Hlgr Hld Hle HD HE Hlf Hlg.
    (* is g = 0? *)
    unfold signed62_at at 1 2.
    forward.
    clearbody F G.
    set (F' := s62_val (sublist 0 len lf')) in *.
    set (G' := s62_val (sublist 0 len lg')) in *.
    pose proof (mi7_fg_limb len lg' 0 Hlg' Hlenr Hlgr' ltac:(lia)) as Hg0.
    forward_if (PROP (G' <> 0)
     LOCAL (temp _eta (u64 eta'); temp _len (Vint (Int.repr len));
     lvar _t t_trans v_t; lvar _g t_signed62 v_g; lvar _f t_signed62 v_f;
     lvar _e t_signed62 v_e; lvar _d t_signed62 v_d; temp _x x; temp _modinfo modinfo;
          gvars gv)
     SEP (data_at Tsh t_signed62 (map Vlong (map Int64.repr lf')) v_f;
     data_at Tsh t_signed62 (map Vlong (map Int64.repr lg')) v_g;
     trans_at Tsh u v0 q r v_t; signed62_at Tsh ld' v_d; signed62_at Tsh le' v_e;
     modinfo_at shm M modinfo; signed62_at shx v x; ctz64_table_at gv)).
    + apply mi7_repr_zero in H; [|lia]. rename H into Hg00.
      forward.
      forward_for_simple_bound len (EX j : Z,
       PROP ()
       LOCAL (temp _cond (Vlong (mi7_orl (sublist 1 j lg')));
              temp _eta (u64 eta'); temp _len (Vint (Int.repr len));
     lvar _t t_trans v_t; lvar _g t_signed62 v_g; lvar _f t_signed62 v_f;
     lvar _e t_signed62 v_e; lvar _d t_signed62 v_d; temp _x x; temp _modinfo modinfo;
          gvars gv)
     SEP (data_at Tsh t_signed62 (map Vlong (map Int64.repr lf')) v_f;
     data_at Tsh t_signed62 (map Vlong (map Int64.repr lg')) v_g;
     trans_at Tsh u v0 q r v_t; signed62_at Tsh ld' v_d; signed62_at Tsh le' v_e;
     modinfo_at shm M modinfo; signed62_at shx v x; ctz64_table_at gv))%assert.
      * entailer!. rewrite sublist_nil. reflexivity.
      * forward. forward. entailer!.
        rewrite (sublist_split 1 i (i + 1)), (sublist_one i (i + 1)), mi7_orl_snoc by lia.
        reflexivity.
      * forward_if.
        -- forward.
           Exists len eta' ld' le' lf' lg'.
           assert (G' = 0) as HG0 by (apply mi7_g_zero; assumption).
           rewrite HG0 in Hinv'.
           unfold signed62_at, trans_at.
           entailer!.
        -- forward.
           assert (G' <> 0) by (apply mi7_g_nonzero; auto).
           entailer!.
    + forward.
      assert (G' <> 0).
      { apply mi7_g_nonzero; auto. left. intro E0. apply H. rewrite E0. reflexivity. }
      entailer!.
    + (* g <> 0: drop the top limbs if they are only a sign extension *)
      Intros. rename H into HG0.
      pose proof (mi7_fg_limb len lf' (len - 1) Hlf' Hlenr Hlfr' ltac:(lia)) as Hfn.
      pose proof (mi7_fg_limb len lg' (len - 1) Hlg' Hlenr Hlgr' ltac:(lia)) as Hgn.
      pose proof (mi7_inv_eta M X eta' F' G' _ _ (proj2 HM) Hinv' HG0) as Heta'.
      forward. forward. forward. forward. forward.
      forward_if.
      * change (Int.signed (Int.repr 2)) with 2 in H.
        change (Int.unsigned (Int.repr 63)) with 63 in H.
        apply (mi7_cond_zero len (Znth (len - 1) lf') (Znth (len - 1) lg') Hlenr) in H;
          [|lia|lia].
        destruct H as (Hlen2 & Hfn01 & Hgn01).
        pose proof (mi7_sublist_Forall_Znth _ (len - 1) lf' (len - 2) Hlfl' ltac:(lia)
                      ltac:(lia)) as Hf2.
        pose proof (mi7_sublist_Forall_Znth _ (len - 1) lg' (len - 2) Hlgl' ltac:(lia)
                      ltac:(lia)) as Hg2.
        cbv beta in Hf2, Hg2.
        pose proof (mi7_fg_reduce len lf' Hlf' Hlenr Hlfl' _ Hlen2 eq_refl Hfn01) as Rf.
        pose proof (mi7_fg_reduce len lg' Hlg' Hlenr Hlgl' _ Hlen2 eq_refl Hgn01) as Rg.
        cbv zeta in Rf, Rg.
        destruct Rf as (Rf1 & Rf2 & Rf3 & Rf4). destruct Rg as (Rg1 & Rg2 & Rg3 & Rg4).
        rewrite Rf3 in Rf4. rewrite Rg3 in Rg4.
        forward. forward. forward. forward. forward.
        change (Int.unsigned (Int.repr 62)) with 62.
        rewrite (mi7_or_shl _ _ Hf2 Hfn01), (mi7_or_shl _ _ Hg2 Hgn01).
        rewrite !upd_Znth_map.
        Exists (len - 1) eta' ld' le'
               (upd_Znth (len - 2) lf' (Znth (len - 2) lf' + 2 ^ 62 * Znth (len - 1) lf'))
               (upd_Znth (len - 2) lg' (Znth (len - 2) lg' + 2 ^ 62 * Znth (len - 1) lg')).
        rewrite Rf3, Rg3.
        unfold signed62_at, trans_at.
        entailer!.
      * forward.
        Exists len eta' ld' le' lf' lg'.
        unfold signed62_at, trans_at.
        entailer!.
  - (* after the loop: g = 0 *)
    Intros len eta ld le lf lg.
    rename H into Hlenr, H0 into Hlf, H1 into Hld, H2 into HD, H3 into Hlfl, H4 into Hlfr,
           H5 into Hinv.
    pose proof (mi7_fg_limb len lf (len - 1) Hlf Hlenr Hlfr ltac:(lia)) as Hsign.
    unfold signed62_at at 2.
    forward.
    forward_call (v_d, modinfo, Tsh, shm, ld, Znth (len - 1) lf, M).
    { unfold is_i64. lia. }
    Intros lr.
    rename H into Hlr, H0 into Hlrr, H1 into Hlrv.
    sep_apply (mi7_signed62_at_data_at_ shx v x).
    forward_call (x, v_d, shx, Tsh, lr).
    Exists lr.
    assert (modinv64_521_post v lr M) as Hpost.
    { apply (mi7_post M v len eta lf (s62_val ld) (s62_val le) lr); try assumption; lia. }
    unfold signed62_at.
    entailer!.
Qed.
