(** secp256k1_modinv64_521_update_de_62 (src/modinv64_impl.h) satisfies its specification, given
    those of the signed 128-bit functions that it calls. *)
Require Import fv521.base fv521.spec_modinv_inner fv521.mi5_lemmas fv521.mi5_inv.

Definition Gprog : funspecs := i128s_specs.

Lemma body_update_de_62 :
  semax_body Vprog Gprog f_secp256k1_modinv64_521_update_de_62 update_de_62_spec.
Proof.
  start_function.
  rename H into Hld, H0 into Hle, H1 into Ht, H2 into HM, H3 into HD, H4 into HE.
  unfold modinfo_at. Intros lm minv.
  rename H into Hlm, H0 into Hlmr, H1 into HlmM, H2 into Hminv, H3 into Hinv.
  unfold signed62_at, trans_at.
  forward. rewrite i64_M62.
  do 4 forward.
  (* The first loop only has VERIFY_CHECKs. *)
  forward.
  forward_loop
    (EX i : Z, PROP (0 <= i <= 8)
     LOCAL (temp _i (Vint (Int.repr i));
            temp _M62 (u64 4611686018427387903); temp _u (u64 u); temp _v (u64 v);
            temp _q (u64 q); temp _r (u64 r); temp _d d; temp _e e; temp _modinfo modinfo;
            lvar _cd t_u128 v_cd; lvar _ce t_u128 v_ce)
     SEP (data_at_ Tsh t_u128 v_cd; data_at_ Tsh t_u128 v_ce;
          data_at sh t_signed62 (map Vlong (map Int64.repr ld)) d;
          data_at sh t_signed62 (map Vlong (map Int64.repr le)) e;
          data_at sht t_trans (u64 u, (u64 v, (u64 q, u64 r))) t;
          data_at shm t_modinfo (map Vlong (map Int64.repr lm), u64 minv) modinfo))%assert
    continue:
    (EX i : Z, PROP (0 <= i < 8)
     LOCAL (temp _i (Vint (Int.repr i));
            temp _M62 (u64 4611686018427387903); temp _u (u64 u); temp _v (u64 v);
            temp _q (u64 q); temp _r (u64 r); temp _d d; temp _e e; temp _modinfo modinfo;
            lvar _cd t_u128 v_cd; lvar _ce t_u128 v_ce)
     SEP (data_at_ Tsh t_u128 v_cd; data_at_ Tsh t_u128 v_ce;
          data_at sh t_signed62 (map Vlong (map Int64.repr ld)) d;
          data_at sh t_signed62 (map Vlong (map Int64.repr le)) e;
          data_at sht t_trans (u64 u, (u64 v, (u64 q, u64 r))) t;
          data_at shm t_modinfo (map Vlong (map Int64.repr lm), u64 minv) modinfo))%assert
    break:
    (PROP ()
     LOCAL (temp _M62 (u64 4611686018427387903); temp _u (u64 u); temp _v (u64 v);
            temp _q (u64 q); temp _r (u64 r); temp _d d; temp _e e; temp _modinfo modinfo;
            lvar _cd t_u128 v_cd; lvar _ce t_u128 v_ce)
     SEP (data_at_ Tsh t_u128 v_cd; data_at_ Tsh t_u128 v_ce;
          data_at sh t_signed62 (map Vlong (map Int64.repr ld)) d;
          data_at sh t_signed62 (map Vlong (map Int64.repr le)) e;
          data_at sht t_trans (u64 u, (u64 v, (u64 q, u64 r))) t;
          data_at shm t_modinfo (map Vlong (map Int64.repr lm), u64 minv) modinfo))%assert.
  { Exists 0. entailer!. }
  { Intros i. forward_if.
    - forward. Exists i. entailer!.
    - forward. entailer!. }
  { Intros i. forward. Exists (i + 1). entailer!. }
  (* The pure facts about the two rows (u, v) and (q, r), with the final md and me. *)
  destruct (trans_ok_i64 _ _ _ _ Ht) as (Iu & Iv & Iq & Ir).
  destruct Ht as [Huv Hqr].
  assert (HlM : s62 lm = M) by (rewrite <- s62_val_eq, <- signed62_val_s62_val; assumption).
  rewrite s62_val_eq in HD, HE.
  assert (Hldn : Zlength ld = 9) by apply Hld.
  assert (Hlen : Zlength le = 9) by apply Hle.
  assert (Hd8 := is_i64_limb _ (de_limbs_ok_Znth ld 8 Hld ltac:(lia))).
  assert (He8 := is_i64_limb _ (de_limbs_ok_Znth le 8 Hle ltac:(lia))).
  assert (Hd0 := is_i64_limb _ (de_limbs_ok_Znth ld 0 Hld ltac:(lia))).
  assert (He0 := is_i64_limb _ (de_limbs_ok_Znth le 0 Hle ltac:(lia))).
  assert (Hm0 := is_i64_limb _ (limbs_Znth lm 0 Hlm Hlmr ltac:(lia))).
  destruct (row_setup u v ld le lm minv M Hld Hle Hlm Hlmr HlM ltac:(lia) Hinv Huv HD HE)
    as (Hmd & Bd1 & Bd2 & Id & Td).
  destruct (row_setup q r ld le lm minv M Hld Hle Hlm Hlmr HlM ltac:(lia) Hinv Hqr HD HE)
    as (Hme & Be1 & Be2 & Ie & Te).
  set (md := md_fix minv (u * Znth 0 ld + v * Znth 0 le) (md_init u v (Znth 8 ld) (Znth 8 le)))
    in *.
  set (me := md_fix minv (q * Znth 0 ld + r * Znth 0 le) (md_init q r (Znth 8 ld) (Znth 8 le)))
    in *.
  assert (Imd := is_i64_md _ Hmd). assert (Ime := is_i64_md _ Hme).
  (* sd, se, and the first md, me *)
  forward. forward. rewrite (i64_shr63 (Znth 8 ld)) by assumption.
  forward. forward. rewrite (i64_shr63 (Znth 8 le)) by assumption.
  forward; [entailer!; apply i64_md_init_tc; assumption|]. rewrite i64_md_init.
  forward; [entailer!; apply i64_md_init_tc; assumption|]. rewrite i64_md_init.
  deadvars!.
  (* cd = u d0 + v e0, ce = q d0 + r e0 *)
  forward. forward_call (v_cd, Tsh, u, Znth 0 ld).
  forward. forward_call (v_cd, Tsh, u * Znth 0 ld, v, Znth 0 le).
  forward. forward_call (v_ce, Tsh, q, Znth 0 ld).
  forward. forward_call (v_ce, Tsh, q * Znth 0 ld, r, Znth 0 le).
  deadvars!.
  (* md, me *)
  forward_call (v_cd, Tsh, u * Znth 0 ld + v * Znth 0 le).
  forward. forward. rewrite i64_md_fix. fold md.
  forward_call (v_ce, Tsh, q * Znth 0 ld + r * Znth 0 le).
  forward. forward. rewrite i64_md_fix. fold me.
  deadvars!.
  (* cd += m0 md, ce += m0 me, and the shifts *)
  forward. forward_call (v_cd, Tsh, u * Znth 0 ld + v * Znth 0 le, Znth 0 lm, md).
  forward. forward_call (v_ce, Tsh, q * Znth 0 ld + r * Znth 0 le, Znth 0 lm, me).
  forward_call (v_cd, Tsh, u * Znth 0 ld + v * Znth 0 le + Znth 0 lm * md, 62).
  forward_call (v_ce, Tsh, q * Znth 0 ld + r * Znth 0 le + Znth 0 lm * me, 62).
  deadvars!.
  clearbody md me.
  clear Bd1 Bd2 Be1 Be2 Hd8 He8 Hd0 He0 Hm0.
  (* The loop: d and e hold the new limbs lod, loe below i - 1 and the old limbs from i - 1. *)
  forward_for_simple_bound 9 (EX i : Z, EX lod : list Z, EX loe : list Z, EX cd : Z, EX ce : Z,
    PROP (row_inv u v md ld le lm i lod cd; row_inv q r me ld le lm i loe ce)
    LOCAL (temp _me (u64 me); temp _md (u64 md); temp _M62 (u64 4611686018427387903);
           temp _u (u64 u); temp _v (u64 v); temp _q (u64 q); temp _r (u64 r);
           temp _d d; temp _e e; temp _modinfo modinfo;
           lvar _cd t_u128 v_cd; lvar _ce t_u128 v_ce)
    SEP (i128_at Tsh ce v_ce; i128_at Tsh cd v_cd;
         data_at sh t_signed62 (map Vlong (map Int64.repr (lod ++ sublist (i - 1) 9 ld))) d;
         data_at sh t_signed62 (map Vlong (map Int64.repr (loe ++ sublist (i - 1) 9 le))) e;
         data_at sht t_trans (u64 u, (u64 v, (u64 q, u64 r))) t;
         data_at shm t_modinfo (map Vlong (map Int64.repr lm), u64 minv) modinfo))%assert.
  { Exists (@nil Z) (@nil Z)
           ((u * Znth 0 ld + v * Znth 0 le + Znth 0 lm * md) / 2 ^ 62)
           ((q * Znth 0 ld + r * Znth 0 le + Znth 0 lm * me) / 2 ^ 62).
    entailer!.
    change (1 - 1) with 0. rewrite !sublist_same by lia. simpl app. cancel. }
  { rename H into Hi. Intros. rename H into Jd, H0 into Je.
    assert (Hlod : Zlength lod = i - 1) by apply Jd.
    assert (Hloe : Zlength loe = i - 1) by apply Je.
    destruct (row_iter u v md ld le lm i lod cd Hld Hle Hlm Hlmr Huv Hmd Hi Jd)
      as (Bd1 & Bd2 & Bd3 & Jd').
    destruct (row_iter q r me ld le lm i loe ce Hld Hle Hlm Hlmr Hqr Hme Hi Je)
      as (Be1 & Be2 & Be3 & Je').
    assert (Hdi := is_i64_limb _ (de_limbs_ok_Znth ld i Hld ltac:(lia))).
    assert (Hei := is_i64_limb _ (de_limbs_ok_Znth le i Hle ltac:(lia))).
    assert (Hmi := limbs_Znth lm i Hlm Hlmr ltac:(lia)).
    assert (Imi := is_i64_limb _ Hmi).
    assert (Hnd := Zlength_new_old lod ld i Hlod Hldn ltac:(lia)).
    assert (Hne := Zlength_new_old loe le i Hloe Hlen ltac:(lia)).
    forward. rewrite (Znth_new_old lod ld i) by (assumption || lia).
    forward. rewrite (Znth_new_old loe le i) by (assumption || lia).
    forward_call (v_cd, Tsh, cd, u, Znth i ld).
    forward_call (v_cd, Tsh, cd + u * Znth i ld, v, Znth i le).
    forward_call (v_ce, Tsh, ce, q, Znth i ld).
    forward_call (v_ce, Tsh, ce + q * Znth i ld, r, Znth i le).
    forward.
    (* if (modinfo->modulus.v[i]): both branches add m_i md and m_i me. *)
    forward_if
      (PROP ()
       LOCAL (temp _i (Vint (Int.repr i)); temp _me (u64 me); temp _md (u64 md);
              temp _M62 (u64 4611686018427387903);
              temp _u (u64 u); temp _v (u64 v); temp _q (u64 q); temp _r (u64 r);
              temp _d d; temp _e e; temp _modinfo modinfo;
              lvar _cd t_u128 v_cd; lvar _ce t_u128 v_ce)
       SEP (i128_at Tsh (ce + q * Znth i ld + r * Znth i le + Znth i lm * me) v_ce;
            i128_at Tsh (cd + u * Znth i ld + v * Znth i le + Znth i lm * md) v_cd;
            data_at sh t_signed62 (map Vlong (map Int64.repr (lod ++ sublist (i - 1) 9 ld))) d;
            data_at sh t_signed62 (map Vlong (map Int64.repr (loe ++ sublist (i - 1) 9 le))) e;
            data_at sht t_trans (u64 u, (u64 v, (u64 q, u64 r))) t;
            data_at shm t_modinfo (map Vlong (map Int64.repr lm), u64 minv) modinfo)).
    { forward.
      forward_call (v_cd, Tsh, cd + u * Znth i ld + v * Znth i le, Znth i lm, md).
      forward.
      forward_call (v_ce, Tsh, ce + q * Znth i ld + r * Znth i le, Znth i lm, me).
      entailer!. }
    { forward.
      assert (Z0 : Znth i lm = 0) by (apply i64_limb_zero; assumption).
      rewrite Z0, !Z.mul_0_l, !Z.add_0_r. entailer!. }
    set (xd := cd + u * Znth i ld + v * Znth i le + Znth i lm * md) in *.
    set (xe := ce + q * Znth i ld + r * Znth i le + Znth i lm * me) in *.
    forward_call (v_cd, Tsh, xd).
    forward. rewrite i64_and_M62.
    rewrite (upd_new_old lod ld i) by (assumption || lia).
    forward_call (v_ce, Tsh, xe).
    forward. rewrite i64_and_M62.
    rewrite (upd_new_old loe le i) by (assumption || lia).
    forward_call (v_cd, Tsh, xd, 62).
    forward_call (v_ce, Tsh, xe, 62).
    Exists (lod ++ [xd mod 2^62]) (loe ++ [xe mod 2^62]) (xd / 2^62) (xe / 2^62).
    entailer!. }
  (* The top limbs. *)
  Intros lod loe cd ce. rename H into Jd, H0 into Je.
  change (9 - 1) with 8.
  assert (Hlod : Zlength lod = 8) by apply Jd.
  assert (Hloe : Zlength loe = 8) by apply Je.
  destruct (row_result u v md ld le lm lod cd M Hldn Hlen Hlm Jd ltac:(lia) HlM Td)
    as (Od & Rd & Vd).
  destruct (row_result q r me ld le lm loe ce M Hldn Hlen Hlm Je ltac:(lia) HlM Te)
    as (Oe & Re & Ve).
  forward_call (v_cd, Tsh, cd).
  forward. rewrite (upd_new_old_last lod ld cd) by assumption.
  forward_call (v_ce, Tsh, ce).
  sep_apply (i128_at_data_at_ Tsh cd v_cd). sep_apply (i128_at_data_at_ Tsh ce v_ce).
  sep_apply (modinfo_at_intro shm M modinfo lm minv).
  forward.
  rewrite (upd_new_old_last loe le ce) by assumption.
  Exists (lod ++ [cd]) (loe ++ [ce]).
  unfold signed62_at, trans_at.
  entailer!.
Qed.
