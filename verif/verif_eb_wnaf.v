(** secp521r1_ecmult_wnaf (src/secp521r1/ecmult_impl.h) satisfies its specification. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_scalar fv521.sc_lemmas.
Require Import fv521.spec_ecmult fv521.eb_wnaf fv521.eb_int.

Definition Gprog : funspecs := scalar_specs.

Lemma body_ecmult_wnaf : semax_body Vprog Gprog f_secp521r1_ecmult_wnaf ecmult_wnaf_spec.
Proof.
  start_function.
  rename H into Hlen, H0 into Hw, H1 into Habs.
  forward. forward. forward. forward.
  (* wnaf[bit] = 0 for all bit < len *)
  forward_for_simple_bound len (EX i : Z,
    PROP ()
    LOCAL (temp _last_set_bit (Vint (Int.repr (-1))); temp _sign (Vint (Int.repr 1));
           temp _carry (Vint (Int.repr 0)); lvar _s t_scalar v_s; gvars gv;
           temp _wnaf wnaf; temp _len (Vint (Int.repr len)); temp _a a;
           temp _w (Vint (Int.repr w)))
    SEP (data_at_ Tsh t_scalar v_s;
         data_at shw (tarray tint len)
           (Zrepeat (Vint (Int.repr 0)) i ++ Zrepeat Vundef (len - i)) wnaf;
         scalar_rep sha x a; sc_order_at gv)).
  { entailer!. rewrite data_at__tarray. apply derives_refl. }
  { forward. entailer!. rewrite upd_Znth_Zrepeat_app by lia. apply derives_refl. }
  rewrite Z.sub_diag. change (Zrepeat Vundef 0) with (@nil val). rewrite app_nil_r.
  unfold scalar_rep. Intros. rename H into Hx.
  assert (Hsr : forall sh p, sc_at sh (sc_limbs x) p = scalar_rep sh x p).
  { intros. unfold scalar_rep. rewrite prop_true_andp by assumption. reflexivity. }
  forward_call (v_s, a, Tsh, sha, sc_limbs x, false).      (* s = a *)
  { apply sc_limbs_is_u64. }
  rewrite !Hsr.
  forward_call (v_s, Tsh, x, 520, 1).                      (* bit 520 of s *)
  pose proof (wnaf_scalar_cases x Hx) as Hcases.
  remember ((x / 2 ^ 520) mod 2 ^ 1) as b520 eqn:Eb in *.
  forward_if (PROP ()
     LOCAL (temp _bit (Vint (Int.repr len));
     temp _last_set_bit (Vint (Int.repr (-1)));
     temp _sign (Vint (Int.repr (wnaf_sign x))); temp _carry (Vint (Int.repr 0));
     lvar _s t_scalar v_s; gvars gv; temp _wnaf wnaf;
     temp _len (Vint (Int.repr len)); temp _a a;
     temp _w (Vint (Int.repr w)))
     SEP (scalar_rep Tsh (Z.abs (wnaf_scalar x)) v_s; scalar_rep sha x a;
     data_at shw (tarray tint len) (Zrepeat (Vint (Int.repr 0)) len) wnaf;
     sc_order_at gv)).
  { (* bit 520 is set: s = -s *)
    destruct Hcases as [(Hb & Hs & Hm) | (Hb & Hs & Hm)].
    { exfalso. apply H. rewrite Hb. reflexivity. }
    forward_call (v_s, v_s, Tsh, Tsh, x, true, gv).
    { cancel. }
    forward.
    rewrite Hs, Hm. entailer!. }
  { (* bit 520 is not set *)
    destruct Hcases as [(Hb & Hs & Hm) | (Hb & Hs & Hm)].
    2:{ rewrite Hb in H. discriminate H. }
    forward. rewrite Hs, Hm. entailer!. }
  clear Hcases Eb b520.
  pose proof (wnaf_scalar_sign x Hx) as Hxs.
  pose proof (wnaf_sign_cases x) as Hsg.
  assert (Hm : 0 <= Z.abs (wnaf_scalar x) < 2 ^ (len - 1))
    by (split; [apply Z.abs_nonneg | exact Habs]).
  remember (Z.abs (wnaf_scalar x)) as m eqn:Em in *.
  remember (wnaf_sign x) as sg eqn:Esg in *.
  clear Em Esg.
  forward.                                                 (* bit = 0 *)
  (* the local scalar is m, and sign * m is the number whose digits are produced *)
  forward_loop (EX bit : Z, EX carry : Z, EX lsb : Z, EX ds : list Z,
    PROP (wnaf_inv w len m sg ds bit carry lsb)
    LOCAL (temp _bit (Vint (Int.repr bit)); temp _carry (Vint (Int.repr carry));
           temp _last_set_bit (Vint (Int.repr lsb)); temp _sign (Vint (Int.repr sg));
           lvar _s t_scalar v_s; gvars gv; temp _wnaf wnaf;
           temp _len (Vint (Int.repr len)); temp _a a; temp _w (Vint (Int.repr w)))
    SEP (scalar_rep Tsh m v_s; scalar_rep sha x a;
         data_at shw (tarray tint len) (map Vint (map Int.repr ds)) wnaf;
         sc_order_at gv))
  break: (EX lsb : Z, EX ds : list Z,
    PROP (Zlength ds = len; Forall (wnaf_digit w) ds; digits_val 1 ds = (sg * m)%Z;
          (lsb + 1)%Z = wnaf_bits ds)
    LOCAL (temp _last_set_bit (Vint (Int.repr lsb)); lvar _s t_scalar v_s; gvars gv)
    SEP (scalar_rep Tsh m v_s; scalar_rep sha x a;
         data_at shw (tarray tint len) (map Vint (map Int.repr ds)) wnaf;
         sc_order_at gv)).
  - (* the invariant holds at the start *)
    Exists 0 0 (-1) (Zrepeat 0 len). entailer!.
    + apply wnaf_inv_init. lia.
    + rewrite !map_Zrepeat. apply derives_refl.
  - (* the body *)
    Intros bit carry lsb ds.
    rename H into Inv.
    destruct (wnaf_inv_facts _ _ _ _ _ _ _ _ Inv) as (Hbit & Hcarry & Hds & Hlsb).
    forward_if.
    2:{ (* bit = len: the loop ends *)
      forward. Exists lsb ds.
      assert (bit = len) by lia. subst bit.
      destruct (wnaf_inv_final _ _ _ _ _ _ _ Hm Hsg Inv) as (F1 & F2 & F3 & F4).
      entailer!. }
    rename H into Hlt.
    forward_call (v_s, Tsh, m, bit, 1).                    (* the bit of s at bit *)
    { f_equal. lia. }
    remember ((m / 2 ^ bit) mod 2 ^ 1) as b eqn:Eb.
    assert (Hb01 : 0 <= b < 2) by (subst b; apply Z.mod_pos_bound; lia).
    forward_if (b <> carry).
    { (* the bit is the carry *)
      rename H into Heq.
      assert (Inv' : wnaf_inv w len m sg ds (bit + 1) carry lsb).
      { apply (wnaf_inv_skip _ _ _ _ _ _ _ _ Hm Inv Hlt). rewrite <- Eb. exact Heq. }
      forward. forward. Exists (bit + 1) carry lsb ds. entailer!. }
    { forward. entailer!. }
    Intros. rename H into Hne. rewrite Eb in Hne.
    (* a window of now = min(w, len - bit) bits *)
    forward.
    forward_if (temp _now (Vint (Int.repr (Z.min w (len - bit))))).
    { forward. entailer!. f_equal. f_equal. lia. }
    { forward. entailer!. f_equal. f_equal. lia. }
    remember (Z.min w (len - bit)) as now eqn:Enow.
    assert (Hnow : 1 <= now <= w) by lia.
    forward_call (v_s, Tsh, m, bit, now).
    remember ((m / 2 ^ bit) mod 2 ^ now + carry) as word eqn:Eword.
    remember ((word / 2 ^ (w - 1)) mod 2) as carry' eqn:Ecarry'.
    destruct (wnaf_window_word w (m / 2 ^ bit) now carry word carry' ltac:(lia) Hnow Hcarry Hne
                Eword Ecarry') as (Hwr & Hc01 & _ & _ & Hdr & _).
    assert (Inv' : wnaf_inv w len m sg (upd_Znth bit ds (sg * (word - carry' * 2 ^ w)))
                     (bit + now) carry' bit).
    { apply (wnaf_inv_window w len m sg ds bit carry lsb now word carry'); auto. lia. }
    forward.                                               (* word = bits + carry *)
    rewrite add_repr, <- Eword. clear Eword Eb.
    assert (Hpn : 2 ^ now <= 2 ^ 30) by (apply Z.pow_le_mono_r; lia).
    assert (Hpw : 2 ^ w <= 2 ^ 30) by (apply Z.pow_le_mono_r; lia).
    assert (Hpw1 : 2 ^ (w - 1) <= 2 ^ 29) by (apply Z.pow_le_mono_r; lia).
    change (2 ^ 30) with 1073741824 in Hpn, Hpw. change (2 ^ 29) with 536870912 in Hpw1.
    forward.                                               (* carry = (word >> (w-1)) & 1 *)
    { entailer!. change (Int.unsigned Int.iwordsize) with 32. lia. }
    rewrite sub_repr, shr_repr_nonneg by rep_lia. rewrite and1_repr, <- Ecarry'.
    clear Ecarry'.
    forward.                                               (* word -= carry << w *)
    { entailer!. rewrite shl_repr by lia. change (Int.unsigned Int.iwordsize) with 32.
      destruct Hc01 as [-> | ->]; rewrite Int.signed_repr by rep_lia; rep_lia. }
    rewrite shl_repr by lia. rewrite sub_repr.
    forward.                                               (* wnaf[bit] = sign * word *)
    forward.                                               (* last_set_bit = bit *)
    forward.                                               (* bit += now *)
    Exists (bit + now) carry' bit (upd_Znth bit ds (sg * (word - carry' * 2 ^ w))).
    entailer!.
    rewrite !upd_Znth_map. apply derives_refl.
  - (* after the loop *)
    Intros lsb ds.
    rename H into Hds, H0 into Hdig, H1 into Hval, H2 into Hlsb.
    pose proof (wnaf_bits_range ds) as Hr. rewrite <- Zlength_correct in Hr.
    sep_apply (scalar_rep_data_at_ Tsh m v_s).
    forward.                                               (* return last_set_bit + 1 *)
    Exists ds. entailer!.
Qed.
