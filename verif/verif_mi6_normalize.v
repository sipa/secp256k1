(** secp256k1_modinv64_521_normalize_62 (src/modinv64_impl.h) satisfies its specification. *)
Require Import fv521.base fv521.spec_modinv_inner fv521.mi6_lemmas.

Definition Gprog : funspecs := [].

(** A loop that is left of a loop over VERIFY_CHECK: for (i = 0; i < n; ++i) { }. *)
Ltac empty_for n :=
  forward;
  lazymatch goal with
  | |- semax _ (PROPx ?P (LOCALx (temp _i _ :: ?Q) (SEPx ?R))) _ _ =>
    forward_loop (EX i : Z, PROPx ((0 <= i <= n) :: P)
                    (LOCALx (temp _i (Vint (Int.repr i)) :: Q) (SEPx R)))
       continue: (EX i : Z, PROPx ((0 <= i < n) :: P)
                    (LOCALx (temp _i (Vint (Int.repr i)) :: Q) (SEPx R)))
       break: (PROPx P (LOCALx Q (SEPx R)))
  end;
  [ Exists 0; entailer!
  | let j := fresh "i" in
    Intros j; forward_if; [forward; Exists j; entailer! | forward; entailer!]
  | let j := fresh "i" in Intros j; forward; Exists (j + 1); entailer!
  | ].

(** The body of a loop that propagates the carries, started from the limbs [l0]:
    r->v[i + 1] += r->v[i] >> 62; r->v[i] &= M62. *)
Ltac carry_body l0 Hlen0 Hb0 :=
  Intros;
  lazymatch goal with
  | Hinv : carry_inv l0 ?i ?l |- _ =>
      let Hl := fresh "Hl" in
      pose proof Hinv as (Hl & _); rewrite Hlen0 in Hl;
      destruct (carry_inv_step l0 i l Hb0 Hinv ltac:(lia) ltac:(lia)) as (? & ? & ? & ? & ?);
      do 2 forward;
      forward;
      [ entailer!; rewrite shr62_repr by lia; rewrite !signed_repr64 by lia;
        apply signed_range; lia | ];
      change (Int.unsigned (Int.repr 62)) with 62;
      rewrite shr62_repr, add64_repr, !upd_Znth_map by lia;
      forward;
      rewrite upd_Znth_diff by lia;
      forward;
      rewrite and64_repr, land_M62, !upd_Znth_map;
      Exists (upd_Znth i (upd_Znth (i + 1) l (Znth (i + 1) l + Znth i l / 2^62))
                (Znth i l mod 2^62));
      entailer!
  end.

Lemma body_normalize_62 :
  semax_body Vprog Gprog f_secp256k1_modinv64_521_normalize_62 normalize_62_spec.
Proof.
  start_function.
  rename H0 into Hsign, H1 into HM, H2 into HR.
  destruct H as (Hlen & Hlow & Htop).
  unfold modinfo_at. Intros lm minv.
  rename H into Hlenm, H0 into Hlm, H1 into HMv, H2 into Hminv, H3 into Hminv'.
  pose proof (input_limbs62 lr Hlen Hlow Htop) as Hlr62.
  pose proof (limbs62_Forall lm Hlenm Hlm) as Hlm62.
  assert (HMs : sval lm = M) by (rewrite <- HMv; symmetry; apply signed62_val_s62_val; assumption).
  change (s62_val lr) with (sval lr) in HR.
  forward.
  change (Int.unsigned (Int.repr 2)) with 2. rewrite M62_repr.
  empty_for 9.
  empty_for 8.
  unfold signed62_at.
  (* vcond_add, cond_negate: -1 or 0 *)
  do 4 forward.
  change (Int.unsigned (Int.repr 63)) with 63.
  rewrite !shr63_repr by (unfold is_i64 in Hsign; lia).
  set (cn := sign <? 0).
  (* Add the modulus if negative, then negate if cn *)
  set (f1 := fun j => cneg cn (cadd (Znth 8 lr <? 0) (Znth j lr) (Znth j lm))).
  forward_for_simple_bound 9 (EX i : Z, EX l : list Z,
    PROP (map_inv f1 lr i l)
    LOCAL (temp _vcond_add (u64 (if Znth 8 lr <? 0 then -1 else 0));
           temp _cond_negate (u64 (if cn then -1 else 0));
           temp _M62 (u64 (2^62 - 1)); temp _r r; temp _modinfo modinfo)
    SEP (data_at sh t_signed62 (map Vlong (map Int64.repr l)) r;
         data_at shm t_modinfo (map Vlong (map Int64.repr lm), u64 minv) modinfo))%assert.
  { Exists lr. entailer!. apply map_inv_init. }
  { Intros. rename H0 into Hinv.
    pose proof Hinv as (Hl & _ & Hrest). rewrite Hlen in Hl.
    assert (Hx : Znth i l = Znth i lr) by (apply Hrest; lia).
    pose proof (Hlr62 i ltac:(lia)) as Hxb. pose proof (Hlm62 i ltac:(lia)) as Hmb.
    destruct (addneg_limb (Znth 8 lr <? 0) cn _ _ Hxb Hmb) as (Hb & Hb').
    rewrite <- Hx in Hxb.
    do 2 forward.
    forward.
    { entailer!. rewrite land_cond, Hx.
      rewrite !signed_repr64 by first [lia | apply cond_limb_range; assumption].
      apply signed_range. unfold cadd in Hb. lia. }
    rewrite and64_repr, land_cond, add64_repr, !upd_Znth_map, Hx.
    change (Znth i lr + (if Znth 8 lr <? 0 then Znth i lm else 0))
      with (cadd (Znth 8 lr <? 0) (Znth i lr) (Znth i lm)).
    forward.
    rewrite upd_Znth_same by lia.
    forward.
    { entailer!. rewrite xor_cond_repr.
      rewrite !signed_repr64 by first [apply cneg_xor_range; lia | apply cond_range].
      rewrite cneg_sub. apply signed_range. lia. }
    rewrite xor_cond_repr, sub64_repr, cneg_sub, !upd_Znth_map, upd_Znth_twice by lia.
    Exists (upd_Znth i l (f1 i)). entailer!.
    apply map_inv_step; [assumption | lia]. }
  Intros l1. rename H into Hinv1.
  destruct (loop1_done lr lm M cn Hlen Hlow Htop Hlenm Hlm62 HMs l1 Hinv1)
    as (Hlen1 & Hb1 & Hv1).
  (* The carries *)
  forward_for_simple_bound 8 (EX i : Z, EX l : list Z,
    PROP (carry_inv l1 i l)
    LOCAL (temp _M62 (u64 (2^62 - 1)); temp _r r; temp _modinfo modinfo)
    SEP (data_at sh t_signed62 (map Vlong (map Int64.repr l)) r;
         data_at shm t_modinfo (map Vlong (map Int64.repr lm), u64 minv) modinfo))%assert.
  { Exists l1. entailer!. apply carry_inv_init; [assumption | lia]. }
  { carry_body l1 Hlen1 Hb1. }
  Intros l2. rename H into Hinv2.
  destruct (loop2_done lr M cn ltac:(lia) HR l1 l2 Hlen1 Hv1 Hinv2)
    as (Hlen2 & Hb2 & Hv2 & Hca2).
  pose proof (Hb2 8 ltac:(lia)) as Htop2.
  (* vcond_add *)
  do 2 forward.
  change (Int.unsigned (Int.repr 63)) with 63.
  rewrite shr63_repr, Hca2 by lia.
  set (ca2 := val1 lr M cn <? 0).
  (* Add the modulus if negative *)
  set (f3 := fun j => cadd ca2 (Znth j l2) (Znth j lm)).
  forward_for_simple_bound 9 (EX i : Z, EX l : list Z,
    PROP (map_inv f3 l2 i l)
    LOCAL (temp _vcond_add (u64 (if ca2 then -1 else 0));
           temp _M62 (u64 (2^62 - 1)); temp _r r; temp _modinfo modinfo)
    SEP (data_at sh t_signed62 (map Vlong (map Int64.repr l)) r;
         data_at shm t_modinfo (map Vlong (map Int64.repr lm), u64 minv) modinfo))%assert.
  { Exists l2. entailer!. apply map_inv_init. }
  { Intros. rename H0 into Hinv.
    pose proof Hinv as (Hl & _ & Hrest). rewrite Hlen2 in Hl.
    assert (Hx : Znth i l = Znth i l2) by (apply Hrest; lia).
    pose proof (Hb2 i ltac:(lia)) as Hxb. pose proof (Hlm62 i ltac:(lia)) as Hmb.
    destruct (addneg_limb ca2 false _ _ Hxb Hmb) as (Hb & _).
    rewrite <- Hx in Hxb.
    do 2 forward.
    forward.
    { entailer!. rewrite land_cond, Hx.
      rewrite !signed_repr64 by first [lia | apply cond_limb_range; assumption].
      apply signed_range. unfold cadd in Hb. lia. }
    rewrite and64_repr, land_cond, add64_repr, !upd_Znth_map, Hx.
    Exists (upd_Znth i l (f3 i)). entailer!.
    apply map_inv_step; [assumption | lia]. }
  Intros l3. rename H into Hinv3.
  destruct (loop3_done lr lm M cn Hlenm Hlm62 HMs HR l2 l3 Hlen2 Hb2 Hv2 Hinv3)
    as (Hlen3 & Hb3 & Hv3).
  (* The carries *)
  forward_for_simple_bound 8 (EX i : Z, EX l : list Z,
    PROP (carry_inv l3 i l)
    LOCAL (temp _M62 (u64 (2^62 - 1)); temp _r r; temp _modinfo modinfo)
    SEP (data_at sh t_signed62 (map Vlong (map Int64.repr l)) r;
         data_at shm t_modinfo (map Vlong (map Int64.repr lm), u64 minv) modinfo))%assert.
  { Exists l3. entailer!. apply carry_inv_init; [assumption | lia]. }
  { carry_body l3 Hlen3 Hb3. }
  Intros l4. rename H into Hinv4.
  destruct (loop4_done lr M cn ltac:(lia) l3 l4 Hlen3 Hv3 ltac:(lia) Hinv4)
    as (Hlen4 & Hb4 & Hv4).
  assert (Hpost : s62_val l4 = (if sign <? 0 then - s62_val lr else s62_val lr) mod M)
    by exact Hv4.
  empty_for 9.
  (* The postcondition *)
  unfold POSTCONDITION, abbreviate. simpl_ret_assert.
  Exists l4. unfold signed62_at, modinfo_at.
  entailer!.
  Exists lm minv. entailer!.
Qed.
