(** secp256k1_modinv64_521 (src/modinv64_impl.h) satisfies its specification, if 1220 divsteps
    bring g to 0 ([hdivsteps_converge] of divstep.v, which cv_converge.v proves). *)
Require Import fv521.base fv521.spec_modinv_inner.
Require Import fv521.mi8_lemmas fv521.mi8_inv.

Definition Gprog : funspecs :=
  [signed62_copy_spec; divsteps_61_spec; update_de_62_spec; update_fg_62_spec;
   normalize_62_spec].

(** The member [modulus] of a secp256k1_modinv64_521_modinfo, and the rest. *)
Lemma modinfo_split : forall sh lm minv p,
  data_at sh t_modinfo (map Vlong (map Int64.repr lm), Vlong (Int64.repr minv)) p =
  (signed62_at sh lm (field_address t_modinfo [StructField _modulus] p) *
   field_at sh t_modinfo [StructField _modulus_inv62] (Vlong (Int64.repr minv)) p)%logic.
Proof.
  intros. unfold_data_at (data_at sh t_modinfo _ p).
  rewrite (field_at_data_at sh t_modinfo [StructField _modulus]). reflexivity.
Qed.

Lemma modinfo_join : forall sh M lm minv p,
  Zlength lm = 9 -> Forall (fun a => - 2^62 < a < 2^62) lm -> signed62_val lm = M ->
  0 <= minv < 2^62 -> (minv * M) mod 2^62 = 1 ->
  signed62_at sh lm (field_address t_modinfo [StructField _modulus] p) *
  field_at sh t_modinfo [StructField _modulus_inv62] (Vlong (Int64.repr minv)) p
  |-- modinfo_at sh M p.
Proof.
  intros. rewrite <- modinfo_split. unfold modinfo_at. Exists lm minv. entailer!.
Qed.

Lemma signed62_at_data_at_ : forall sh l p, signed62_at sh l p |-- data_at_ sh t_signed62 p.
Proof. intros. unfold signed62_at. cancel. Qed.

Lemma trans_at_data_at_ : forall sh u v q r p, trans_at sh u v q r p |-- data_at_ sh t_trans p.
Proof. intros. unfold trans_at. cancel. Qed.

Lemma body_modinv64_521 : hdivsteps_converge ->
  semax_body Vprog Gprog f_secp256k1_modinv64_521 modinv64_521_spec.
Proof.
  intro Hconv.
  start_function.
  rename H into Hpre.
  unfold modinfo_at. Intros lm minv.
  rename H into Hlm, H0 into Hlmr, H1 into HlmM, H2 into Hminv, H3 into HminvM.
  (* d = {{0}}, e = {{1}}, zeta = -1 *)
  change (data_at_ Tsh (Tstruct _secp256k1_modinv64_521_signed62 noattr) v_d)
    with (data_at Tsh t_signed62
            [Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef] v_d).
  change (data_at_ Tsh (Tstruct _secp256k1_modinv64_521_signed62 noattr) v_e)
    with (data_at Tsh t_signed62
            [Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef] v_e).
  do 19 forward.
  rewrite !Int.signed_repr by rep_lia.
  change (Int.signed (Int.neg (Int.repr 1))) with (-1).
  change (data_at Tsh t_signed62 _ v_d) with (signed62_at Tsh [0; 0; 0; 0; 0; 0; 0; 0; 0] v_d).
  change (data_at Tsh t_signed62 _ v_e) with (signed62_at Tsh [1; 0; 0; 0; 0; 0; 0; 0; 0] v_e).
  (* f = modinfo->modulus, g = x *)
  assert_PROP (field_compatible t_modinfo [StructField _modulus] modinfo) as FCm by entailer!.
  rewrite (modinfo_split shm lm minv modinfo).
  Intros.
  forward_call (v_f, field_address t_modinfo [StructField _modulus] modinfo, Tsh, shm, lm).
  { entailer!. simpl. rewrite field_address_offset by assumption. reflexivity. }
  forward_call (v_g, x, Tsh, shx, v).
  { apply Hpre. }
  sep_apply (modinfo_join shm M lm minv modinfo).
  forward_for_simple_bound 20
    (EX i : Z, EX zeta : Z, EX ld : list Z, EX le : list Z, EX lf : list Z, EX lg : list Z,
     PROP (mi8_inv M (signed62_val v) i zeta ld le lf lg)
     LOCAL (temp _zeta (u64 zeta); lvar _t t_trans v_t; lvar _g t_signed62 v_g;
            lvar _f t_signed62 v_f; lvar _e t_signed62 v_e; lvar _d t_signed62 v_d;
            temp _x x; temp _modinfo modinfo)
     SEP (data_at_ Tsh t_trans v_t; signed62_at Tsh ld v_d; signed62_at Tsh le v_e;
          signed62_at Tsh lf v_f; signed62_at Tsh lg v_g; signed62_at shx v x;
          modinfo_at shm M modinfo))%assert.
  { Exists (-1) [0; 0; 0; 0; 0; 0; 0; 0; 0] [1; 0; 0; 0; 0; 0; 0; 0; 0] lm v.
    pose proof (mi8_inv_init v M Hpre lm Hlm Hlmr HlmM) as Hinit.
    entailer!. }
  { (* one iteration *)
    rename H into Hi. Intros. rename H into Hinv.
    destruct (mi8_inv_divsteps_pre v M Hpre i zeta ld le lf lg Hi Hinv)
      as (Hz & Hodd & Hf0 & Hg0).
    assert (Hlf : Zlength lf = 9) by (apply Hinv).
    assert (Hlg : Zlength lg = 9) by (apply Hinv).
    unfold signed62_at at 3 4.
    forward.
    forward.
    change (data_at Tsh t_signed62 _ v_f) with (signed62_at Tsh lf v_f).
    change (data_at Tsh t_signed62 _ v_g) with (signed62_at Tsh lg v_g).
    forward_call (zeta, Znth 0 lf, Znth 0 lg, s62_val lf, s62_val lg, v_t, Tsh).
    Intros vret. destruct vret as (((u, v0), q), r). simpl fst in *; simpl snd in *.
    rename H into Ht, H0 into Hf, H1 into Hg.
    forward.
    destruct (mi8_inv_fg_pre v M Hpre i zeta ld le lf lg Hi Hinv u v0 q r Hf Hg)
      as (Hdf & Hdg & Hrf & Hrg).
    assert (Hinv' := Hinv).
    destruct Hinv' as (_ & Hld & Hle & Hdr & Her & _ & _ & Hfl & Hgl & _).
    assert (HM3 : 3 <= M < 2^521) by (apply Hpre).
    forward_call (v_d, v_e, v_t, modinfo, Tsh, Tsh, shm, ld, le, u, v0, q, r, M).
    Intros vret. destruct vret as (ld', le'). simpl fst in *; simpl snd in *.
    forward_call (v_f, v_g, v_t, Tsh, Tsh, lf, lg, u, v0, q, r).
    Intros vret. destruct vret as (lf', lg'). simpl fst in *; simpl snd in *.
    Exists (dst_e (hdivsteps 61 (zeta, s62_val lf, s62_val lg))) ld' le' lf' lg'.
    assert (Hinv1 : mi8_inv M (signed62_val v) (i + 1)
                      (dst_e (hdivsteps 61 (zeta, s62_val lf, s62_val lg))) ld' le' lf' lg')
      by (apply (mi8_inv_step v M Hpre i zeta ld le lf lg Hi Hinv u v0 q r Hf Hg); assumption).
    sep_apply (trans_at_data_at_ Tsh u v0 q r v_t).
    entailer!. }
  (* d is normalized with the sign of f and copied to x *)
  Intros zeta ld le lf lg.
  rename H into Hinv.
  assert (Hlf : Zlength lf = 9) by (apply Hinv).
  pose proof (mi8_inv_sign v M 20 zeta ld le lf lg Hinv) as Hsign.
  assert (Hinv' := Hinv).
  destruct Hinv' as (_ & Hld & _ & Hdr & _).
  assert (HM3 : 3 <= M < 2^521) by (apply Hpre).
  unfold signed62_at at 3.
  forward.
  change (data_at Tsh t_signed62 _ v_f) with (signed62_at Tsh lf v_f).
  forward_call (v_d, modinfo, Tsh, shm, ld, Znth 8 lf, M).
  Intros lr.
  sep_apply (signed62_at_data_at_ shx v x).
  forward_call (x, v_d, shx, Tsh, lr).
  pose proof (mi8_inv_final v M Hpre Hconv zeta ld le lf lg lr Hinv) as Hpost.
  Exists lr.
  sep_apply (signed62_at_data_at_ Tsh lr v_d).
  sep_apply (signed62_at_data_at_ Tsh le v_e).
  sep_apply (signed62_at_data_at_ Tsh lf v_f).
  sep_apply (signed62_at_data_at_ Tsh lg v_g).
  entailer!.
Qed.
