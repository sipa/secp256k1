(** secp521r1_scalar_get_b66 (src/secp521r1/scalar_9x64_impl.h) satisfies [scalar_get_b66_spec],
    given the specifications of secp256k1_write_be64 and secp521r1_scalar_verify.

    After [i] iterations the array is [b66_partial] (sce_bytes.v): the two bytes of limb 8,
    bytes that are not written yet, and the bytes of the limbs 0 to [i] - 1. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_scalar
  fv521.sc_lemmas fv521.conv_base fv521.conv_b66_lemmas fv521.sce_b66 fv521.sce_bytes.

Definition Gprog : funspecs := sc_helper_specs ++ scalar_specs.

Lemma body_scalar_get_b66 : semax_body Vprog Gprog f_secp521r1_scalar_get_b66 scalar_get_b66_spec.
Proof.
  start_function.
  unfold scalar_rep, sc_at. Intros. rename H into Hx.
  pose proof (sc_limbs_Zlength x) as Ll.
  pose proof (sc_limbs_is_u64 x) as Ul.
  pose proof (Znth_sc_limbs x) as Enth.
  pose proof (be_bytes66_top x) as Etop.
  pose proof (be_bytes8_limb x) as Echunk.
  pose proof (Zlength_be_bytes 66 x) as LB. change (Z.of_nat 66) with 66 in LB.
  rewrite <- (Enth 8) in Etop by lia.
  remember (sc_limbs x) as l eqn:El.
  remember (be_bytes 66 x) as B eqn:EB.
  assert (U8 : is_u64 (Znth 8 l)) by (apply (is_u64_Znth l 8 Ul); lia).
  assert_PROP (field_compatible (tarray tuchar 66) [] bin) as FCb by entailer!.
  unfold u64s.
  forward_call a.
  rewrite data_at__tarray.
  (* bin[0] = (a->d[8] >> 8) & 0xFF; bin[1] = a->d[8] & 0xFF *)
  forward. forward. forward. forward.
  rewrite !byte_store_val, !(Z_mod_modulus_u64 (Znth 8 l)) by exact U8.
  rewrite (b66_partial_init _ _ B).
  change [Vint (Int.repr (Z.shiftr (Znth 8 l) 8 mod 256)); Vint (Int.repr (Znth 8 l mod 256))]
    with (map Vint (map Int.repr [Z.shiftr (Znth 8 l) 8 mod 256; Znth 8 l mod 256])).
  rewrite <- Etop. clear Etop U8.
  set (pre := map Vint (map Int.repr (sublist 0 2 B))).
  assert (Lpre : Zlength pre = 2)
    by (subst pre; rewrite !Zlength_map, Zlength_sublist by lia; reflexivity).
  deadvars!.
  (* secp256k1_write_be64(&bin[58 - 8*i], a->d[i]) *)
  forward_for_simple_bound 8 (EX i : Z,
    PROP ()
    LOCAL (temp _bin bin; temp _a a)
    SEP (data_at shr (tarray tuchar 66) (b66_partial pre B (66 - 8 * i)) bin;
         data_at sha t_scalar (map Vlong (map Int64.repr l)) a))%assert.
  - entailer!.
  - rename H into Hi.
    assert (Ui : is_u64 (Znth i l)) by (apply (is_u64_Znth l i Ul); lia).
    forward.
    replace (66 - 8 * i) with (58 - 8 * i + 8) by lia.
    rewrite (b66_write_split shr pre B (58 - 8 * i) bin) by (auto; lia).
    Intros.
    forward_call (offset_val (58 - 8 * i) bin, shr, Znth i l).
    rewrite Enth, Echunk by lia.
    sep_apply (b66_write_join shr pre B (58 - 8 * i) bin); [lia | lia |].
    replace (66 - 8 * (i + 1)) with (58 - 8 * i) by lia.
    entailer!.
  - change (66 - 8 * 8) with 2. subst pre. rewrite b66_partial_final by exact LB.
    unfold scalar_rep, sc_at, u64s, bytes_at. rewrite <- El, LB.
    entailer!.
Qed.
