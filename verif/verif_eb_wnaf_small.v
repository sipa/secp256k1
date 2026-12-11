(** secp521r1_ecmult_wnaf_small (src/secp521r1/ecmult_impl.h) satisfies its specification,
    given that of secp521r1_ecmult_wnaf. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_scalar fv521.sc_lemmas.
Require Import fv521.spec_ecmult fv521.eb_wnaf fv521.eb_int.

Definition Gprog : funspecs := [ecmult_wnaf_spec].

Lemma body_ecmult_wnaf_small : semax_body Vprog Gprog f_secp521r1_ecmult_wnaf_small ecmult_wnaf_small_spec.
Proof.
  start_function.
  rename H into Hlen, H0 into Hw, H1 into Habs.
  (* the first len elements of wnaf_tmp are for the call *)
  rewrite (split2_data_at__Tarray_app len 521 Tsh tint v_wnaf_tmp) by lia.
  Intros.
  forward_call (v_wnaf_tmp, a, Tsh, sha, x, len, w, gv).  (* ret = secp521r1_ecmult_wnaf(..) *)
  Intros ds. rename H into Hds, H0 into Hdig, H1 into Hval.
  (* the array of 521 elements again, for the loads *)
  rewrite (data_at__tarray Tsh tint (521 - len)). change (default_val tint) with Vundef.
  gather_SEP (data_at Tsh (tarray tint len) _ v_wnaf_tmp)
             (data_at Tsh (tarray tint (521 - len)) _ _).
  rewrite <- (split2_data_at_Tarray_app len 521 Tsh tint)
    by (rewrite ?Zlength_map, ?Zlength_Zrepeat by lia; lia).
  forward_for_simple_bound len (EX i : Z,
    PROP ()
    LOCAL (temp _ret (Vint (Int.repr (wnaf_bits ds)));
           lvar _wnaf_tmp (tarray tint 521) v_wnaf_tmp; gvars gv; temp _wnaf wnaf;
           temp _len (Vint (Int.repr len)); temp _a a; temp _w (Vint (Int.repr w)))
    SEP (data_at Tsh (tarray tint 521)
           (map Vint (map Int.repr ds) ++ Zrepeat Vundef (521 - len)) v_wnaf_tmp;
         data_at shw (tarray tschar len)
           (map Vint (map Int.repr (sublist 0 i ds)) ++ Zrepeat Vundef (len - i)) wnaf;
         scalar_rep sha x a; sc_order_at gv)).
  { entailer!. rewrite data_at__tarray. apply derives_refl. }
  { assert (Hz : @Znth val Vundef i
                   (map Vint (map Int.repr ds) ++ Zrepeat Vundef (521 - len)) =
                 Vint (Int.repr (Znth i ds))).
    { rewrite app_Znth1 by (rewrite !Zlength_map; lia).
      change (@Znth val Vundef) with (@Znth val Inhabitant_val).
      rewrite !Znth_map by (rewrite ?Zlength_map; lia). reflexivity. }
    assert (Hd : -128 < Znth i ds < 128).
    { apply (wnaf_digit_small w); [lia|]. apply sublist.Forall_Znth; [lia | exact Hdig]. }
    forward.                                               (* wnaf_tmp[i] *)
    { rewrite Hz. entailer!. }
    rewrite Hz.
    forward.                                               (* wnaf[i] = (int8_t) wnaf_tmp[i] *)
    rewrite !sign_ext8_repr by lia.
    entailer!.
    rewrite (upd_Znth_copy Int.repr Vint Vundef ds (Zlength ds) i) by lia.
    apply derives_refl. }
  rewrite Z.sub_diag, (sublist_same 0 len ds) by lia.
  change (Zrepeat Vundef 0) with (@nil val). rewrite app_nil_r.
  (* by hand: Qed takes minutes if the return has to forget the contents of wnaf_tmp *)
  sep_apply (data_at_data_at_ Tsh (tarray tint 521)
               (map Vint (map Int.repr ds) ++ Zrepeat Vundef (521 - len)) v_wnaf_tmp).
  forward.
  Exists ds. entailer!.
Qed.
