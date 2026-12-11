(** secp521r1_ecmult_gen_gej (src/secp521r1/ecmult_gen_impl.h): the multiple gn G of the
    generator in constant time, with the signed-digit multi-comb of 11 blocks, 6 teeth and
    spacing 8.

    The function adds the scalar offset of the context to gn, which gives d, writes d as 17
    words of 32 bits into the array recoded, and then runs the comb on d: in the round
    comb_off = 7, ..., 0 it looks up one entry of every table, by the 6 bits of d that the
    teeth of the block select, and adds it to r; between two rounds it doubles r. In the end
    it adds the point ge_offset of the context. eg_model.v has the integers of this
    ([eg_acc d off blk] is the multiple of G/2 that r holds), eg_comb.v the points and the
    theorem that the result is gn G. Here the code is followed statement by statement. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.gb_spec.
Require Import fv521.gb_array fv521.spec_scalar fv521.sc_lemmas fv521.spec_ecmult fv521.ecm_lemmas.
Require Import fv521.cl_spec fv521.verif_gs_clear fv521.gs_storage fv521.group_tac fv521.gs_tac.
Require Import fv521.mem_bytes fv521.spec_ecmult_gen fv521.eg_bits fv521.eg_int fv521.eg_mem.

(** memset is the assumed specification of mem_bytes.v; the others are proved. *)
Definition Gprog : funspecs :=
  [mem_bytes.memset_spec; scalar_add_spec; scalar_get_bits_limb32_spec; scalar_clear_spec;
   rotr32_spec; ge_storage_cmov_spec; ge_from_storage_spec; fe_negate_spec; fe_cmov_spec;
   gej_set_ge_spec; gej_rescale_spec; gej_add_ge_spec; gej_double_spec; fe_clear_spec;
   ge_clear_spec; memclear_explicit_spec].

(** A conditional that sets a variable which the precondition does not have ([forward_if_add])
    or has ([forward_if_repl]): the postcondition is the precondition with that variable. *)
Ltac forward_if_add id v :=
  match goal with |- semax _ (PROPx ?P (LOCALx ?Q (SEPx ?R))) _ _ =>
    forward_if (PROPx P (LOCALx (temp id v :: Q) (SEPx R)))
  end.
Ltac repl_temp Q id v :=
  lazymatch Q with
  | temp id _ :: ?T => constr:(temp id v :: T)
  | ?h :: ?T => let T' := repl_temp T id v in constr:(h :: T')
  end.
Ltac forward_if_repl id v :=
  match goal with |- semax _ (PROPx ?P (LOCALx ?Q (SEPx ?R))) _ _ =>
    let Q' := repl_temp Q id v in forward_if (PROPx P (LOCALx Q' (SEPx R)))
  end.

(** The local variables and the arguments, which no statement changes. *)
Local Notation LV v_add v_neg v_adds v_d v_recoded gv ctx r gn :=
  (lvar _recoded (tarray tuint 17) v_recoded ::
   lvar _d (Tstruct _secp521r1_scalar noattr) v_d ::
   lvar _adds (Tstruct _secp521r1_ge_storage noattr) v_adds ::
   lvar _neg (Tstruct _secp521r1_fe noattr) v_neg ::
   lvar _add (Tstruct _secp521r1_ge noattr) v_add ::
   gvars gv :: temp _ecmult_gen_ctx ctx :: temp _r r :: temp _gn gn :: nil).

(** The memory that the loops of the comb read and do not change: the array recoded, the
    point ge_offset and the value proj_blind of the context, the table, and the constant 1.
    [FR] is memory that they do not use. *)
Local Notation CS FR shc ox oy pb ctx d l gv v_recoded :=
  (FRZL FR ::
   data_at Tsh (tarray tuint 17) (map Vint (map Int.repr (eg_recoded d 17))) v_recoded ::
   ge_rep shc ox oy false (offset_val 80 ctx) ::
   fe_rep shc 1 false pb (offset_val 232 ctx) ::
   elems 144 (ge_storage_at Ers) l (gv _secp521r1_ecmult_gen_prec_table) ::
   fe_one_rep gv :: nil).

Lemma body_ecmult_gen_gej :
  semax_body Vprog Gprog f_secp521r1_ecmult_gen_gej ecmult_gen_gej_spec.
Proof.
  start_function.
  unfold ecmult_gen_ctx_at, ecmult_gen_consts, ecmult_gen_table_at.
  Intros so ox oy pb l.
  rename H into FCctx. rename H0 into Hpb. rename H1 into Hctx. rename H2 into Htab.
  (* recoded = {0}; first = 1 *)
  do 17 forward.
  forward.
  match goal with |- context [data_at Tsh (tarray tuint 17) ?v v_recoded] =>
    change v with (map Vint (map Int.repr (Zrepeat 0 17))) end.
  (* memset(&adds, 0, sizeof(adds)) *)
  assert_PROP (field_compatible t_ge_storage [] v_adds) as FCadds by entailer!.
  sep_apply (ge_storage_memory_block Tsh v_adds).
  forward_call (v_adds, Tsh, 0, 144).
  sep_apply (zeros_ge_storage_rep Tsh v_adds); [auto|].
  (* d = scalar_offset + gn *)
  forward_call (v_d, offset_val 8 ctx, gn, Tsh, shc, shn, so, x, AliasNone, gv).
  { unfold sc_args. cancel. }
  cbn [sc_result]. Intros.
  set (d := (so + x) mod n521).
  assert (Hd : 0 <= d < n521) by (apply Z.mod_pos_bound, n521_pos).
  (* recoded = the words of d *)
  freeze FR0 := - (data_at Tsh (tarray tuint 17) _ v_recoded) (scalar_rep Tsh d v_d).
  forward.
  forward_loop
    (EX i : Z,
     PROP (0 <= i <= 17)
     (LOCALx (temp _i (Vint (Int.repr i)) :: temp _first (Vint (Int.repr 1)) ::
              LV v_add v_neg v_adds v_d v_recoded gv ctx r gn)
     (SEPx [FRZL FR0;
            data_at Tsh (tarray tuint 17) (map Vint (map Int.repr (eg_recoded d i))) v_recoded;
            scalar_rep Tsh d v_d])))%assert
    continue:
    (EX i : Z,
     PROP (0 <= i < 17)
     (LOCALx (temp _i (Vint (Int.repr i)) :: temp _first (Vint (Int.repr 1)) ::
              LV v_add v_neg v_adds v_d v_recoded gv ctx r gn)
     (SEPx [FRZL FR0;
            data_at Tsh (tarray tuint 17) (map Vint (map Int.repr (eg_recoded d (i + 1))))
              v_recoded;
            scalar_rep Tsh d v_d])))%assert
    break:
    (PROP ()
     (LOCALx (temp _first (Vint (Int.repr 1)) ::
              LV v_add v_neg v_adds v_d v_recoded gv ctx r gn)
     (SEPx [FRZL FR0;
            data_at Tsh (tarray tuint 17) (map Vint (map Int.repr (eg_recoded d 17))) v_recoded;
            scalar_rep Tsh d v_d])))%assert.
  { Exists 0. entailer!. }
  { Intros i.
    (* i < 17 && i < 17 *)
    forward_if_add _t'1 (Vint (Int.repr (if i <? 17 then 1 else 0))).
    { forward. entailer!.
      match goal with |- context [Int.lt _ ?b] => change b with (Int.repr 17) end.
      match goal with Hlt : i < _ |- _ => change (i < 17) in Hlt end.
      unfold Int.lt. rewrite !Int.signed_repr by rep_lia.
      destruct (zlt i 17), (Z.ltb_spec i 17); try lia. reflexivity. }
    { forward. entailer!.
      match goal with Hge : i >= _ |- _ => change (i >= 17) in Hge end.
      destruct (Z.ltb_spec i 17); [lia | reflexivity]. }
    forward_if (i < 17).
    { forward. entailer!.
      match goal with Hz : _ <> 0 |- _ => revert Hz end.
      destruct (Z.ltb_spec i 17); [intros; assumption | intro Hz; contradiction Hz; reflexivity]. }
    { forward.
      assert (i = 17) as ->.
      { match goal with Hz : Int.repr _ = Int.zero |- _ => revert Hz end.
        destruct (Z.ltb_spec i 17); [|lia].
        intro Hz. apply repr_inj_unsigned in Hz; rep_lia. }
      entailer!. }
    Intros.
    (* count = 521 - 32 * i, at most 32 *)
    forward.
    forward_if_repl _count (Vint (Int.repr (eg_count i))).
    { forward. entailer!. do 2 f_equal. unfold eg_count. destruct (Z.ltb_spec i 16); lia. }
    { forward. entailer!. do 2 f_equal. unfold eg_count. destruct (Z.ltb_spec i 16); lia. }
    (* recoded[i] = secp521r1_scalar_get_bits_limb32(&d, 32 * i, count) *)
    pose proof (eg_count_args i ltac:(lia)) as (Ha1 & Ha2 & Ha3 & Ha4).
    forward_call (v_d, Tsh, d, 32 * i, eg_count i).
    rewrite (eg_count_word d i Hd) by lia.
    forward.
    rewrite !upd_Znth_map. rewrite eg_recoded_step by lia.
    Exists i. entailer!. }
  { Intros i. forward. Exists (i + 1). entailer!. }
  thaw FR0.
  (* secp521r1_scalar_clear(&d) *)
  sep_apply (scalar_rep_data_at_ Tsh d v_d).
  forward_call (v_d, Tsh).
  (* comb_off = 7 *)
  forward.
  unfold ge_storage_array. Intros.
  match goal with Hf : field_compatible (tarray t_ge_storage _) [] _ |- _ =>
    rename Hf into FCtab end.
  destruct Htab as [Hlen Htab]. rewrite Hlen in FCtab.
  assert (Ptab : isptr (gv _secp521r1_ecmult_gen_prec_table)) by (destruct FCtab; assumption).
  change (ge_storage_rep Tsh 0 0 v_adds) with (ge_storage_at Tsh (0, 0) v_adds).
  sep_apply (ge_storage_any_intro Tsh (0, 0) v_adds).
  (* The comb: the loop over comb_off = 7, ..., 0. *)
  freeze FR := (scalar_rep shc so _) (scalar_rep shn x gn) (sc_order_at gv)
                 (field_at shc _ _ _ ctx) (spacer shc 4 8 ctx) (modinfo_fe_at gv)
                 (data_at_ Tsh t_scalar v_d).
  forward_loop
    (EX off : Z,
     PROP (0 <= off <= 7)
     (LOCALx (temp _comb_off (Vint (Int.repr off)) :: temp _first (bool_int (eg_first off 0)) ::
              LV v_add v_neg v_adds v_d v_recoded gv ctx r gn)
     (SEPx (eg_r_at shr d off 0 r :: ge_storage_any Tsh v_adds ::
            data_at_ Tsh t_fe v_neg :: data_at_ Tsh t_ge v_add ::
            CS FR shc ox oy pb ctx d l gv v_recoded))))%assert
    break:
    (PROP ()
     (LOCALx (LV v_add v_neg v_adds v_d v_recoded gv ctx r gn)
     (SEPx (gej_is shr (pt_mul (eg_acc d 0 11) eg_H) r :: ge_storage_any Tsh v_adds ::
            data_at_ Tsh t_fe v_neg :: data_at_ Tsh t_ge v_add ::
            CS FR shc ox oy pb ctx d l gv v_recoded))))%assert.
  { Exists 7. unfold eg_r_at. rewrite eg_first_start. entailer!. }
  { Intros off. rename H into Hoff.
    (* bit_pos = comb_off, and the loop over the blocks *)
    forward.
    forward_for_simple_bound 11
      (EX blk : Z,
       PROP ()
       (LOCALx (temp _bit_pos (Vint (Int.repr (eg_pos blk 0 off))) ::
                temp _comb_off (Vint (Int.repr off)) ::
                temp _first (bool_int (eg_first off blk)) ::
                LV v_add v_neg v_adds v_d v_recoded gv ctx r gn)
       (SEPx (eg_r_at shr d off blk r :: ge_storage_any Tsh v_adds ::
              data_at_ Tsh t_fe v_neg :: data_at_ Tsh t_ge v_add ::
              CS FR shc ox oy pb ctx d l gv v_recoded))))%assert.
    { entailer!. }
    { rename i into blk. rename H into Hblk.
      (* bits = 0, and the loop over the teeth: bits gets the 6 bits of d for this block *)
      forward.
      forward_for_simple_bound 6
        (EX tooth : Z, EX bits : Z,
         PROP (0 <= bits < 2 ^ 32; bits mod 2 ^ tooth = eg_gather d blk off tooth)
         (LOCALx (temp _bits (Vint (Int.repr bits)) ::
                  temp _bit_pos (Vint (Int.repr (eg_pos blk tooth off))) ::
                  temp _block (Vint (Int.repr blk)) ::
                  temp _comb_off (Vint (Int.repr off)) ::
                  temp _first (bool_int (eg_first off blk)) ::
                  LV v_add v_neg v_adds v_d v_recoded gv ctx r gn)
         (SEPx (eg_r_at shr d off blk r :: ge_storage_any Tsh v_adds ::
                data_at_ Tsh t_fe v_neg :: data_at_ Tsh t_ge v_add ::
                CS FR shc ox oy pb ctx d l gv v_recoded))))%assert.
      { Exists 0. entailer!. rewrite eg_gather_0. reflexivity. }
      { rename i into tooth. rename H into Htooth. Intros. rename H into Hbits.
        rename H0 into Hgather.
        set (pos := eg_pos blk tooth off).
        assert (Hpos : 0 <= pos < 528) by (apply eg_pos_range; lia).
        pose proof (eg_pos_word pos Hpos) as Hw.
        pose proof (eg_pos_shru pos Hpos) as Hshru.
        (* bitdata = secp256k1_rotr32(recoded[bit_pos >> 5], bit_pos & 0x1f) *)
        assert (Hidx : 0 <= Int.unsigned (Int.shru (Int.repr pos) (Int.repr 5)) <
                       Zlength (map Int.repr (eg_recoded d 17))).
        { rewrite Hshru, Int.unsigned_repr by rep_lia.
          rewrite Zlength_map, eg_recoded_Zlength. exact Hw. }
        forward.
        rewrite Hshru, Int.unsigned_repr by rep_lia. rewrite eg_recoded_Znth by lia.
        forward_call (eg_word d (Z.shiftr pos 5), Z.land pos 31).
        { split; [apply eg_word_range|].
          pose proof (eg_pos_bit pos). change (2 ^ 32) with 4294967296. lia. }
        fold (eg_bitdata d pos).
        pose proof (eg_bitdata_range d pos) as Hbd.
        forward.
        (* bits &= ~(1 << tooth); bits ^= bitdata << tooth; bit_pos += 8 *)
        forward.
        { entailer!. change (Int.unsigned Int.iwordsize) with 32. lia. }
        forward.
        forward.
        { entailer!. change (Int.unsigned Int.iwordsize) with 32. lia. }
        forward.
        Exists (eg_bits_next bits (eg_bitdata d pos) tooth).
        entailer!.
        split; [apply eg_bits_next_range; exact Hbits|].
        split; [apply eg_bits_next_gather; [lia | lia | lia | exact Hgather]|].
        split.
        - rewrite eg_bits_next_int by lia. reflexivity.
        - rewrite eg_pos_tooth. fold pos.
          match goal with |- context [Int.add (Int.repr pos) ?c] =>
            change c with (Int.repr 8) end.
          rewrite add_repr. reflexivity. }
      Intros bits. rename H into Hbits. rename H0 into Hgather.
      (* sign = (bits >> 5) & 1; abs = (bits ^ -sign) & 31 *)
      forward.
      forward.
      change (Int.sub (Int.repr 6) (Int.repr 1)) with (Int.repr 5).
      change (Int.sub (Int.shl (Int.repr 1) (Int.repr 5)) (Int.repr 1)) with (Int.repr 31).
      rewrite (eg_sign_int bits Hbits).
      set (sign := Z.land (Z.shiftr bits 5) 1).
      rewrite (eg_abs_int bits sign).
      set (abs := Z.land (Z.lxor bits ((- sign) mod 2 ^ 32)) 31).
      destruct (eg_lookup d blk off bits sign abs Hbits Hgather eq_refl eq_refl)
        as (Hsign & Habs & Hentry).
      (* The loop over the entries of the table of the block: adds = table[block][abs]. *)
      unfold ge_storage_any. Intros c.
      forward_for_simple_bound 32
        (EX index : Z,
         PROP ()
         (LOCALx (temp _abs (Vint (Int.repr abs)) :: temp _sign (Vint (Int.repr sign)) ::
                  temp _bit_pos (Vint (Int.repr (eg_pos blk 6 off))) ::
                  temp _block (Vint (Int.repr blk)) ::
                  temp _comb_off (Vint (Int.repr off)) ::
                  temp _first (bool_int (eg_first off blk)) ::
                  LV v_add v_neg v_adds v_d v_recoded gv ctx r gn)
         (SEPx (eg_r_at shr d off blk r ::
                ge_storage_at Tsh (eg_adds l blk abs c index) v_adds ::
                data_at_ Tsh t_fe v_neg :: data_at_ Tsh t_ge v_add ::
                CS FR shc ox oy pb ctx d l gv v_recoded))))%assert.
      { entailer!. rewrite eg_adds_0 by lia. cancel. }
      { rename i into index. rename H into Hindex.
        rewrite (eg_table_take l (gv _secp521r1_ecmult_gen_prec_table) (32 * blk + index))
          by (auto; lia).
        unfold ge_storage_at at 1.
        Intros.
        forward_call (v_adds,
                 offset_val (144 * (32 * blk + index)) (gv _secp521r1_ecmult_gen_prec_table),
                 Tsh, Ers, fst (eg_adds l blk abs c index), snd (eg_adds l blk abs c index),
                 fst (Znth (32 * blk + index) l), snd (Znth (32 * blk + index) l),
                 index =? abs).
        { entailer!. apply eg_cmov_params; assumption. }
        rewrite eg_adds_step_fst, eg_adds_step_snd.
        rewrite (eg_table_take l (gv _secp521r1_ecmult_gen_prec_table) (32 * blk + index))
          by (auto; lia).
        unfold ge_storage_at. entailer!. }
      rewrite eg_adds_32 by lia.
      pose proof (Htab blk abs Hblk Habs) as Hpt.
      set (ex := fst (Znth (32 * blk + abs) l)) in *.
      set (ey := snd (Znth (32 * blk + abs) l)) in *.
      unfold ge_storage_at at 1. fold ex ey.
      (* secp521r1_ge_from_storage(&add, &adds) *)
      forward_call (v_add, v_adds, Tsh, Tsh, ex, ey).
      rewrite (ge_rep_m_eq Tsh 1 true 1 true ex ey false v_add). Intros.
      (* secp521r1_fe_negate(&neg, &add.y, 1); secp521r1_fe_cmov(&add.y, &neg, sign) *)
      fe_step.
      rewrite (eg_sign_bool_int sign Hsign).
      fe_step.
      ge_fold_m v_add.
      change (andb true false) with false.
      set (y2 := if sign =? 1 then - ey else ey).
      assert (Hge : ge_pt (pt_mul (eg_entry blk (eg_gather d blk off 6)) eg_H) ex y2 false).
      { apply (eg_ge_lookup d blk off (sign =? 1) abs ex ey);
          [exact Hpt | exact Hentry | reflexivity]. }
      (* The first entry is copied to r and rescaled, the others are added. *)
      forward_if
        (PROP ()
         (LOCALx (temp _bit_pos (Vint (Int.repr (eg_pos blk 6 off))) ::
                  temp _block (Vint (Int.repr blk)) ::
                  temp _comb_off (Vint (Int.repr off)) ::
                  temp _first (Vint (Int.repr 0)) ::
                  LV v_add v_neg v_adds v_d v_recoded gv ctx r gn)
         (SEPx (gej_is shr (pt_mul (eg_acc d off (blk + 1)) eg_H) r ::
                ge_storage_rep Tsh ex ey v_adds :: fe_rep Tsh 2 false (- ey) v_neg ::
                ge_rep_m Tsh 1 true 2 false ex y2 false v_add ::
                CS FR shc ox oy pb ctx d l gv v_recoded)))).
      { assert (Hf : eg_first off blk = true).
        { match goal with Hz : _ <> 0 |- _ => revert Hz end.
          destruct (eg_first off blk); [reflexivity | intro Hz; contradiction Hz; reflexivity]. }
        destruct (eg_first_true off blk Hf) as [Eoff Eblk]. subst off blk.
        unfold eg_r_at. rewrite eg_first_start.
        forward_call (r, v_add, shr, Tsh, 1, true, 2, false, ex, y2, false).
        sep_apply (gej_rep_m_weaken shr 1 true 2 false 1 true ex y2 1 false r); [lia .. |].
        forward_call (r, offset_val 232 ctx, shr, shc, ex, y2, 1, false, 1, false, pb).
        Intros vret. destruct vret as [[X' Y'] Z']. cbn [fst snd] in *.
        forward.
        sep_apply (gej_is_intro shr (pt_mul (eg_acc d 7 1) eg_H) X' Y' Z' false r).
        { apply (eg_gej_first d ex y2 pb); assumption. }
        entailer!. }
      { assert (Hf : eg_first off blk = false).
        { match goal with Hz : Int.repr _ = Int.zero |- _ => revert Hz end.
          destruct (eg_first off blk); [|reflexivity].
          intro Hz. apply repr_inj_unsigned in Hz; rep_lia. }
        unfold eg_r_at. rewrite Hf.
        unfold gej_is. Intros cc. destruct cc as [[[X1 Y1] Z1] inf1]. cbn [gej_at].
        match goal with Hc : gej_pt_of _ _ |- _ =>
          cbn [gej_pt_of] in Hc; rename Hc into HP end.
        forward_call (r, r, v_add, shr, shr, Tsh, X1, Y1, Z1, inf1, 1, true, 2, false, ex, y2,
                      true, gv).
        { cancel. }
        Intros vret. destruct vret as [[[X3 Y3] Z3] inf3]. cbn [fst snd] in *.
        sep_apply (gej_is_intro shr (pt_mul (eg_acc d off (blk + 1)) eg_H) X3 Y3 Z3 inf3 r).
        { apply (eg_gej_add d off blk X1 Y1 Z1 inf1 ex y2);
            [lia | exact HP | exact Hge | assumption]. }
        entailer!. }
      (* The invariant of the loop over the blocks, for the next block. *)
      rewrite eg_pos_block. unfold eg_r_at. rewrite (eg_first_block off (blk + 1)) by lia.
      sep_apply (fe_rep_forget Tsh 2 false (- ey) v_neg).
      sep_apply (ge_rep_m_forget Tsh 1 true 2 false ex y2 false v_add).
      change (ge_storage_rep Tsh ex ey v_adds) with (ge_storage_at Tsh (ex, ey) v_adds).
      sep_apply (ge_storage_any_intro Tsh (ex, ey) v_adds).
      entailer!. }
    (* if (comb_off-- == 0) break; secp521r1_gej_double(r, r) *)
    unfold eg_r_at. rewrite !(eg_first_block off 11) by lia.
    forward.
    forward.
    forward_if (0 < off).
    { forward. entailer!. }
    { forward. entailer!. }
    Intros.
    unfold gej_is. Intros cc. destruct cc as [[[X1 Y1] Z1] inf1]. cbn [gej_at].
    match goal with Hc : gej_pt_of _ _ |- _ =>
      cbn [gej_pt_of] in Hc; rename Hc into HP end.
    forward_call (r, r, shr, shr, X1, Y1, Z1, inf1, true).
    { cancel. }
    Intros vret. destruct vret as [[X3 Y3] Z3]. cbn [fst snd] in *.
    Exists (off - 1).
    unfold eg_r_at. rewrite !(eg_first_off (off - 1) 0) by lia.
    sep_apply (gej_is_intro shr (pt_mul (eg_acc d (off - 1) 0) eg_H) X3 Y3 Z3 inf1 r).
    { apply (eg_gej_double d off X1 Y1 Z1 inf1); [lia | exact HP | assumption]. }
    entailer!. }
  (* secp521r1_gej_add_ge(r, r, &ecmult_gen_ctx->ge_offset) *)
  unfold gej_is. Intros cc. destruct cc as [[[X1 Y1] Z1] inf1]. cbn [gej_at].
  match goal with Hc : gej_pt_of _ _ |- _ =>
    cbn [gej_pt_of] in Hc; rename Hc into HP end.
  rewrite (ge_rep_eq_m shc ox oy false (offset_val 80 ctx)).
  forward_call (r, r, offset_val 80 ctx, shr, shr, shc, X1, Y1, Z1, inf1, 4, false, 3, false,
                ox, oy, true, gv).
  { cancel. }
  Intros vret. destruct vret as [[[X3 Y3] Z3] inf3]. cbn [fst snd] in *.
  assert (HR : gej_pt (pt_mul x G521) X3 Y3 Z3 inf3).
  { destruct Hctx as [b Hb].
    apply (eg_gej_final x b so ox oy d X1 Y1 Z1 inf1); [exact Hb | reflexivity | exact HP|].
    assumption. }
  sep_apply (gej_is_intro shr (pt_mul x G521) X3 Y3 Z3 inf3 r HR).
  (* neg, add, adds and recoded are cleared *)
  forward_call (v_neg, Tsh).
  forward_call (v_add, Tsh).
  unfold ge_storage_any. Intros c.
  change (ge_storage_at Tsh c v_adds) with (ge_storage_rep Tsh (fst c) (snd c) v_adds).
  sep_apply (ge_storage_rep_forget Tsh (fst c) (snd c) v_adds).
  rewrite <- (memory_block_data_at_ Tsh t_ge_storage v_adds FCadds).
  forward_call (v_adds, sizeof t_ge_storage, Tsh).
  rewrite (memory_block_data_at_ Tsh t_ge_storage v_adds FCadds).
  assert_PROP (field_compatible (tarray tuint 17) [] v_recoded) as FCrec by entailer!.
  sep_apply (data_at_data_at_ Tsh (tarray tuint 17)
               (map Vint (map Int.repr (eg_recoded d 17))) v_recoded).
  rewrite <- (memory_block_data_at_ Tsh (tarray tuint 17) v_recoded FCrec).
  forward_call (v_recoded, sizeof (tarray tuint 17), Tsh).
  { change (sizeof (tarray tuint 17)) with 68. rep_lia. }
  rewrite (memory_block_data_at_ Tsh (tarray tuint 17) v_recoded FCrec).
  (* The context and the constants as in the postcondition. *)
  thaw FR.
  rewrite <- (ge_rep_eq_m shc ox oy false (offset_val 80 ctx)).
  sep_apply (ecmult_gen_ctx_at_intro shc so ox oy pb ctx FCctx Hpb Hctx).
  sep_apply (ecmult_gen_table_at_intro gv l Hlen Htab FCtab).
  unfold ecmult_gen_consts.
  entailer!.
Qed.
