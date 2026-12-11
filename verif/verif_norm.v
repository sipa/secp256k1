(** secp521r1_fe_impl_normalize satisfies its specification, given that of memcpy
    ([memcpy_memvals_spec] of by_memvals.v: memcpy copies memory values). *)
Require Import fv521.base fv521.spec_libc fv521.by_memvals fv521.spec_fe fv521.fe_lemmas.
Require Import fv521.norm_base fv521.norm_model fv521.norm_lemmas.

Definition Gprog : funspecs := [memcpy_memvals_spec] ++ fe_specs.

Lemma loop_state_is_u64 : forall n l, Forall is_u64 l -> Forall is_u64 (loop_state n l).
Proof. exact loop_state_range. Qed.

(** Computes the right-hand side of [H], an iteration of a loop on an array that is written
    out. *)
Ltac eval_loop H :=
  match type of H with
  | _ = ?t =>
      let e := eval cbv beta iota zeta
                 delta [loop_step nth Z.to_nat Pos.to_nat Pos.iter_op Nat.add N58] in t in
      change t with e in H
  end.

Lemma body_fe_normalize :
  semax_body Vprog Gprog f_secp521r1_fe_impl_normalize fe_normalize_spec.
Proof.
  start_function.
  unfold fe_rep. Intros l.
  rename H into Hmag, H0 into Hn, H1 into Hv.
  pose proof (fe_mag_is_u64 _ _ Hmag) as U.
  destruct (normalize_correct m x l Hmag Hv)
    as (a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & r0 & r1 & r2 & r3 & r4 & r5 & r6 & r7 & r8
        & f0 & f1 & f2 & f3 & f4 & f5 & f6 & f7 & f8
        & El & Hmodel & Ur & Hall & Hfinal & Hnorm & Hfv).
  subst l.
  change (Forall is_u64 [r0; r1; r2; r3; r4; r5; r6; r7; r8]) in Ur.
  assert_PROP (field_compatible t_fe [] r) as FC by (unfold fe_at; entailer!).
  rewrite fe_at_array by assumption.
  forward.
  assert (Hrsh : readable_share sh) by auto.
  assert_PROP (field_compatible (tarray tulong 9) [] v_t) as FCt by entailer!.
  assert_PROP (field_compatible (tarray tulong 9) [] r) as FCr by entailer!.
  (* memcpy(t, r->n, 72) *)
  sep_apply (memcpy_u64s_pre Tsh sh [a0; a1; a2; a3; a4; a5; a6; a7; a8] v_t r Hrsh).
  forward_call memcpy_spec_sub (v_t, r, Tsh, sh, [a0; a1; a2; a3; a4; a5; a6; a7; a8]).
  { split; [reflexivity | cbv; congruence]. }
  sep_apply (memcpy_u64s_post Tsh sh [a0; a1; a2; a3; a4; a5; a6; a7; a8] v_t r FCt FCr).
  change (Zlength [a0; a1; a2; a3; a4; a5; a6; a7; a8]) with 9.
  split_Forall. unfold u64s at 1; simpl map.
  do 6 fwda.
  (* The first loop *)
  set (L0 := [u64_add a0 (Z.shiftr a8 57); a1; a2; a3; a4; a5; a6; a7;
              Z.land a8 144115188075855871]).
  assert (UL0 : Forall is_u64 L0) by (repeat (apply Forall_cons; [solve_u64|]); apply Forall_nil).
  assert (Est8 : loop_state (Z.to_nat 8) L0 = [r0; r1; r2; r3; r4; r5; r6; r7; r8])
    by (rewrite <- Hmodel; reflexivity).
  assert (Eall8 : loop_all (Z.to_nat 8) L0 = all_model r0 r1 r2 r3 r4 r5 r6 r7)
    by (exact (loop_all_model _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ Hmodel)).
  change (data_at Tsh (tarray tulong 9) ?v v_t) with (data_at Tsh (tarray tulong 9) (u64s L0) v_t).
  forward_for_simple_bound 8 (EX i : Z,
    PROP ()
    LOCAL (temp _all (u64 (loop_all (Z.to_nat i) L0)); lvar _t (tarray tulong 9) v_t; temp _r r)
    SEP (data_at Tsh (tarray tulong 9) (u64s (loop_state (Z.to_nat i) L0)) v_t;
         data_at sh (tarray tulong 9) (u64s [a0; a1; a2; a3; a4; a5; a6; a7; a8]) r)).
  { change (Z.to_nat 0) with 0%nat. cbn [loop_all loop_state]. unfold N58. entailer!. }
  { (* iteration i *)
    pose proof (loop_all_succ i L0 ltac:(lia)) as Hall'.
    pose proof (loop_state_succ i L0 ltac:(lia)) as Hst'.
    assert (Hlen : Zlength (loop_state (Z.to_nat i) L0) = 9)
      by (rewrite loop_state_Zlength; reflexivity).
    pose proof (loop_state_is_u64 (Z.to_nat i) L0 UL0) as Hu.
    remember (loop_all (Z.to_nat i) L0) as al eqn:Eal in *.
    remember (loop_state (Z.to_nat i) L0) as st eqn:Est in *.
    clear Eal Est.
    destruct_list9 st. split_Forall.
    assert (Hcase : i = 0 \/ i = 1 \/ i = 2 \/ i = 3 \/ i = 4 \/ i = 5 \/ i = 6 \/ i = 7) by lia.
    unfold u64s at 1; simpl map.
    destruct Hcase as [-> | [-> | [-> | [-> | [-> | [-> | [-> | ->]]]]]]].
    all: eval_loop Hst'; eval_loop Hall'; do 7 fwda; rewrite Hst', Hall';
      unfold u64s; simpl map; entailer!. }
  rewrite Est8, Eall8. unfold u64s at 1; simpl map.
  do 3 fwda.
  rewrite signed_and_b2z. norm_eq64.
  rewrite ?eq64_u64 by first [assumption | exact Hall | apply is_u64_const; reflexivity].
  match goal with |- context [Z.lor (Z.shiftr r8 57) ?b] =>
    change (Z.lor (Z.shiftr r8 57) b) with (x_model r0 r1 r2 r3 r4 r5 r6 r7 r8) end.
  do 2 fwda.
  (* The second loop *)
  set (L1 := [u64_add r0 (x_model r0 r1 r2 r3 r4 r5 r6 r7 r8); r1; r2; r3; r4; r5; r6; r7; r8]).
  destruct (loop_state_final_pass _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ Hfinal)
    as (c8 & Ec & Hc8 & Ef8).
  change (loop_state 8 _) with (loop_state (Z.to_nat 8) L1) in Ec.
  unfold N57 in Ef8.
  assert (UL1 : Forall is_u64 L1) by (repeat (apply Forall_cons; [solve_u64|]); apply Forall_nil).
  change (data_at Tsh (tarray tulong 9) ?v v_t) with (data_at Tsh (tarray tulong 9) (u64s L1) v_t).
  forward_for_simple_bound 8 (EX i : Z,
    PROP ()
    LOCAL (lvar _t (tarray tulong 9) v_t; temp _r r)
    SEP (data_at Tsh (tarray tulong 9) (u64s (loop_state (Z.to_nat i) L1)) v_t;
         data_at sh (tarray tulong 9) (u64s [a0; a1; a2; a3; a4; a5; a6; a7; a8]) r)).
  { change (Z.to_nat 0) with 0%nat. cbn [loop_state]. entailer!. }
  { (* iteration i *)
    pose proof (loop_state_succ i L1 ltac:(lia)) as Hst'.
    assert (Hlen : Zlength (loop_state (Z.to_nat i) L1) = 9)
      by (rewrite loop_state_Zlength; reflexivity).
    pose proof (loop_state_is_u64 (Z.to_nat i) L1 UL1) as Hu.
    remember (loop_state (Z.to_nat i) L1) as st eqn:Est in *.
    clear Est.
    destruct_list9 st. split_Forall.
    assert (Hcase : i = 0 \/ i = 1 \/ i = 2 \/ i = 3 \/ i = 4 \/ i = 5 \/ i = 6 \/ i = 7) by lia.
    unfold u64s at 1; simpl map.
    destruct Hcase as [-> | [-> | [-> | [-> | [-> | [-> | [-> | ->]]]]]]].
    all: eval_loop Hst'; do 5 fwda; rewrite Hst'; unfold u64s; simpl map; entailer!. }
  rewrite Ec. unfold u64s at 1; simpl map.
  do 2 fwda.
  rewrite Ef8.
  (* memcpy(r->n, t, 72) *)
  change [u64 f0; u64 f1; u64 f2; u64 f3; u64 f4; u64 f5; u64 f6; u64 f7; u64 f8]
    with (u64s [f0; f1; f2; f3; f4; f5; f6; f7; f8]).
  sep_apply (data_at_data_at_ sh (tarray tulong 9) (u64s [a0; a1; a2; a3; a4; a5; a6; a7; a8]) r).
  sep_apply (memcpy_u64s_pre sh Tsh [f0; f1; f2; f3; f4; f5; f6; f7; f8] r v_t ltac:(auto)).
  forward_call memcpy_spec_sub (r, v_t, sh, Tsh, [f0; f1; f2; f3; f4; f5; f6; f7; f8]).
  { split; [reflexivity | cbv; congruence]. }
  sep_apply (memcpy_u64s_post sh Tsh [f0; f1; f2; f3; f4; f5; f6; f7; f8] r v_t FCr FCt).
  change (Zlength [f0; f1; f2; f3; f4; f5; f6; f7; f8]) with 9.
  pose proof (fe_norm_mag _ Hnorm) as Hfmag.
  assert (Efe : data_at sh (tarray tulong 9) (u64s [f0; f1; f2; f3; f4; f5; f6; f7; f8]) r =
                fe_at sh [f0; f1; f2; f3; f4; f5; f6; f7; f8] r)
    by (rewrite fe_at_array by assumption; reflexivity).
  rewrite Efe.
  sep_apply (fe_rep_intro sh 1 true x [f0; f1; f2; f3; f4; f5; f6; f7; f8] r Hfmag
               (fun _ => Hnorm) Hfv).
  entailer!.
Qed.
