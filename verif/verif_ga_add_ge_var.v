(** secp521r1_gej_add_ge_var: the sum of a point in Jacobian coordinates and a point in affine
    coordinates. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.group_tac.
Require Import fv521.ga_lemmas fv521.ga_tac.

Definition Gprog : funspecs := fe_specs ++ group_specs.

Lemma body_gej_add_ge_var_impl :
  semax_body Vprog Gprog f_secp521r1_gej_impl_add_ge_var gej_add_ge_var_impl_spec.
Proof.
  start_function.
  rename H1 into Hal. rename H2 into Hrz.
  assert_PROP (has_rzr = true -> isptr rzr) as Pz by (destruct has_rzr; entailer!).
  assert (Hsa : readable_share (if alias then shr else sha)) by (destruct alias; auto).
  unfold gej_rep. Intros.
  forward.
  destruct inf1.
  { (* a is infinity: the result is b *)
    forward_if; [|if_absurd].
    destruct has_rzr; [discriminate (Hrz eq_refl)|].
    assert (HP : forall P Q, gej_pt P X1 Y1 Z1 true -> ge_pt Q x2 y2 inf2 -> pt_odd P ->
                             gej_pt (pt_add P Q) x2 y2 1 inf2)
      by (intros P Q HP HQ _; exact (jac_add_ge_inf_l P Q X1 Y1 Z1 x2 y2 inf2 HP HQ)).
    assert (HZ : false = true -> feq 1 (Z1 * 0)) by discriminate.
    destruct alias.
    - rewrite (Hal eq_refl) in *. Intros. gej_fold r. sep_apply gej_rep_forget.
      forward_call (r, b, shr, shb, mx2, nx2, my2, ny2, x2, y2, inf2).
      sep_apply (gej_rep_m_weaken shr mx2 nx2 my2 ny2 1 true x2 y2 1 inf2 r); [lia .. |].
      forward. Exists x2 y2 1 inf2 0. entailer!.
    - Intros. gej_fold a.
      forward_call (r, b, shr, shb, mx2, nx2, my2, ny2, x2, y2, inf2).
      sep_apply (gej_rep_m_weaken shr mx2 nx2 my2 ny2 1 true x2 y2 1 inf2 r); [lia .. |].
      forward. Exists x2 y2 1 inf2 0. entailer!. }
  forward_if; [if_absurd|].
  unfold ge_rep_m. Intros.
  forward.
  destruct inf2.
  { (* b is infinity: the result is a *)
    forward_if; [|if_absurd].
    gej_fold a. ge_fold_m b.
    assert (HP : forall P Q, gej_pt P X1 Y1 Z1 false -> ge_pt Q x2 y2 true -> pt_odd P ->
                             gej_pt (pt_add P Q) X1 Y1 Z1 false)
      by (intros P Q HP HQ _; exact (jac_add_ge_inf_r P Q X1 Y1 Z1 x2 y2 false HP HQ)).
    assert (HZ : has_rzr = true -> feq Z1 (Z1 * 1)) by (intros _; ring).
    destruct has_rzr; [specialize (Pz eq_refl)|]; forward_if_seq; try if_absurd.
    - fe_call.
      forward_call (r, a, shr, sha, X1, Y1, Z1, false, alias).
      forward.
      sep_apply (fe_rep_not_normalized shz 1 true 1 rzr).
      sep_apply (fe_rep_weaken shz 1 6 false 1 rzr); [lia .. |].
      Exists X1 Y1 Z1 false 1. entailer!.
    - forward_call (r, a, shr, sha, X1, Y1, Z1, false, alias).
      forward. Exists X1 Y1 Z1 false 1. entailer!. }
  forward_if; [if_absurd|].
  repeat fe_step.
  destruct_zero_test _t'2 Hh.
  { (* the same x *)
    forward_if; [|if_absurd].
    repeat apply seq_assoc1. (* the call is the head of nested sequences *)
    fe_call.
    destruct_zero_test _t'1 Hi.
    - (* the same point: its double *)
      forward_if_seq; [|if_absurd].
      gej_fold a.
      forward_call (r, a, rzr, shr, sha, shz, X1, Y1, Z1, false, alias, has_rzr).
      Intros v. destruct v as [[[X3 Y3] Z3] zr]. simpl fst in *. simpl snd in *.
      assert (HP : forall P Q, gej_pt P X1 Y1 Z1 false -> ge_pt Q x2 y2 false -> pt_odd P ->
                               gej_pt (pt_add P Q) X3 Y3 Z3 false).
      { intros P Q HP HQ Ho.
        rewrite (jac_add_ge_double P Q X1 Y1 Z1 x2 y2 _ _ HP HQ Hh Hi) by ring. auto. }
      assert (HZ : has_rzr = true -> feq Z3 (Z1 * zr)) by auto.
      forget_local_fes. ge_fold_m b.
      destruct has_rzr.
      + sep_apply (fe_rep_weaken shz 1 6 false zr rzr); [lia .. |].
        forward. Exists X3 Y3 Z3 false zr. entailer!.
      + forward. Exists X3 Y3 Z3 false zr. entailer!.
    - (* opposite points: infinity *)
      forward_if_seq; [if_absurd|].
      assert (HP : forall P Q, gej_pt P X1 Y1 Z1 false -> ge_pt Q x2 y2 false -> pt_odd P ->
                               gej_pt (pt_add P Q) 0 0 0 true).
      { intros P Q HP HQ Ho.
        rewrite (jac_add_ge_opposite P Q X1 Y1 Z1 x2 y2 _ _ HP HQ Hh Hi) by ring.
        reflexivity. }
      assert (HZ : has_rzr = true -> feq 0 (Z1 * 0)) by (intros _; ring).
      forget_local_fes. ge_fold_m b.
      destruct has_rzr; [specialize (Pz eq_refl)|]; forward_if_seq; try if_absurd.
      + fe_call.
        sep_apply (fe_rep_not_normalized shz 0 true 0 rzr).
        sep_apply (fe_rep_weaken shz 0 6 false 0 rzr); [lia .. |].
        destruct alias.
        * rewrite (Hal eq_refl) in *. Intros. gej_fold r. sep_apply gej_rep_forget.
          forward_call (r, shr). forward. Exists 0 0 0 true 0. entailer!.
        * Intros. gej_fold a.
          forward_call (r, shr). forward. Exists 0 0 0 true 0. entailer!.
      + destruct alias.
        * rewrite (Hal eq_refl) in *. Intros. gej_fold r. sep_apply gej_rep_forget.
          forward_call (r, shr). forward. Exists 0 0 0 true 0. entailer!.
        * Intros. gej_fold a.
          forward_call (r, shr). forward. Exists 0 0 0 true 0. entailer!. }
  (* different x *)
  forward_if; [if_absurd|].
  lazymatch type of Hh with ~ feq ?h 0 =>
    assert (HZ : has_rzr = true -> feq (Z1 * h) (Z1 * h)) by (intros _; reflexivity)
  end.
  destruct alias;
    [ rewrite (Hal eq_refl) in *; clear Hal; Intros
    | rewrite (gej_uninit_eq shr r); unfold gej_uninit; Intros ].
  all: forward.
  all: destruct has_rzr; [specialize (Pz eq_refl)|]; forward_if_seq; try if_absurd.
  all: repeat fe_step.
  (* a is r in the first two cases *)
  all: let x3 := fe_val (offset_val 0 r) in
       let y3 := fe_val (offset_val 72 r) in
       let z3 := fe_val (offset_val 144 r) in
       let h := fe_val v_h in
       let i := fe_val v_i in
       assert (HP : forall P Q, gej_pt P X1 Y1 Z1 false -> ge_pt Q x2 y2 false -> pt_odd P ->
                                gej_pt (pt_add P Q) x3 y3 z3 false)
         by (intros P Q HP HQ _;
             apply (jac_add_ge_correct P Q X1 Y1 Z1 x2 y2 h i x3 y3 z3 HP HQ Hh); ring);
       forget_local_fes; gej_fold r; ge_fold_m b; try gej_fold a; Exists x3 y3 z3 false h.
  all: entailer!.
Qed.

(** The function that calls it. *)
Lemma body_gej_add_ge_var :
  semax_body Vprog Gprog f_secp521r1_gej_add_ge_var gej_add_ge_var_spec.
Proof.
  start_function.
  assert_PROP (isptr a /\ isptr r /\ isptr b) as Hp.
  { destruct alias; [rewrite (H1 eq_refl) | ]; entailer!. }
  destruct Hp as (Ha & Hr & Hb).
  assert_PROP (has_rzr = true -> isptr rzr) as Pz by (destruct has_rzr; entailer!).
  forward_call (a).
  forward_call (b).
  forward_call (r, a, b, rzr, shr, sha, shb, shz, X1, Y1, Z1, inf1,
                mx2, nx2, my2, ny2, x2, y2, inf2, alias, has_rzr).
  Intros v. destruct v as [[[[X3 Y3] Z3] inf3] zr]. simpl fst in *. simpl snd in *.
  forward_call (r).
  destruct has_rzr; [specialize (Pz eq_refl)|]; forward_if; try if_absurd.
  - forward_call (rzr); [last_call_frame .. |].
    Exists X3 Y3 Z3 inf3 zr. entailer!.
  - forward. Exists X3 Y3 Z3 inf3 zr. entailer!.
Qed.
