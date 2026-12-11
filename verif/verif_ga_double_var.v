(** secp521r1_gej_double_var: the doubling, with the special case of infinity. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.group_tac.
Require Import fv521.ga_lemmas fv521.ga_tac.

Definition Gprog : funspecs := fe_specs ++ group_specs.

Lemma body_gej_double_var_impl :
  semax_body Vprog Gprog f_secp521r1_gej_impl_double_var gej_double_var_impl_spec.
Proof.
  start_function.
  assert_PROP (has_rzr = true -> isptr rzr) as Pz by (destruct has_rzr; entailer!).
  assert (HP : inf = true ->
               forall P, gej_pt P X Y Zc inf -> pt_odd P -> gej_pt (pt_double P) 0 0 0 inf).
  { intros -> P HP _. exact (jac_double_inf P X Y Zc 0 0 0 HP). }
  assert (HZ : inf = true -> inf = false -> feq 0 (Zc * 1)) by (intros ->; discriminate).
  destruct alias.
  - rewrite (H eq_refl) in *. clear H.
    unfold gej_rep. Intros.
    forward.
    destruct inf.
    + (* infinity *)
      specialize (HP eq_refl). specialize (HZ eq_refl).
      forward_if; [|if_absurd].
      gej_fold r. sep_apply gej_rep_forget.
      forward_call (r, shr).
      destruct has_rzr; [specialize (Pz eq_refl)|]; forward_if_seq; try if_absurd.
      * fe_call. forward.
        sep_apply (fe_rep_not_normalized shz 1 true 1 rzr).
        Exists 0 0 0 1. entailer!.
      * forward. Exists 0 0 0 1. entailer!.
    + clear HP HZ.
      forward_if; [if_absurd|].
      destruct has_rzr; [specialize (Pz eq_refl)|]; forward_if_seq; try if_absurd.
      * fe_call. fe_call. gej_fold r.
        forward_call (r, r, shr, sha, X, Y, Zc, false, true); [last_call_frame .. |].
        Intros v. destruct v as [[X3 Y3] Z3]. simpl fst in *. simpl snd in *.
        assert (HZ : false = false -> feq Z3 (Zc * Y))
          by (intros _; match goal with E : feq Z3 _ |- _ => rewrite E end; ring).
        Exists X3 Y3 Z3 Y. entailer!.
      * gej_fold r.
        forward_call (r, r, shr, sha, X, Y, Zc, false, true); [last_call_frame .. |].
        Intros v. destruct v as [[X3 Y3] Z3]. simpl fst in *. simpl snd in *.
        assert (HZ : false = false -> feq Z3 (Zc * Y))
          by (intros _; match goal with E : feq Z3 _ |- _ => rewrite E end; ring).
        Exists X3 Y3 Z3 Y. entailer!.
  - clear H.
    unfold gej_rep. Intros.
    forward.
    destruct inf.
    + specialize (HP eq_refl). specialize (HZ eq_refl).
      forward_if; [|if_absurd].
      forward_call (r, shr).
      gej_fold a.
      destruct has_rzr; [specialize (Pz eq_refl)|]; forward_if_seq; try if_absurd.
      * fe_call. forward.
        sep_apply (fe_rep_not_normalized shz 1 true 1 rzr).
        Exists 0 0 0 1. entailer!.
      * forward. Exists 0 0 0 1. entailer!.
    + clear HP HZ.
      forward_if; [if_absurd|].
      destruct has_rzr; [specialize (Pz eq_refl)|]; forward_if_seq; try if_absurd.
      * fe_call. fe_call. gej_fold a.
        forward_call (r, a, shr, sha, X, Y, Zc, false, false); [last_call_frame .. |].
        Intros v. destruct v as [[X3 Y3] Z3]. simpl fst in *. simpl snd in *.
        assert (HZ : false = false -> feq Z3 (Zc * Y))
          by (intros _; match goal with E : feq Z3 _ |- _ => rewrite E end; ring).
        Exists X3 Y3 Z3 Y. entailer!.
      * gej_fold a.
        forward_call (r, a, shr, sha, X, Y, Zc, false, false); [last_call_frame .. |].
        Intros v. destruct v as [[X3 Y3] Z3]. simpl fst in *. simpl snd in *.
        assert (HZ : false = false -> feq Z3 (Zc * Y))
          by (intros _; match goal with E : feq Z3 _ |- _ => rewrite E end; ring).
        Exists X3 Y3 Z3 Y. entailer!.
Qed.

(** The function that calls it. *)
Lemma body_gej_double_var :
  semax_body Vprog Gprog f_secp521r1_gej_double_var gej_double_var_spec.
Proof.
  start_function.
  assert_PROP (isptr a /\ isptr r) as Hp.
  { destruct alias; [rewrite (H eq_refl) | ]; entailer!. }
  destruct Hp as [Ha Hr].
  assert_PROP (has_rzr = true -> isptr rzr) as Pz by (destruct has_rzr; entailer!).
  forward_call (a).
  forward_call (r, a, rzr, shr, sha, shz, X, Y, Zc, inf, alias, has_rzr).
  Intros v. destruct v as [[[X3 Y3] Z3] zr]. simpl fst in *. simpl snd in *.
  forward_call (r).
  destruct has_rzr; [specialize (Pz eq_refl)|]; forward_if; try if_absurd.
  - forward_call (rzr); [last_call_frame .. |].
    Exists X3 Y3 Z3 zr. entailer!.
  - forward. Exists X3 Y3 Z3 zr. entailer!.
Qed.
