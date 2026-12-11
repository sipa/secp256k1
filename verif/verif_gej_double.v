(** secp521r1_gej_double: the doubling of a point in Jacobian coordinates. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.group_tac.

Definition Gprog : funspecs := fe_specs ++ group_specs.

Lemma body_gej_double_impl :
  semax_body Vprog Gprog f_secp521r1_gej_impl_double gej_double_impl_spec.
Proof.
  start_function.
  destruct alias.
  - rewrite (H eq_refl) in *. clear H.
    unfold gej_rep. Intros.
    do 2 forward.
    repeat fe_step.
    let x3 := fe_val (offset_val 0 r) in
    let y3 := fe_val (offset_val 72 r) in
    let z3 := fe_val (offset_val 144 r) in
    let l := fe_val v_l in
    assert (HP : forall P, gej_pt P X Y Zc inf -> pt_odd P -> gej_pt (pt_double P) x3 y3 z3 inf)
      by (intros P HP Ho; apply (jac_double_correct P X Y Zc inf l x3 y3 z3 HP Ho); ring);
    assert (HZ : feq z3 (Y * Zc)) by ring;
    forget_local_fes; gej_fold r; Exists x3 y3 z3.
    entailer!.
  - rewrite gej_uninit_eq. unfold gej_uninit, gej_rep. Intros.
    do 2 forward.
    repeat fe_step.
    let x3 := fe_val (offset_val 0 r) in
    let y3 := fe_val (offset_val 72 r) in
    let z3 := fe_val (offset_val 144 r) in
    let l := fe_val v_l in
    assert (HP : forall P, gej_pt P X Y Zc inf -> pt_odd P -> gej_pt (pt_double P) x3 y3 z3 inf)
      by (intros P HP Ho; apply (jac_double_correct P X Y Zc inf l x3 y3 z3 HP Ho); ring);
    assert (HZ : feq z3 (Y * Zc)) by ring;
    forget_local_fes; gej_fold r; gej_fold a; Exists x3 y3 z3.
    entailer!.
Qed.

(** The function that calls it. *)
Lemma body_gej_double : semax_body Vprog Gprog f_secp521r1_gej_double gej_double_spec.
Proof.
  start_function.
  assert_PROP (isptr a /\ isptr r) as Hp.
  { destruct alias; [rewrite (H eq_refl) | ]; entailer!. }
  destruct Hp as [Ha Hr].
  forward_call (a).
  forward_call (r, a, shr, sha, X, Y, Zc, inf, alias).
  Intros v. destruct v as [[X3 Y3] Z3]. simpl fst in *. simpl snd in *.
  forward_call (r).
  Exists X3 Y3 Z3. entailer!.
Qed.
