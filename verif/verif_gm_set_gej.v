(** secp521r1_ge_set_gej and secp521r1_ge_set_gej_var: Jacobian to affine coordinates. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.group_tac.
Require Import fv521.gm_lemmas.

(** [ring] must not unfold these (see gm_lemmas.v). *)
Opaque finv fsqrt.

Definition Gprog : funspecs := fe_specs ++ group_specs.

Lemma body_ge_set_gej_impl :
  semax_body Vprog Gprog f_secp521r1_ge_impl_set_gej ge_set_gej_impl_spec.
Proof.
  start_function.
  assert (Hsha : readable_share sha) by (apply writable_readable_share; assumption).
  rewrite ge_uninit_eq. unfold ge_uninit, gej_rep. Intros.
  do 2 forward.
  forward_call (offset_val 144 a, offset_val 144 a, sha, sha, 1, false, Zc, true, gv);
      [ fe_side .. | ].
  repeat fe_step.
  let x := fe_val (offset_val 0 r) in
  let y := fe_val (offset_val 72 r) in
  assert (HP : forall P, gej_pt P X Y Zc inf -> ge_pt P x y inf /\ gej_pt P x y 1 inf)
    by (intros P HP; apply (jac_to_affine P X Y Zc inf x y HP); ring);
  forget_local_fes; ge_fold_m r; gej_fold a; Exists x y x y 1.
  entailer!.
Qed.

Lemma body_ge_set_gej : semax_body Vprog Gprog f_secp521r1_ge_set_gej ge_set_gej_spec.
Proof.
  start_function.
  assert_PROP (isptr a /\ isptr r) as Hp by entailer!.
  destruct Hp as [Ha Hr].
  forward_call (a).
  forward_call (r, a, shr, sha, X, Y, Zc, inf, gv).
  Intros v. destruct v as [[[[x y] X'] Y'] Z']. simpl fst in *. simpl snd in *.
  forward_call (a).
  forward_call (r).
  Exists x y X' Y' Z'. entailer!.
Qed.

Lemma body_ge_set_gej_var_impl :
  semax_body Vprog Gprog f_secp521r1_ge_impl_set_gej_var ge_set_gej_var_impl_spec.
Proof.
  start_function.
  assert (Hsha : readable_share sha) by (apply writable_readable_share; assumption).
  forward_call (a, sha, X, Y, Zc, inf).
  destruct inf.
  - forward_if; [|discriminate].
    forward_call (r, shr).
    sep_apply (ge_rep_m_mono shr 0 true 0 true 1 false 1 false 0 0 true r);
      [ first [lia | discriminate] .. | ].
    forward.
    assert (HP : forall P, gej_pt P X Y Zc true -> ge_pt P 0 0 true /\ gej_pt P X Y Zc true)
      by (intros P HP; exact (gej_pt_inf_true P X Y Zc X Y Zc HP)).
    Exists 0 0 X Y Zc.
    entailer!.
  - forward_if; [contradiction|].
    forward.
    unfold gej_rep. Intros.
    forward_call (offset_val 144 a, offset_val 144 a, sha, sha, 1, false, Zc, true, gv);
      [ fe_side .. | ].
    repeat fe_step.
    let x := fe_val (offset_val 0 a) in
    let y := fe_val (offset_val 72 a) in
    forward_call (r, offset_val 0 a, offset_val 72 a, shr, sha, sha, 1, false, x, 1, false, y);
    assert (HP : forall P, gej_pt P X Y Zc false -> ge_pt P x y false /\ gej_pt P x y 1 false)
      by (intros P HP; apply (jac_to_affine P X Y Zc false x y HP); ring);
    forget_local_fes; gej_fold a; Exists x y x y 1.
    entailer!.
Qed.

Lemma body_ge_set_gej_var :
  semax_body Vprog Gprog f_secp521r1_ge_set_gej_var ge_set_gej_var_spec.
Proof.
  start_function.
  assert_PROP (isptr a /\ isptr r) as Hp by entailer!.
  destruct Hp as [Ha Hr].
  forward_call (a).
  forward_call (r, a, shr, sha, X, Y, Zc, inf, gv).
  Intros v. destruct v as [[[[x y] X'] Y'] Z']. simpl fst in *. simpl snd in *.
  forward_call (a).
  forward_call (r).
  Exists x y X' Y' Z'. entailer!.
Qed.
