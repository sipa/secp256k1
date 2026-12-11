(** secp521r1_ge_set_xy, secp521r1_ge_is_infinity, secp521r1_gej_is_infinity,
    secp521r1_gej_set_ge, and the functions that do their work. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.group_tac fv521.gs_tac.

Definition Gprog : funspecs := fe_specs ++ group_specs.

Lemma body_ge_set_xy_impl :
  semax_body Vprog Gprog f_secp521r1_ge_impl_set_xy ge_set_xy_impl_spec.
Proof.
  start_function.
  rewrite ge_uninit_eq. unfold ge_uninit. Intros.
  repeat gs_step.
  ge_fold_m r.
  entailer!.
Qed.

Lemma body_ge_set_xy : semax_body Vprog Gprog f_secp521r1_ge_set_xy ge_set_xy_spec.
Proof.
  start_function.
  assert_PROP (isptr r) as Hr by entailer!.
  forward_call (x).
  forward_call (y).
  forward_call (r, x, y, shr, shx, shy, mx, nx, vx, my, ny, vy).
  forward_call (r).
  entailer!.
Qed.

Lemma body_ge_is_infinity_impl :
  semax_body Vprog Gprog f_secp521r1_ge_impl_is_infinity ge_is_infinity_impl_spec.
Proof.
  start_function.
  unfold ge_rep_m. Intros.
  forward.
  ge_fold_m a.
  forward.
Qed.

Lemma body_ge_is_infinity :
  semax_body Vprog Gprog f_secp521r1_ge_is_infinity ge_is_infinity_spec.
Proof.
  start_function.
  assert_PROP (isptr a) as Ha by entailer!.
  forward_call (a).
  forward_call (a, sh, mx, nx, my, ny, x, y, inf).
  forward.
Qed.

Lemma body_gej_is_infinity_impl :
  semax_body Vprog Gprog f_secp521r1_gej_impl_is_infinity gej_is_infinity_impl_spec.
Proof.
  start_function.
  unfold gej_rep. Intros.
  forward.
  gej_fold a.
  forward.
Qed.

Lemma body_gej_is_infinity :
  semax_body Vprog Gprog f_secp521r1_gej_is_infinity gej_is_infinity_spec.
Proof.
  start_function.
  assert_PROP (isptr a) as Ha by entailer!.
  forward_call (a).
  forward_call (a, sh, X, Y, Zc, inf).
  forward.
Qed.

Lemma body_gej_set_ge_impl :
  semax_body Vprog Gprog f_secp521r1_gej_impl_set_ge gej_set_ge_impl_spec.
Proof.
  start_function.
  rewrite gej_uninit_eq. unfold gej_uninit, ge_rep_m. Intros.
  repeat gs_step.
  gej_fold_m r. ge_fold_m a.
  entailer!.
Qed.

Lemma body_gej_set_ge : semax_body Vprog Gprog f_secp521r1_gej_set_ge gej_set_ge_spec.
Proof.
  start_function.
  assert_PROP (isptr r /\ isptr a) as Hp by entailer!.
  destruct Hp as [Hr Ha].
  forward_call (a).
  forward_call (r, a, shr, sha, mx, nx, my, ny, x, y, inf).
  forward_call (r).
  entailer!.
Qed.
