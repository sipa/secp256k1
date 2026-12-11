(** secp521r1_ge_neg, secp521r1_gej_neg, and the functions that do their work. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.group_tac fv521.gs_tac.

Definition Gprog : funspecs := fe_specs ++ group_specs.

Lemma body_ge_neg_impl : semax_body Vprog Gprog f_secp521r1_ge_impl_neg ge_neg_impl_spec.
Proof.
  start_function.
  rename H1 into Hal.
  assert_PROP (isptr a /\ isptr r) as Hp.
  { destruct alias; [rewrite (Hal eq_refl) | ]; entailer!. }
  destruct Hp as [Ha Hr].
  forward_call (r, a, shr, sha, mx, nx, my, ny, x, y, inf, alias).
  rewrite (ge_rep_m_eq shr mx nx my ny x y inf r). Intros.
  repeat gs_step.
  ge_fold_m r.
  destruct alias; entailer!.
Qed.

Lemma body_ge_neg : semax_body Vprog Gprog f_secp521r1_ge_neg ge_neg_spec.
Proof.
  start_function.
  rename H1 into Hal.
  assert_PROP (isptr a /\ isptr r) as Hp.
  { destruct alias; [rewrite (Hal eq_refl) | ]; entailer!. }
  destruct Hp as [Ha Hr].
  forward_call (a).
  forward_call (r, a, shr, sha, mx, nx, my, ny, x, y, inf, alias).
  forward_call (r).
  entailer!.
Qed.

Lemma body_gej_neg_impl : semax_body Vprog Gprog f_secp521r1_gej_impl_neg gej_neg_impl_spec.
Proof.
  start_function.
  destruct alias.
  - rewrite (H eq_refl) in *. clear H.
    unfold gej_rep. Intros.
    repeat gs_step.
    gej_fold r.
    entailer!.
  - rewrite gej_uninit_eq. unfold gej_uninit, gej_rep. Intros.
    repeat gs_step.
    gej_fold r. gej_fold a.
    entailer!.
Qed.

Lemma body_gej_neg : semax_body Vprog Gprog f_secp521r1_gej_neg gej_neg_spec.
Proof.
  start_function.
  assert_PROP (isptr a /\ isptr r) as Hp.
  { destruct alias; [rewrite (H eq_refl) | ]; entailer!. }
  destruct Hp as [Ha Hr].
  forward_call (a).
  forward_call (r, a, shr, sha, X, Y, Zc, inf, alias).
  forward_call (r).
  entailer!.
Qed.
