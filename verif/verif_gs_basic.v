(** secp521r1_ge_verify, secp521r1_gej_verify, secp521r1_gej_set_infinity,
    secp521r1_ge_set_infinity, secp521r1_ge_copy, secp521r1_gej_copy. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.group_tac fv521.gs_tac.

Definition Gprog : funspecs := fe_specs ++ group_specs.

Lemma body_ge_verify : semax_body Vprog Gprog f_secp521r1_ge_verify ge_verify_spec.
Proof.
  start_function.
  repeat gs_step.
  entailer!.
Qed.

Lemma body_gej_verify : semax_body Vprog Gprog f_secp521r1_gej_verify gej_verify_spec.
Proof.
  start_function.
  repeat gs_step.
  entailer!.
Qed.

Lemma body_gej_set_infinity :
  semax_body Vprog Gprog f_secp521r1_gej_set_infinity gej_set_infinity_spec.
Proof.
  start_function.
  assert_PROP (isptr r) as Hr by entailer!.
  rewrite gej_uninit_eq. unfold gej_uninit. Intros.
  forward.
  repeat gs_step.
  forward_call (r).
  gej_fold r.
  entailer!.
Qed.

Lemma body_ge_set_infinity :
  semax_body Vprog Gprog f_secp521r1_ge_set_infinity ge_set_infinity_spec.
Proof.
  start_function.
  assert_PROP (isptr r) as Hr by entailer!.
  rewrite ge_uninit_eq. unfold ge_uninit. Intros.
  forward.
  repeat gs_step.
  forward_call (r).
  ge_fold_m r.
  entailer!.
Qed.

Lemma body_ge_copy : semax_body Vprog Gprog f_secp521r1_ge_copy ge_copy_spec.
Proof.
  start_function.
  destruct alias.
  - rewrite (H eq_refl) in *. clear H.
    unfold ge_rep_m. Intros.
    repeat gs_step.
    ge_fold_m r.
    entailer!.
  - rewrite ge_uninit_eq. unfold ge_uninit, ge_rep_m. Intros.
    repeat gs_step.
    ge_fold_m r. ge_fold_m a.
    entailer!.
Qed.

Lemma body_gej_copy : semax_body Vprog Gprog f_secp521r1_gej_copy gej_copy_spec.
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
