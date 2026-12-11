(** secp521r1_ge_is_valid_var: the curve equation. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.group_tac.
Require Import fv521.gm_lemmas.

Opaque finv fsqrt.

Definition Gprog : funspecs := fe_specs ++ group_specs.

Lemma body_ge_is_valid_var_impl :
  semax_body Vprog Gprog f_secp521r1_ge_impl_is_valid_var ge_is_valid_var_impl_spec.
Proof.
  start_function.
  unfold ge_rep_m, fe_const_b_rep. Intros.
  forward.
  destruct inf.
  - forward_if; [|discriminate].
    ge_fold_m a.
    forward.
    unfold fe_const_b_rep. entailer!.
  - forward_if; [contradiction|].
    repeat fe_step.
    forget_local_fes. ge_fold_m a.
    rewrite (feqb_mod _ _ (y ^ 2) (x ^ 3 - 3 * x + b521)) by ring.
    forward.
    unfold fe_const_b_rep. entailer!.
Qed.

Lemma body_ge_is_valid_var :
  semax_body Vprog Gprog f_secp521r1_ge_is_valid_var ge_is_valid_var_spec.
Proof.
  start_function.
  assert_PROP (isptr a) as Ha by entailer!.
  forward_call (a).
  forward_call (a, sh, mx, nx, my, ny, x, y, inf, gv).
  forward.
Qed.
