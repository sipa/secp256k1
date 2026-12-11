(** secp521r1_ge_set_gej_zinv, secp521r1_gej_rescale, and the functions that do their work. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.group_tac fv521.gs_tac.

Definition Gprog : funspecs := fe_specs ++ group_specs.

Lemma body_gej_rescale_impl :
  semax_body Vprog Gprog f_secp521r1_gej_impl_rescale gej_rescale_impl_spec.
Proof.
  start_function.
  unfold gej_rep. Intros.
  repeat gs_step.
  let x3 := fe_val (offset_val 0 r) in
  let y3 := fe_val (offset_val 72 r) in
  let z3 := fe_val (offset_val 144 r) in
  assert (Hx : feq x3 (X * vs ^ 2)) by ring;
  assert (Hy : feq y3 (Y * vs ^ 3)) by ring;
  assert (Hz : feq z3 (Zc * vs)) by ring;
  forget_local_fes; gej_fold r; Exists x3 y3 z3.
  entailer!.
Qed.

Lemma body_gej_rescale : semax_body Vprog Gprog f_secp521r1_gej_rescale gej_rescale_spec.
Proof.
  start_function.
  assert_PROP (isptr r) as Hr by entailer!.
  forward_call (r).
  forward_call (s).
  forward_call (r, s, shr, shs, X, Y, Zc, inf, ms, ns, vs).
  Intros v. destruct v as [[X' Y'] Z']. simpl fst in *. simpl snd in *.
  forward_call (r).
  Exists X' Y' Z'. entailer!.
Qed.

(** ** secp521r1_ge_set_gej_zinv *)

Lemma body_ge_set_gej_zinv_impl :
  semax_body Vprog Gprog f_secp521r1_ge_impl_set_gej_zinv ge_set_gej_zinv_impl_spec.
Proof.
  start_function.
  destruct alias.
  - match goal with H : true = true -> _ |- _ => rewrite (H eq_refl) in *; clear H end.
    unfold gej_rep. Intros.
    repeat gs_step.
    let x3 := fe_val (offset_val 0 r) in
    let y3 := fe_val (offset_val 72 r) in
    assert (Hx : feq x3 (X * vz ^ 2)) by ring;
    assert (Hy : feq y3 (Y * vz ^ 3)) by ring;
    forget_local_fes; ge_fold_m r; gej_fold a; Exists x3 y3.
    entailer!.
  - rewrite ge_uninit_eq. unfold ge_uninit, gej_rep. Intros.
    repeat gs_step.
    let x3 := fe_val (offset_val 0 r) in
    let y3 := fe_val (offset_val 72 r) in
    assert (Hx : feq x3 (X * vz ^ 2)) by ring;
    assert (Hy : feq y3 (Y * vz ^ 3)) by ring;
    forget_local_fes; ge_fold_m r; gej_fold a; Exists x3 y3.
    entailer!.
Qed.

Lemma body_ge_set_gej_zinv :
  semax_body Vprog Gprog f_secp521r1_ge_set_gej_zinv ge_set_gej_zinv_spec.
Proof.
  start_function.
  assert_PROP (isptr a /\ isptr r) as Hp by (destruct alias; entailer!).
  destruct Hp as [Ha Hr].
  forward_call (a).
  forward_call (zi).
  forward_call (r, a, zi, shr, sha, shz, X, Y, Zc, inf, mz, nz, vz, alias).
  Intros v. destruct v as [x y]. simpl fst in *. simpl snd in *.
  forward_call (r).
  Exists x y. entailer!.
Qed.
