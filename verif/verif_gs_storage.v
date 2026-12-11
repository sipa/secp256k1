(** secp521r1_ge_to_storage, secp521r1_ge_from_storage, secp521r1_ge_storage_cmov,
    secp521r1_ge_is_in_correct_subgroup, and the functions that do their work. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.group_tac fv521.gs_tac
  fv521.gs_storage.

(** secp521r1_ge_is_in_correct_subgroup calls secp521r1_ge_verify, which takes a pointer. *)
Definition ge_is_in_correct_subgroup_spec :=
 DECLARE _secp521r1_ge_is_in_correct_subgroup
 WITH a : val
 PRE [ tptr t_ge ] PROP (isptr a) PARAMS (a) SEP ()
 POST [ tint ] PROP () RETURN (Vint (Int.repr 1)) SEP ().

Definition Gprog : funspecs := fe_specs ++ group_specs ++ [ge_is_in_correct_subgroup_spec].

Lemma body_ge_to_storage_impl :
  semax_body Vprog Gprog f_secp521r1_ge_impl_to_storage ge_to_storage_impl_spec.
Proof.
  start_function.
  assert_PROP (isptr r) as Hr by entailer!.
  rewrite ge_storage_uninit_eq. unfold ge_storage_uninit, ge_rep_m. Intros.
  repeat gs_step.
  forward_call (offset_val 0 r, v_x, shr, Tsh, 1, x).
  forward_call (offset_val 72 r, v_y, shr, Tsh, 1, y).
  forget_local_fes. ge_fold_m a. unfold ge_storage_rep.
  entailer!.
Qed.

Lemma body_ge_to_storage :
  semax_body Vprog Gprog f_secp521r1_ge_to_storage ge_to_storage_spec.
Proof.
  start_function.
  assert_PROP (isptr a) as Ha by entailer!.
  forward_call (a).
  forward_call (r, a, shr, sha, mx, nx, my, ny, x, y, inf).
  entailer!.
Qed.

Lemma body_ge_from_storage :
  semax_body Vprog Gprog f_secp521r1_ge_from_storage ge_from_storage_spec.
Proof.
  start_function.
  assert_PROP (isptr r) as Hr by entailer!.
  assert_PROP (isptr a) as Ha by (sep_apply ge_storage_rep_local_facts; entailer!).
  rewrite ge_uninit_eq. unfold ge_uninit, ge_storage_rep. Intros.
  forward_call (offset_val 0 r, offset_val 0 a, shr, sha, x).
  forward_call (offset_val 72 r, offset_val 72 a, shr, sha, y).
  forward.
  forward_call (r).
  ge_fold_m r. unfold ge_storage_rep.
  entailer!.
Qed.

Lemma body_ge_storage_cmov :
  semax_body Vprog Gprog f_secp521r1_ge_storage_cmov ge_storage_cmov_spec.
Proof.
  start_function.
  assert_PROP (isptr r) as Hr by (sep_apply (ge_storage_rep_local_facts shr); entailer!).
  assert_PROP (isptr a) as Ha by (sep_apply (ge_storage_rep_local_facts sha); entailer!).
  unfold ge_storage_rep. Intros.
  forward_call (offset_val 0 r, offset_val 0 a, shr, sha, xr, xa, flag).
  forward_call (offset_val 72 r, offset_val 72 a, shr, sha, yr, ya, flag).
  unfold ge_storage_rep.
  entailer!.
Qed.

Lemma body_ge_is_in_correct_subgroup_impl :
  semax_body Vprog Gprog f_secp521r1_ge_impl_is_in_correct_subgroup
    ge_is_in_correct_subgroup_impl_spec.
Proof.
  start_function.
  forward.
Qed.

Lemma body_ge_is_in_correct_subgroup :
  semax_body Vprog Gprog f_secp521r1_ge_is_in_correct_subgroup ge_is_in_correct_subgroup_spec.
Proof.
  start_function.
  forward_call (a).
  forward_call (a).
  forward.
Qed.
