(** The functions that clear memory satisfy their specifications. *)
Require Import fv521.base fv521.cl_spec.

Lemma body_memclear_explicit :
  semax_body Vprog cl_specs f_secp256k1_memclear_explicit memclear_explicit_spec.
Proof.
  start_function.
  forward_call (ptr, len, sh).
  entailer!.
Qed.

Lemma body_fe_clear : semax_body Vprog cl_specs f_secp521r1_fe_clear fe_clear_spec.
Proof.
  start_function.
  assert_PROP (field_compatible t_fe [] a) as FC by entailer!.
  rewrite data_at__memory_block. Intros.
  forward_call (a, sizeof t_fe, sh).
  rewrite data_at__memory_block. entailer!.
Qed.
