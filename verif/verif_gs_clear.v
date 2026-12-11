(** secp521r1_ge_clear and secp521r1_gej_clear: like the other functions that clear memory
    (cl_spec.v), their specifications only say that they are memory safe. *)
Require Import fv521.base fv521.cl_spec.

Definition ge_clear_spec :=
 DECLARE _secp521r1_ge_clear
 WITH r : val, sh : share
 PRE [ tptr t_ge ]
   PROP (writable_share sh) PARAMS (r) SEP (data_at_ sh t_ge r)
 POST [ tvoid ]
   PROP () RETURN () SEP (data_at_ sh t_ge r).

Definition gej_clear_spec :=
 DECLARE _secp521r1_gej_clear
 WITH r : val, sh : share
 PRE [ tptr t_gej ]
   PROP (writable_share sh) PARAMS (r) SEP (data_at_ sh t_gej r)
 POST [ tvoid ]
   PROP () RETURN () SEP (data_at_ sh t_gej r).

Lemma body_ge_clear : semax_body Vprog cl_specs f_secp521r1_ge_clear ge_clear_spec.
Proof.
  start_function.
  assert_PROP (field_compatible t_ge [] r) as FC by entailer!.
  rewrite data_at__memory_block. Intros.
  forward_call (r, sizeof t_ge, sh).
  rewrite data_at__memory_block. entailer!.
Qed.

Lemma body_gej_clear : semax_body Vprog cl_specs f_secp521r1_gej_clear gej_clear_spec.
Proof.
  start_function.
  assert_PROP (field_compatible t_gej [] r) as FC by entailer!.
  rewrite data_at__memory_block. Intros.
  forward_call (r, sizeof t_gej, sh).
  rewrite data_at__memory_block. entailer!.
Qed.
