(** secp256k1_declassify (src/secp256k1.c) satisfies its specification: it reads the flag of
    the context, and does nothing else in a build without a memory checker. *)
Require Import fv521.base fv521.spec_fe fv521.spec_hash fv521.spec_ecmult_gen.
Require Import fv521.spec_schnorr.

(** The members of a context that [ctx_base_at] describes make up a context. *)
Lemma ctx_base_at_intro : forall sh dc ctx, field_compatible t_ctx [] ctx ->
  (field_at sh t_ctx [StructField _declassify] (Vint (Int.repr dc)) ctx *
   hash_ctx_at sh (field_address t_ctx [StructField _hash_ctx] ctx))%logic
  |-- ctx_base_at sh ctx.
Proof. intros. unfold ctx_base_at. Exists dc. entailer!. Qed.

Definition Gprog : funspecs := [].

Lemma body_declassify : semax_body Vprog Gprog f_secp256k1_declassify declassify_spec.
Proof.
  start_function.
  unfold ctx_base_at. Intros dc. rename H into FC.
  forward.
  sep_apply (ctx_base_at_intro sh dc ctx FC).
  forward_if (PROP () LOCAL () SEP (ctx_base_at sh ctx)).
  - (* SECP256K1_CHECKMEM_DEFINE(p, len) is an empty do-while loop *)
    forward_loop (PROP () LOCAL () SEP (ctx_base_at sh ctx))
      continue: (PROP () LOCAL () SEP (ctx_base_at sh ctx))
      break: (PROP () LOCAL () SEP (ctx_base_at sh ctx)).
    + entailer!.
    + forward. entailer!.
    + forward. entailer!.
    + subst POSTCONDITION; unfold abbreviate; simpl_ret_assert. entailer!.
  - forward. entailer!.
Qed.
