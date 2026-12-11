(** secp521r1_ecmult_gen_context_is_built (src/secp521r1/ecmult_gen_impl.h): the member built
    of a context, which is 1 for a context that is built. *)
Require Import fv521.base fv521.spec_fe fv521.spec_group fv521.spec_scalar.
Require Import fv521.spec_ecmult_gen.

Definition Gprog : funspecs := [].

Lemma body_ecmult_gen_context_is_built :
  semax_body Vprog Gprog f_secp521r1_ecmult_gen_context_is_built
    ecmult_gen_context_is_built_spec.
Proof.
  start_function.
  unfold ecmult_gen_ctx_at. Intros so ox oy pb.
  forward.
  forward.
  unfold ecmult_gen_ctx_at. Exists so ox oy pb. entailer!.
Qed.
