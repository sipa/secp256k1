(** secp521r1_scalar_is_zero satisfies its specification. *)
Require Import fv521.scb_base.

Lemma body_scalar_is_zero : semax_body Vprog Gprog f_secp521r1_scalar_is_zero scalar_is_zero_spec.
Proof.
  start_function.
  unfold scalar_rep, sc_at. Intros.
  pose proof (sc_limbs_Zlength x) as Hlen.
  destruct (limbs_is_zero _ (sc_limbs_is_u64 x)) as (Hz & Hzero).
  rewrite limbs_val_scalar in Hzero by assumption.
  remember (sc_limbs x) as l eqn:El.
  unfold u64s.
  forward.
  forward_call a.
  forward_for_simple_bound 9
    (EX i : Z,
     PROP ()
     LOCAL (temp _bits (u64 (fold_left Z.lor (sublist 0 i l) 0)); temp _a a)
     SEP (data_at sh t_scalar (map Vlong (map Int64.repr l)) a))%assert.
  - entailer!.
  - forward. forward. rewrite or64_u64.
    rewrite (sublist_last_1 0 i l) by lia. rewrite fold_left_app. cbn [fold_left].
    entailer!.
  - rewrite sublist_same by lia.
    forward.
    rewrite eq64_zero by exact Hz. rewrite Hzero.
    unfold scalar_rep, sc_at, u64s.
    entailer!.
Qed.
