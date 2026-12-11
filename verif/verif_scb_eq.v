(** secp521r1_scalar_eq satisfies its specification. *)
Require Import fv521.scb_base.

Lemma body_scalar_eq : semax_body Vprog Gprog f_secp521r1_scalar_eq scalar_eq_spec.
Proof.
  start_function.
  unfold scalar_rep, sc_at. Intros.
  pose proof (sc_limbs_Zlength xa) as Hlena. pose proof (sc_limbs_Zlength xb) as Hlenb.
  pose proof (sc_limbs_is_u64 xa) as Ua. pose proof (sc_limbs_is_u64 xb) as Ub.
  destruct (limbs_eq (sc_limbs xa) (sc_limbs xb)) as (Hz & Heq);
    [rewrite !sc_limbs_length; reflexivity | exact Ua | exact Ub |].
  rewrite !limbs_val_scalar in Heq by assumption.
  remember (sc_limbs xa) as la eqn:Ea. remember (sc_limbs xb) as lb eqn:Eb.
  assert (Hlen : Zlength (combine la lb) = 9) by (rewrite Zlength_combine; lia).
  unfold u64s.
  forward.
  forward_call a.
  forward_call b.
  forward_for_simple_bound 9
    (EX i : Z,
     PROP ()
     LOCAL (temp _bits (u64 (fold_left xor_or (sublist 0 i (combine la lb)) 0));
            temp _a a; temp _b b)
     SEP (data_at sha t_scalar (map Vlong (map Int64.repr la)) a;
          data_at shb t_scalar (map Vlong (map Int64.repr lb)) b))%assert.
  - entailer!.
  - forward. forward. forward. rewrite xor64_u64, or64_u64.
    rewrite (sublist_last_1 0 i (combine la lb)) by lia.
    rewrite fold_left_app. cbn [fold_left].
    rewrite Znth_combine by lia. unfold xor_or at 1; cbn [fst snd].
    entailer!.
  - rewrite sublist_same by lia.
    forward.
    rewrite eq64_zero by exact Hz. rewrite Heq.
    unfold scalar_rep, sc_at, u64s.
    entailer!.
Qed.
