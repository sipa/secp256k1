(** secp521r1_fe_sqrn_inner satisfies its specification.

    The first squaring is the call of secp521r1_fe_sqr_inner. The loop does the other n - 1: when
    the variable n has the value k, the limbs in t0, ..., t8 are within the limits of magnitude 1
    and stand for a^(2^(n - k)). *)
Require Import fv521.base fv521.spec_int128 fv521.spec_fe_inner.
Require Import fv521.generated.mul_model fv521.mul_proof fv521.sqr_lemmas.

Definition Gprog : funspecs := int128_specs ++ fe_inner_specs.

Lemma body_fe_sqrn_inner :
  semax_body Vprog Gprog f_secp521r1_fe_sqrn_inner fe_sqrn_inner_spec.
Proof.
  start_function.
  rename H into Hla, H0 into Halias, H1 into Hn.
  forward. forward.
  forward_call (r, a, shr, sha, la, alias).
  Intros lr. rename H into Hlr, H0 into Hlrv.
  forward. forward.
  rewrite sub_repr.
  forward_if.
  { (* n = 1: the first squaring is the only one. *)
    assert (n = 1) by lia. subst n.
    apply sqr_first in Hlrv.
    forward. Exists lr. entailer!. }
  rename H into Hn1.
  (* The limbs of a^2, which the loop starts from. *)
  assert (Hlr' := Hlr).
  destruct Hlr' as (_ & a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & -> & _).
  change (u64s [a0; a1; a2; a3; a4; a5; a6; a7; a8])
    with [u64 a0; u64 a1; u64 a2; u64 a3; u64 a4; u64 a5; u64 a6; u64 a7; u64 a8].
  do 9 fwd.
  forward_loop
    (EX k : Z, EX t0 : Z, EX t1 : Z, EX t2 : Z, EX t3 : Z, EX t4 : Z, EX t5 : Z, EX t6 : Z,
     EX t7 : Z, EX t8 : Z,
     PROP (1 <= k < n; fe_mag 1 [t0; t1; t2; t3; t4; t5; t6; t7; t8];
           feq (feval [t0; t1; t2; t3; t4; t5; t6; t7; t8]) (feval la ^ (2 ^ (n - k))))
     LOCAL (temp _n (Vint (Int.repr k));
            temp _t0 (u64 t0); temp _t1 (u64 t1); temp _t2 (u64 t2); temp _t3 (u64 t3);
            temp _t4 (u64 t4); temp _t5 (u64 t5); temp _t6 (u64 t6); temp _t7 (u64 t7);
            temp _t8 (u64 t8);
            temp _M57 (u64 144115188075855871); temp _M58 (u64 288230376151711743);
            lvar _c (Tstruct _secp256k1_uint128 noattr) v_c; temp _r r)
     SEP (data_at_ Tsh (Tstruct _secp256k1_uint128 noattr) v_c; data_at_ shr (tarray tulong 9) r;
          if alias then emp else data_at sha (tarray tulong 9) (u64s la) a))
    continue:
    (EX k : Z, EX t0 : Z, EX t1 : Z, EX t2 : Z, EX t3 : Z, EX t4 : Z, EX t5 : Z, EX t6 : Z,
     EX t7 : Z, EX t8 : Z,
     PROP (1 <= k < n; fe_mag 1 [t0; t1; t2; t3; t4; t5; t6; t7; t8];
           feq (feval [t0; t1; t2; t3; t4; t5; t6; t7; t8]) (feval la ^ (2 ^ (n - k + 1))))
     LOCAL (temp _n (Vint (Int.repr k));
            temp _t0 (u64 t0); temp _t1 (u64 t1); temp _t2 (u64 t2); temp _t3 (u64 t3);
            temp _t4 (u64 t4); temp _t5 (u64 t5); temp _t6 (u64 t6); temp _t7 (u64 t7);
            temp _t8 (u64 t8);
            temp _M57 (u64 144115188075855871); temp _M58 (u64 288230376151711743);
            lvar _c (Tstruct _secp256k1_uint128 noattr) v_c; temp _r r)
     SEP (data_at_ Tsh (Tstruct _secp256k1_uint128 noattr) v_c; data_at_ shr (tarray tulong 9) r;
          if alias then emp else data_at sha (tarray tulong 9) (u64s la) a))
    break:
    (EX t0 : Z, EX t1 : Z, EX t2 : Z, EX t3 : Z, EX t4 : Z, EX t5 : Z, EX t6 : Z,
     EX t7 : Z, EX t8 : Z,
     PROP (fe_mag 1 [t0; t1; t2; t3; t4; t5; t6; t7; t8];
           feq (feval [t0; t1; t2; t3; t4; t5; t6; t7; t8]) (feval la ^ (2 ^ n)))
     LOCAL (temp _t0 (u64 t0); temp _t1 (u64 t1); temp _t2 (u64 t2); temp _t3 (u64 t3);
            temp _t4 (u64 t4); temp _t5 (u64 t5); temp _t6 (u64 t6); temp _t7 (u64 t7);
            temp _t8 (u64 t8);
            lvar _c (Tstruct _secp256k1_uint128 noattr) v_c; temp _r r)
     SEP (data_at_ Tsh (Tstruct _secp256k1_uint128 noattr) v_c; data_at_ shr (tarray tulong 9) r;
          if alias then emp else data_at sha (tarray tulong 9) (u64s la) a)).
  - (* The invariant holds before the loop. *)
    Exists (n - 1) a0 a1 a2 a3 a4 a5 a6 a7 a8.
    assert (feq (feval [a0; a1; a2; a3; a4; a5; a6; a7; a8]) (feval la ^ 2 ^ (n - (n - 1)))).
    { replace (n - (n - 1)) with 1 by lia. apply sqr_first. assumption. }
    entailer!.
  - (* The loop body: one squaring. *)
    Intros k t0 t1 t2 t3 t4 t5 t6 t7 t8.
    rename H into Hk, H0 into Hmag, H1 into Hval.
    pose proof (fe_mag_is_u64 _ _ Hmag) as Ut. split_Forall.
    pose proof (fe_mag1_bounds _ _ _ _ _ _ _ _ _ Hmag)
      as (B0 & B1 & B2 & B3 & B4 & B5 & B6 & B7 & B8).
    destruct (sqr_model_correct t0 t1 t2 t3 t4 t5 t6 t7 t8 B0 B1 B2 B3 B4 B5 B6 B7 B8)
      as (r0 & r1 & r2 & r3 & r4 & r5 & r6 & r7 & r8 & Hmodel & Hr0 & Hr1 & Hr2 & Hr3 & Hr4 & Hr5
          & Hr6 & Hr7 & Hr8 & Hsq).
    pose proof (fe_mag1_intro _ _ _ _ _ _ _ _ _ Hr0 Hr1 Hr2 Hr3 Hr4 Hr5 Hr6 Hr7 Hr8) as Hmag'.
    pose proof (sqr_step _ _ _ (n - k) ltac:(lia) Hval Hsq) as Hval'.
    clear B0 B1 B2 B3 B4 B5 B6 B7 B8 Hr0 Hr1 Hr2 Hr3 Hr4 Hr5 Hr6 Hr7 Hr8 Hsq Hval Hmag.
    (* The limbs of the result, as the symbolic execution will leave them. *)
    rewrite <- sqrn_loop_model_eq in Hmodel.
    unfold sqrn_loop_model, M57, M58 in Hmodel; cbv zeta in Hmodel.
    injection Hmodel as E0 E1 E2 E3 E4 E5 E6 E7 E8.
    repeat step128. fwd_last.
    rewrite E0, E1, E2, E3, E4, E5, E6, E7, E8.
    Exists k r0 r1 r2 r3 r4 r5 r6 r7 r8.
    sep_apply u128_at_data_at_.
    entailer!.
  - (* --n, and the test of n. *)
    Intros k t0 t1 t2 t3 t4 t5 t6 t7 t8.
    rename H into Hk, H0 into Hmag, H1 into Hval.
    forward. forward.
    rewrite sub_repr.
    forward_if.
    + forward.
      Exists (k - 1) t0 t1 t2 t3 t4 t5 t6 t7 t8.
      replace (n - k + 1) with (n - (k - 1)) in Hval by lia.
      entailer!.
    + assert (k = 1).
      { change Int.zero with (Int.repr 0) in H. apply repr_inj_signed in H; rep_lia. }
      forward.
      Exists t0 t1 t2 t3 t4 t5 t6 t7 t8.
      replace (n - k + 1) with n in Hval by lia.
      entailer!.
  - (* After the loop: the limbs are stored in r. *)
    Intros t0 t1 t2 t3 t4 t5 t6 t7 t8.
    rename H into Hmag, H0 into Hval.
    fwd_last.
    Exists [t0; t1; t2; t3; t4; t5; t6; t7; t8].
    unfold u64s; simpl map.
    entailer!.
Qed.
