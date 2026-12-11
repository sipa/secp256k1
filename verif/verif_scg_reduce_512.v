(** secp521r1_scalar_reduce_512 (src/secp521r1/scalar_9x64_impl.h) satisfies its specification,
    given those of secp521r1_scalar_fold, secp521r1_scalar_check_overflow and
    secp521r1_scalar_reduce. *)
Require Import fv521.base fv521.Sc fv521.spec_int128 fv521.spec_scalar.
Require Import fv521.sc_lemmas fv521.scg_reduce.

Definition Gprog : funspecs := int128_specs ++ sc_helper_specs ++ scalar_specs.

Lemma body_scalar_reduce_512 : semax_body Vprog Gprog f_secp521r1_scalar_reduce_512 scalar_reduce_512_spec.
Proof.
  start_function.
  rename H into Hll, H0 into Ull, H1 into Hv.
  pose proof (limbs_val_range_Z ll Ull) as [Hx0 _].
  assert (Hx : 0 <= limbs_val ll < 2^1042) by lia.
  assert_PROP (field_compatible t_scalar [] r) as FCr by entailer!.
  destruct (reduce_512_pre1 _ Hx) as [P1a P1b].
  (* t = fold(l) *)
  forward_call (v_t, l, Tsh, shl, ll, 9, 14, gv).
  Intros lt. rename H into Hlt, H0 into Ult, H1 into Vt.
  fold (sc_fold (limbs_val ll)) in Vt.
  destruct (reduce_512_pre2 _ Hx) as [P2a P2b]. rewrite <- Vt in P2a, P2b.
  (* u = fold(t) *)
  forward_call (v_u, v_t, Tsh, Tsh, lt, 5, 10, gv).
  Intros lu. rename H into Hlu, H0 into Ulu, H1 into Vu.
  fold (sc_fold (limbs_val lt)) in Vu.
  destruct (reduce_512_pre3 _ Hx) as [P3a P3b]. rewrite <- Vt, <- Vu in P3a, P3b.
  (* r = fold(u) *)
  rewrite (sc_uninit_array shr r FCr).
  forward_call (r, v_u, shr, Tsh, lu, 1, 9, gv).
  Intros lr. rename H into Hlr, H0 into Ulr, H1 into Vr.
  fold (sc_fold (limbs_val lu)) in Vr.
  rewrite <- (sc_at_array shr lr r FCr).
  (* The conditional subtraction of n. *)
  forward_call (r, shr, lr, gv).
  forward_call (r, shr, lr, (n521 <=? limbs_val lr), gv).
  assert (Er : limbs_val lr - (if n521 <=? limbs_val lr then n521 else 0)
               = limbs_val ll mod n521).
  { rewrite Vr, Vu, Vt. apply reduce_512_result. exact Hx. }
  rewrite Er.
  pose proof (mod_n521_range (limbs_val ll)) as Hr.
  unfold scalar_rep.
  entailer!.
Qed.
