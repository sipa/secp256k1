(** secp521r1_fe_impl_get_bounds satisfies its specification. *)
Require Import fv521.base fv521.spec_fe fv521.cl_spec.

(** SECP521R1_FE_LIMB_BOUND * (uint64_t)m and SECP521R1_FE_LIMB8_BOUND * (uint64_t)m. *)
Lemma limb_bound_repr : forall m,
  Int64.mul (Int64.add (Int64.shl (Int64.repr 1) (Int64.repr 58))
                       (Int64.shl (Int64.repr 1) (Int64.repr 12))) (Int64.repr m) =
  Int64.repr (limb_bound * m).
Proof.
  intros. unfold Int64.shl. rewrite !Int64.unsigned_repr by rep_lia.
  rewrite add64_repr, mul64_repr. reflexivity.
Qed.

Lemma limb8_bound_repr : forall m,
  Int64.mul (Int64.add (Int64.shl (Int64.repr 1) (Int64.repr 57))
                       (Int64.shl (Int64.repr 1) (Int64.repr 12))) (Int64.repr m) =
  Int64.repr (limb8_bound * m).
Proof.
  intros. unfold Int64.shl. rewrite !Int64.unsigned_repr by rep_lia.
  rewrite add64_repr, mul64_repr. reflexivity.
Qed.

(** The array after iteration [i] of the loop and at the end. *)
Lemma get_bounds_step : forall (v : val) i, 0 <= i < 8 ->
  upd_Znth i (Zrepeat v i ++ Zrepeat Vundef (9 - i)) v =
  Zrepeat v (i + 1) ++ Zrepeat Vundef (9 - (i + 1)).
Proof.
  intros v i Hi.
  assert (Hc : i = 0 \/ i = 1 \/ i = 2 \/ i = 3 \/ i = 4 \/ i = 5 \/ i = 6 \/ i = 7) by lia.
  repeat (destruct Hc as [Hc | Hc]; [subst i; reflexivity | ]). subst i; reflexivity.
Qed.

Lemma get_bounds_final : forall sh m r,
  data_at sh t_fe
    (upd_Znth 8 (Zrepeat (u64 (limb_bound * m)) 8 ++ Zrepeat Vundef (9 - 8))
       (u64 (limb8_bound * m))) r =
  fe_at sh (fe_bounds_limbs m) r.
Proof. intros. reflexivity. Qed.

Lemma body_fe_get_bounds :
  semax_body Vprog cl_specs f_secp521r1_fe_impl_get_bounds fe_get_bounds_spec.
Proof.
  start_function.
  rename H into Hm.
  forward_for_simple_bound 8
    (EX i : Z,
     PROP ()
     LOCAL (temp _r r; temp _m (Vint (Int.repr m)))
     SEP (data_at sh t_fe (Zrepeat (u64 (limb_bound * m)) i ++ Zrepeat Vundef (9 - i)) r))%assert.
  - entailer!.
  - forward. norm64. rewrite limb_bound_repr, get_bounds_step by lia. entailer!.
  - forward. norm64. rewrite limb8_bound_repr, get_bounds_final.
    pose proof (fe_bounds_limbs_mag m Hm). pose proof (fe_bounds_limbs_norm m).
    entailer!.
Qed.
