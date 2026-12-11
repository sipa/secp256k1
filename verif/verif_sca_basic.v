(** secp521r1_scalar_verify, secp521r1_scalar_clear and secp521r1_scalar_set_int satisfy their
    specifications. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_scalar fv521.sc_lemmas.
Require Import fv521.cl_spec fv521.ops_base.

Definition Gprog : funspecs := cl_specs ++ scalar_specs.

Lemma body_scalar_verify : semax_body Vprog Gprog f_secp521r1_scalar_verify scalar_verify_spec.
Proof.
  start_function.
  forward.
  entailer!.
Qed.

Lemma body_scalar_clear : semax_body Vprog Gprog f_secp521r1_scalar_clear scalar_clear_spec.
Proof.
  start_function.
  assert_PROP (field_compatible t_scalar [] r) as FC by entailer!.
  rewrite data_at__memory_block. Intros.
  forward_call (r, sizeof t_scalar, sh).
  rewrite data_at__memory_block. entailer!.
Qed.

(** The array after iteration [i] of the loop of secp521r1_scalar_set_int. *)
Lemma sc_set_int_step : forall (v : val) i, 1 <= i < 9 ->
  upd_Znth i (v :: Zrepeat (u64 0) (i - 1) ++ Zrepeat Vundef (9 - i)) (u64 0) =
  v :: Zrepeat (u64 0) (i + 1 - 1) ++ Zrepeat Vundef (9 - (i + 1)).
Proof.
  intros v i Hi.
  assert (Hc : i = 1 \/ i = 2 \/ i = 3 \/ i = 4 \/ i = 5 \/ i = 6 \/ i = 7 \/ i = 8) by lia.
  repeat (destruct Hc as [Hc | Hc]; [subst i; reflexivity | ]). subst i; reflexivity.
Qed.

Lemma sc_set_int_final : forall sh v r,
  data_at sh t_scalar (u64 v :: Zrepeat (u64 0) (9 - 1) ++ Zrepeat Vundef (9 - 9)) r =
  sc_at sh [v; 0; 0; 0; 0; 0; 0; 0; 0] r.
Proof. intros. reflexivity. Qed.

(** The limbs that secp521r1_scalar_set_int writes are those of the scalar [v]. *)
Lemma sc_set_int_rep : forall sh v r, 0 <= v <= Int.max_unsigned ->
  sc_at sh [v; 0; 0; 0; 0; 0; 0; 0; 0] r |-- scalar_rep sh v r.
Proof.
  intros sh v r Hv.
  assert (Hn : 2^32 < n521) by reflexivity.
  apply scalar_rep_intro.
  - reflexivity.
  - repeat constructor; unfold is_u64; rep_lia.
  - cbn [limbs_val]. lia.
  - rep_lia.
Qed.

Lemma body_scalar_set_int : semax_body Vprog Gprog f_secp521r1_scalar_set_int scalar_set_int_spec.
Proof.
  start_function.
  rename H into Hv.
  change (data_at_ sh t_scalar r) with
    (data_at sh t_scalar
       [Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef] r).
  forward. norm_upd. norm64.
  forward_for_simple_bound 9
    (EX i : Z,
     PROP ()
     LOCAL (temp _r r)
     SEP (data_at sh t_scalar
            (u64 v :: Zrepeat (u64 0) (i - 1) ++ Zrepeat Vundef (9 - i)) r))%assert.
  - entailer!.
  - forward. norm64. rewrite sc_set_int_step by lia. entailer!.
  - rewrite sc_set_int_final.
    forward_call r.
    sep_apply (sc_set_int_rep sh v r Hv).
    entailer!.
Qed.
