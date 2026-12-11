(** secp521r1_scalar_cmov satisfies its specification. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_scalar fv521.sc_lemmas.
Require Import fv521.ops_base.

Definition Gprog : funspecs := scalar_specs.

(** The mask [mask0 = flag + ~0]; [mask1] is [~mask0]. *)
Definition cmov_mask0 (flag : bool) : int64 := if flag then Int64.zero else Int64.mone.

Lemma cmov_mask0_eq : forall flag : bool,
  Int64.add (Int64.repr (Int.signed (Int.repr (if flag then 1 else 0))))
            (Int64.not (Int64.repr (Int.signed (Int.repr 0)))) = cmov_mask0 flag.
Proof. intros []; apply Int64.same_if_eq; reflexivity. Qed.

(** [(r & mask0) | (a & mask1)] *)
Lemma cmov_limb : forall (flag : bool) r a,
  Int64.or (Int64.and r (cmov_mask0 flag)) (Int64.and a (Int64.not (cmov_mask0 flag))) =
  if flag then a else r.
Proof.
  intros [] r a; unfold cmov_mask0.
  - rewrite Int64.and_zero, Int64.not_zero, Int64.and_mone, Int64.or_zero_l. reflexivity.
  - rewrite Int64.and_mone, Int64.not_mone, Int64.and_zero, Int64.or_zero. reflexivity.
Qed.

(** The limbs of r after [i] iterations of the loop, when the result is [res]. *)
Definition cmov_limbs (i : Z) (res lr : list Z) : list Z := sublist 0 i res ++ sublist i 9 lr.

Lemma cmov_limbs_Zlength : forall i res lr, Zlength res = 9 -> Zlength lr = 9 -> 0 <= i <= 9 ->
  Zlength (cmov_limbs i res lr) = 9.
Proof. intros. unfold cmov_limbs. list_solve. Qed.

Lemma cmov_limbs_0 : forall res lr, Zlength lr = 9 -> cmov_limbs 0 res lr = lr.
Proof. intros. unfold cmov_limbs. list_solve. Qed.

Lemma cmov_limbs_9 : forall res lr, Zlength res = 9 -> cmov_limbs 9 res lr = res.
Proof.
  intros. unfold cmov_limbs. rewrite sublist_same by lia. rewrite sublist_nil. apply app_nil_r.
Qed.

Lemma cmov_limbs_Znth : forall i res lr, Zlength res = 9 -> Zlength lr = 9 -> 0 <= i < 9 ->
  Znth i (cmov_limbs i res lr) = Znth i lr.
Proof. intros. unfold cmov_limbs. list_solve. Qed.

Lemma cmov_limbs_step : forall i res lr, Zlength res = 9 -> Zlength lr = 9 -> 0 <= i < 9 ->
  upd_Znth i (cmov_limbs i res lr) (Znth i res) = cmov_limbs (i + 1) res lr.
Proof. intros. unfold cmov_limbs. list_solve. Qed.

Lemma body_scalar_cmov : semax_body Vprog Gprog f_secp521r1_scalar_cmov scalar_cmov_spec.
Proof.
  start_function.
  rename H into Lr, H0 into Ur, H1 into La, H2 into Ua.
  unfold sc_at, u64s, bool_int.
  forward.
  forward_call a.
  skip_empty_loop.
  forward. rewrite cmov_mask0_eq.
  forward.
  set (res := if flag then la else lr).
  assert (Lres : Zlength res = 9) by (subst res; destruct flag; assumption).
  forward_for_simple_bound 9
    (EX i : Z,
     PROP ()
     LOCAL (temp _mask0 (Vlong (cmov_mask0 flag));
            temp _mask1 (Vlong (Int64.not (cmov_mask0 flag))); temp _r r; temp _a a)
     SEP (data_at shr t_scalar (map Vlong (map Int64.repr (cmov_limbs i res lr))) r;
          data_at sha t_scalar (map Vlong (map Int64.repr la)) a))%assert.
  - entailer!. rewrite cmov_limbs_0 by assumption. cancel.
  - rename H into Hi.
    pose proof (cmov_limbs_Zlength i res lr Lres Lr ltac:(lia)) as Lc.
    forward.
    forward.
    forward.
    rewrite cmov_limb, cmov_limbs_Znth by first [assumption | lia].
    replace (if flag then Int64.repr (Znth i la) else Int64.repr (Znth i lr))
      with (Int64.repr (Znth i res)) by (subst res; destruct flag; reflexivity).
    rewrite !upd_Znth_map, cmov_limbs_step by first [assumption | lia].
    entailer!.
  - rewrite cmov_limbs_9 by assumption.
    forward_call r.
    unfold sc_at, u64s. subst res.
    entailer!.
Qed.
