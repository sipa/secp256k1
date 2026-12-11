(** secp256k1_modinv64_521_divsteps_61 satisfies its specification. *)
Require Import fv521.base fv521.spec_modinv_inner fv521.mi3_lemmas.

Definition Gprog : funspecs := [].

(** 64-bit operations of this function that [norm64] does not know. *)
Lemma xor64_u64 : forall x y, Int64.xor (Int64.repr x) (Int64.repr y) = Int64.repr (Z.lxor x y).
Proof.
  intros. apply Int64.same_bits_eq. intros i Hi.
  rewrite Int64.bits_xor by assumption. rewrite !Int64.testbit_repr by assumption.
  rewrite Z.lxor_spec. reflexivity.
Qed.

(** The arithmetic shift of an int64_t. *)
Lemma shr64_i64 : forall x n, is_i64 x -> 0 <= n < 64 ->
  Int64.shr (Int64.repr x) (Int64.repr n) = Int64.repr (Z.shiftr x n).
Proof.
  unfold is_i64; intros. unfold Int64.shr.
  rewrite Int64.signed_repr by rep_lia. rewrite Int64.unsigned_repr by rep_lia. reflexivity.
Qed.

Lemma shru64_u64' : forall x n, is_u64 x -> 0 <= n < 64 ->
  Int64.shru (Int64.repr x) (Int64.repr n) = Int64.repr (Z.shiftr x n).
Proof.
  unfold is_u64; intros. unfold Int64.shru. rewrite !Int64.unsigned_repr by rep_lia. reflexivity.
Qed.

Lemma shl64_u64' : forall x n, is_u64 x -> 0 <= n < 64 ->
  Int64.shl (Int64.repr x) (Int64.repr n) = Int64.repr (Z.shiftl x n).
Proof.
  unfold is_u64; intros. unfold Int64.shl. rewrite !Int64.unsigned_repr by rep_lia. reflexivity.
Qed.

Lemma repr64_eqm : forall x y, x mod 2^64 = y mod 2^64 -> Int64.repr x = Int64.repr y.
Proof. intros x y H. rewrite <- (repr64_mod x), H. apply repr64_mod. Qed.

Ltac norm61 :=
  norm64;
  repeat first [ rewrite shr64_i64 by (assumption || lia) | rewrite neg64_repr
               | rewrite xor64_u64
               | rewrite shru64_u64' by first [solve_u64 | lia]
               | rewrite shl64_u64' by first [solve_u64 | lia]
               | progress norm64 ].

Ltac fwd61 := forward; norm61.

Lemma body_divsteps_61 :
  semax_body Vprog Gprog f_secp256k1_modinv64_521_divsteps_61 divsteps_61_spec.
Proof.
  start_function.
  rename H into Hzeta, H0 into Hodd, H1 into Hf0, H2 into Hg0.
  do 6 forward.
  (* at the head of the loop, the variables hold the state after i - 1 divsteps *)
  forward_for_simple_bound 62
    (EX i : Z, EX zc : Z, EX fc : Z, EX gc : Z, EX uc : Z, EX vc : Z, EX qc : Z, EX rc : Z,
     PROP (inv61 zeta f g (i - 1) zc fc gc uc vc qc rc)
     LOCAL (temp _zeta (u64 zc); temp _f (u64 fc); temp _g (u64 gc); temp _u (u64 uc);
            temp _v (u64 vc); temp _q (u64 qc); temp _r (u64 rc); temp _t t)
     SEP (data_at_ sh t_trans t))%assert.
  - Exists zeta f0 g0 2 0 0 2. entailer!.
    apply inv61_init; assumption.
  - Intros. rename H into Hi, H0 into Hinv.
    assert (Hzr : is_i64 zc) by (eapply inv61_zeta_range; [|exact Hinv]; lia).
    pose proof (inv61_step zeta f g (i - 1) zc fc gc uc vc qc rc ltac:(lia) Hinv) as Hstep.
    cbv zeta in Hstep. replace (i - 1 + 1) with (i + 1 - 1) in Hstep by lia.
    do 11 fwd61.
    (* zeta = (zeta ^ mask1) - 1, as an int64_t: without the reduction modulo 2^64 *)
    forward. rewrite xor64_u64. rewrite (Int.signed_repr 1) by rep_lia. rewrite sub64_repr.
    do 6 fwd61.
    match type of Hstep with
    | inv61 _ _ _ _ ?z' ?f' ?g' ?u' ?v' ?q' ?r' => Exists z' f' g' u' v' q' r'
    end.
    entailer!.
  - Intros zc fc gc uc vc qc rc. rename H into Hinv.
    change (62 - 1) with 61 in Hinv.
    destruct (inv61_final _ _ _ _ _ _ _ _ _ _ Hinv)
      as (-> & U & V & Q & R & HU & HV & HQ & HR & Hok & HUV & HQR).
    rewrite (repr64_eqm _ _ HU), (repr64_eqm _ _ HV), (repr64_eqm _ _ HQ), (repr64_eqm _ _ HR).
    do 5 forward.
    Exists U V Q R. unfold trans_at. entailer!.
Qed.
