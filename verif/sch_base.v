(** Lemmas and tactics for the Verifiable C proof of secp521r1_scalar_split_261: shifts as the
    symbolic execution leaves them, and the limbs that the function computes, as they are in
    memory. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_scalar.
Require Import fv521.sc_lemmas fv521.sch_lemmas.

(** ** Shifts *)

(** The shifts of a 64-bit value by a constant, as the symbolic execution of an assignment to an
    array element leaves them. *)
Lemma sc_shl64_repr : forall x n, is_u64 x -> 0 <= n < 64 ->
  Int64.shl (Int64.repr x) (Int64.repr n) = Int64.repr (Z.shiftl x n).
Proof.
  unfold is_u64; intros. unfold Int64.shl.
  rewrite !Int64.unsigned_repr by rep_lia. reflexivity.
Qed.

Lemma sc_shru64_repr : forall x n, is_u64 x -> 0 <= n < 64 ->
  Int64.shru (Int64.repr x) (Int64.repr n) = Int64.repr (Z.shiftr x n).
Proof.
  unfold is_u64; intros. unfold Int64.shru.
  rewrite !Int64.unsigned_repr by rep_lia. reflexivity.
Qed.

Ltac sc_norm_shifts :=
  repeat first [ rewrite sc_shl64_repr by first [solve_u64 | lia]
               | rewrite sc_shru64_repr by first [solve_u64 | lia] ];
  norm64.

(** One statement that is not a call; nothing once the postcondition is left to prove. *)
Ltac sc_step := lazymatch goal with |- semax _ _ _ _ => forward; sc_norm_shifts end.

(** ** The limbs that the function computes, as they are in memory *)

(** Nine assignments to the nine elements of an array. *)
Lemma sc_upd_Znth_9 : forall (A : Type) (d0 d1 d2 d3 d4 d5 d6 d7 d8 a0 a1 a2 a3 a4 a5 a6 a7 a8 : A),
  upd_Znth 8 (upd_Znth 7 (upd_Znth 6 (upd_Znth 5 (upd_Znth 4 (upd_Znth 3 (upd_Znth 2
    (upd_Znth 1 (upd_Znth 0 [d0; d1; d2; d3; d4; d5; d6; d7; d8] a0) a1) a2) a3) a4) a5) a6)
    a7) a8 = [a0; a1; a2; a3; a4; a5; a6; a7; a8].
Proof. reflexivity. Qed.

(** The left shifts of the high part of secp521r1_scalar_split_261 are cut off at 64 bits. *)
Lemma sc_split_hi_u64s : forall k0 k1 k2 k3 k4 k5 k6 k7 k8,
  [u64 (Z.lor (Z.shiftr k4 5) (Z.shiftl k5 59)); u64 (Z.lor (Z.shiftr k5 5) (Z.shiftl k6 59));
   u64 (Z.lor (Z.shiftr k6 5) (Z.shiftl k7 59)); u64 (Z.lor (Z.shiftr k7 5) (Z.shiftl k8 59));
   u64 (Z.shiftr k8 5); u64 0; u64 0; u64 0; u64 0] =
  u64s (sc_split_hi_limbs [k0; k1; k2; k3; k4; k5; k6; k7; k8]).
Proof.
  intros. unfold u64s. cbv [sc_split_hi_limbs map]. rewrite !repr64_mod. reflexivity.
Qed.

Lemma sc_split_lo_u64s : forall k0 k1 k2 k3 k4 k5 k6 k7 k8,
  [u64 k0; u64 k1; u64 k2; u64 k3; u64 (Z.land k4 31); u64 0; u64 0; u64 0; u64 0] =
  u64s (sc_split_lo_limbs [k0; k1; k2; k3; k4; k5; k6; k7; k8]).
Proof. reflexivity. Qed.
