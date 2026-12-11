(** Models of the normalization functions of field_9x58_impl.h, statement by statement, in terms
    of the operations of Word.v. *)
From Stdlib Require Import ZArith List Bool.
Require Import fv521.Word.
Import ListNotations.
Local Open Scope Z_scope.

Definition N58 : Z := 288230376151711743.  (* 0x3FFFFFFFFFFFFFF = 2^58 - 1 *)
Definition N57 : Z := 144115188075855871.  (* 0x1FFFFFFFFFFFFFF = 2^57 - 1 *)
Definition B57 : Z := 144115188075855872.  (* 0x200000000000000 = 2^57 *)

(** The carry pass that all the functions have: [t0 += x], then
    [t(i+1) += ti >> 58; ti &= 0x3FFFFFFFFFFFFFF] for i = 0..7. *)
Definition carry_pass (x t0 t1 t2 t3 t4 t5 t6 t7 t8 : Z) : list Z :=
  let t0 := u64_add t0 x in
  let t1 := u64_add t1 (Z.shiftr t0 58) in
  let t0 := Z.land t0 N58 in
  let t2 := u64_add t2 (Z.shiftr t1 58) in
  let t1 := Z.land t1 N58 in
  let t3 := u64_add t3 (Z.shiftr t2 58) in
  let t2 := Z.land t2 N58 in
  let t4 := u64_add t4 (Z.shiftr t3 58) in
  let t3 := Z.land t3 N58 in
  let t5 := u64_add t5 (Z.shiftr t4 58) in
  let t4 := Z.land t4 N58 in
  let t6 := u64_add t6 (Z.shiftr t5 58) in
  let t5 := Z.land t5 N58 in
  let t7 := u64_add t7 (Z.shiftr t6 58) in
  let t6 := Z.land t6 N58 in
  let t8 := u64_add t8 (Z.shiftr t7 58) in
  let t7 := Z.land t7 N58 in
  [t0; t1; t2; t3; t4; t5; t6; t7; t8].

(** secp521r1_fe_impl_normalize_weak, and the first pass of the other functions:
    [x = t8 >> 57; t8 &= 0x1FFFFFFFFFFFFFF], then the carry pass. *)
Definition weak_model (a0 a1 a2 a3 a4 a5 a6 a7 a8 : Z) : list Z :=
  carry_pass (Z.shiftr a8 57) a0 a1 a2 a3 a4 a5 a6 a7 (Z.land a8 N57).

(** The value of [all] after the first pass, for the limbs [t0..t7] that it leaves. *)
Definition all_model (t0 t1 t2 t3 t4 t5 t6 t7 : Z) : Z :=
  Z.land (Z.land (Z.land (Z.land (Z.land (Z.land (Z.land (Z.land N58 t0) t1) t2) t3) t4) t5) t6)
    t7.

(** [(t8 == 0x1FFFFFFFFFFFFFF) & (all == 0x3FFFFFFFFFFFFFF)] *)
Definition is_p_model (t8 all : Z) : bool := (t8 =? N57) && (all =? N58).

(** The second value of [x]: whether p is to be subtracted from the limbs [t0..t8] that the first
    pass leaves. *)
Definition x_model (t0 t1 t2 t3 t4 t5 t6 t7 t8 : Z) : Z :=
  Z.lor (Z.shiftr t8 57)
        (if is_p_model t8 (all_model t0 t1 t2 t3 t4 t5 t6 t7) then 1 else 0).

(** The second pass: the carry pass, then [t8 &= 0x1FFFFFFFFFFFFFF]. *)
Definition final_pass (x t0 t1 t2 t3 t4 t5 t6 t7 t8 : Z) : list Z :=
  match carry_pass x t0 t1 t2 t3 t4 t5 t6 t7 t8 with
  | [r0; r1; r2; r3; r4; r5; r6; r7; r8] => [r0; r1; r2; r3; r4; r5; r6; r7; Z.land r8 N57]
  | l => l
  end.

(** The values of [z0] and [z1] of secp521r1_fe_impl_normalizes_to_zero and of its _var variant
    for the limbs [t0..t8] that the first pass leaves. *)
Definition z0_model (t0 t1 t2 t3 t4 t5 t6 t7 t8 : Z) : Z :=
  Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor t0 t1) t2) t3) t4) t5) t6) t7) t8.
Definition z1_model (t0 t1 t2 t3 t4 t5 t6 t7 t8 : Z) : Z :=
  Z.land (Z.land (Z.land (Z.land (Z.land (Z.land (Z.land (Z.land t0 t1) t2) t3) t4) t5) t6) t7)
    (Z.lxor t8 B57).

(** The result of secp521r1_fe_impl_normalizes_to_zero: [(z0 == 0) | (z1 == 0x3FFFFFFFFFFFFFF)]. *)
Definition is_zero_model (z0 z1 : Z) : bool := (z0 =? 0) || (z1 =? N58).

(** ** The loops of secp521r1_fe_impl_normalize *)

(** Iteration [i] of the loops on the array [l]:
    [t[i + 1] += t[i] >> 58; t[i] &= 0x3FFFFFFFFFFFFFF]. *)
Fixpoint loop_step (i : nat) (l : list Z) : list Z :=
  match l with
  | a :: ((b :: l'') as l') =>
      match i with
      | O => Z.land a N58 :: u64_add b (Z.shiftr a 58) :: l''
      | S i' => a :: loop_step i' l'
      end
  | _ => l
  end.

(** The array after the first [n] iterations. *)
Fixpoint loop_state (n : nat) (l : list Z) : list Z :=
  match n with
  | O => l
  | S n' => loop_step n' (loop_state n' l)
  end.

(** [all] after the first [n] iterations of the first loop: [all &= t[i]] at the end of
    iteration [i]. *)
Fixpoint loop_all (n : nat) (l : list Z) : Z :=
  match n with
  | O => N58
  | S n' => Z.land (loop_all n' l) (nth n' (loop_state n l) 0)
  end.
