(** Pure facts for secp521r1_scalar_split_261 (src/secp521r1/scalar_9x64_impl.h): the limbs
    that it computes, and the values of these limbs. *)
From Stdlib Require Import ZArith Zcomplements List Lia.
Require Import fv521.Word fv521.Sc fv521.word_lemmas fv521.inv_lemmas.
Import ListNotations.
Local Open Scope Z_scope.

Ltac split_Forall_cons :=
  repeat match goal with
  | H : Forall _ (_ :: _) |- _ => apply Forall_cons_iff in H; destruct H as [? H]
  end.

(** ** Shifts whose result is cut off at 64 bits *)

(** [(x >> s | y << k) mod 2^64] for [x] below [2^(s+k)]. *)
Lemma repack_mod64 : forall x y s k, 0 <= s -> 0 <= k <= 64 -> 0 <= x < 2^(s+k) -> 0 <= y ->
  (Z.lor (Z.shiftr x s) (Z.shiftl y k)) mod 2^64 = x / 2^s + (y mod 2^(64-k)) * 2^k /\
  0 <= x / 2^s + (y mod 2^(64-k)) * 2^k < 2^64.
Proof.
  intros x y s k Hs Hk Hx Hy.
  rewrite <- (land_ones (Z.lor (Z.shiftr x s) (Z.shiftl y k)) 64) by lia.
  apply repack; assumption.
Qed.

Ltac use_repack64 x y s k :=
  let E := fresh "E" in let B := fresh "B" in
  destruct (repack_mod64 x y s k ltac:(lia) ltac:(lia) ltac:(simpl Z.add; lia) ltac:(lia))
    as [E B];
  simpl Z.sub in E, B.

(** ** The two parts of a scalar: bits 0 to 260, and the bits from 261 on *)

(** The limbs that secp521r1_scalar_split_261 computes. *)
Definition sc_split_lo_limbs (l : list Z) : list Z :=
  match l with
  | [k0; k1; k2; k3; k4; k5; k6; k7; k8] => [k0; k1; k2; k3; Z.land k4 31; 0; 0; 0; 0]
  | _ => []
  end.

Definition sc_split_hi_limbs (l : list Z) : list Z :=
  match l with
  | [k0; k1; k2; k3; k4; k5; k6; k7; k8] =>
      [(Z.lor (Z.shiftr k4 5) (Z.shiftl k5 59)) mod 2^64;
       (Z.lor (Z.shiftr k5 5) (Z.shiftl k6 59)) mod 2^64;
       (Z.lor (Z.shiftr k6 5) (Z.shiftl k7 59)) mod 2^64;
       (Z.lor (Z.shiftr k7 5) (Z.shiftl k8 59)) mod 2^64;
       Z.shiftr k8 5; 0; 0; 0; 0]
  | _ => []
  end.

(** Their values are the remainder and the quotient of the division by 2^261. *)
Lemma sc_split_261_correct : forall k0 k1 k2 k3 k4 k5 k6 k7 k8,
  Forall (fun a => 0 <= a < 2^64) [k0; k1; k2; k3; k4; k5; k6; k7; k8] ->
  Zlength (sc_split_lo_limbs [k0; k1; k2; k3; k4; k5; k6; k7; k8]) = 9 /\
  Zlength (sc_split_hi_limbs [k0; k1; k2; k3; k4; k5; k6; k7; k8]) = 9 /\
  Forall (fun a => 0 <= a < 2^64) (sc_split_lo_limbs [k0; k1; k2; k3; k4; k5; k6; k7; k8]) /\
  limbs_val (sc_split_lo_limbs [k0; k1; k2; k3; k4; k5; k6; k7; k8]) =
  limbs_val [k0; k1; k2; k3; k4; k5; k6; k7; k8] mod 2^261 /\
  Forall (fun a => 0 <= a < 2^64) (sc_split_hi_limbs [k0; k1; k2; k3; k4; k5; k6; k7; k8]) /\
  limbs_val (sc_split_hi_limbs [k0; k1; k2; k3; k4; k5; k6; k7; k8]) =
  limbs_val [k0; k1; k2; k3; k4; k5; k6; k7; k8] / 2^261.
Proof.
  intros k0 k1 k2 k3 k4 k5 k6 k7 k8 Hr.
  split_Forall_cons. clear Hr.
  split; [reflexivity|]. split; [reflexivity|].
  unfold sc_split_lo_limbs, sc_split_hi_limbs.
  assert (E4 : Z.land k4 31 = k4 mod 2^5) by (apply (land_ones k4 5); lia).
  use_repack64 k4 k5 5 59. use_repack64 k5 k6 5 59. use_repack64 k6 k7 5 59.
  use_repack64 k7 k8 5 59.
  destruct (shiftr_bound k8 5 59 ltac:(lia) ltac:(lia) ltac:(simpl Z.add; lia)) as [E8 B8].
  rewrite E4, E, E0, E1, E2, E8.
  pose proof (Z.mod_pos_bound k4 (2^5) ltac:(lia)) as B4.
  set (lo := limbs_val [k0; k1; k2; k3; k4 mod 2^5; 0; 0; 0; 0]).
  set (hi := limbs_val [k4 / 2^5 + k5 mod 2^5 * 2^59; k5 / 2^5 + k6 mod 2^5 * 2^59;
                        k6 / 2^5 + k7 mod 2^5 * 2^59; k7 / 2^5 + k8 mod 2^5 * 2^59;
                        k8 / 2^5; 0; 0; 0; 0]).
  assert (Hlo : 0 <= lo < 2^261) by (subst lo; cbn [limbs_val]; lia).
  assert (Hsum : limbs_val [k0; k1; k2; k3; k4; k5; k6; k7; k8] = 2^261 * hi + lo).
  { subst lo hi. cbn [limbs_val]. Z.div_mod_to_equations. lia. }
  split; [repeat (apply Forall_cons; [lia|]); apply Forall_nil|].
  split; [apply Z.mod_unique_pos with hi; assumption|].
  split; [repeat (apply Forall_cons; [lia|]); apply Forall_nil|].
  apply Z.div_unique_pos with lo; assumption.
Qed.

(** Both parts of a scalar are scalars. *)
Lemma sc_split_261_range : forall x, 0 <= x < n521 ->
  0 <= x mod 2^261 < n521 /\ 0 <= x / 2^261 < n521.
Proof.
  intros x Hx. pose proof n521_range as Hn.
  pose proof (Z.mod_pos_bound x (2^261) ltac:(lia)).
  assert (0 <= x / 2^261 <= x).
  { split; [apply Z.div_pos; lia|]. apply Z.div_le_upper_bound; lia. }
  lia.
Qed.
