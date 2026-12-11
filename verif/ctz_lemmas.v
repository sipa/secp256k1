(** Pure theory for secp256k1_ctz64_var_debruijn (src/util.h): why

      debruijn[(uint64_t)((x & -x) * 0x022FDD63CC95386DU) >> 58]

    is the number of trailing zero bits of a nonzero x.

    [x & -x] is 2^n for that number n ([land_opp_pow2]), so the product is the constant
    shifted left by n bits, modulo 2^64. Its upper six bits [ctz64_index n] are different for
    each n in 0..63, which is what makes the constant a de Bruijn sequence, and the table has n
    at that index ([ctz64_table_index], checked for the 64 values of n by computation). *)
From Stdlib Require Import ZArith Lia Bool List.
Import ListNotations.
Local Open Scope Z_scope.

(** The array debruijn of the function. *)
Definition ctz64_table : list Z :=
  [0; 1; 2; 53; 3; 7; 54; 27; 4; 38; 41; 8; 34; 55; 48; 28;
   62; 5; 39; 46; 44; 42; 22; 9; 24; 35; 59; 56; 49; 18; 29; 11;
   63; 52; 6; 26; 37; 40; 33; 47; 61; 45; 43; 21; 23; 58; 17; 10;
   51; 25; 36; 32; 60; 20; 57; 16; 50; 31; 19; 15; 30; 14; 13; 12].

(** The constant 0x022FDD63CC95386D. *)
Definition ctz64_const : Z := 157587932685088877.

(** The index into the table for an x with n trailing zero bits. *)
Definition ctz64_index (n : Z) : Z := ((2^n * ctz64_const) mod 2^64) / 2^58.

(** Every positive integer is a power of two times an odd number. *)
Lemma ctz_exists : forall x, 0 < x ->
  exists n, 0 <= n /\ (2^n | x) /\ Z.odd (x / 2^n) = true.
Proof.
  intros x Hx. destruct x as [|p|p]; try lia. clear Hx.
  induction p as [p _|p IH|].
  - exists 0. split; [lia|]. split; [exists (Z.pos p~1); lia|].
    rewrite Z.div_1_r. reflexivity.
  - destruct IH as (n & Hn & (k & Hk) & Ho). exists (n + 1).
    assert (E : Z.pos p~0 = Z.pos p * 2) by lia.
    split; [lia|]. rewrite Z.pow_add_r, Z.pow_1_r by lia. split.
    + exists k. rewrite E, Hk. ring.
    + rewrite E, Z.div_mul_cancel_r by lia. exact Ho.
  - exists 0. split; [lia|]. split; [exists 1; lia|]. reflexivity.
Qed.

(** For a nonzero x below 2^64, that power is below 2^64. *)
Lemma ctz_lt_64 : forall x n, 0 < x < 2^64 -> 0 <= n -> (2^n | x) -> n < 64.
Proof.
  intros x n Hx Hn (k & Hk).
  destruct (Z_lt_le_dec n 64) as [|Hge]; [assumption|exfalso].
  assert (2^64 <= 2^n) by (apply Z.pow_le_mono_r; lia).
  assert (0 < k) by nia. nia.
Qed.

(** m & -m is 1 for an odd m: the bits above the lowest one of -m are the opposite of those
    of m. *)
Lemma land_opp_odd : forall m, Z.odd m = true -> Z.land m (- m) = 1.
Proof.
  intros m Hm. apply Z.bits_inj'. intros k Hk. rewrite Z.land_spec.
  destruct (Z.eq_dec k 0) as [->|Hk0].
  - rewrite !Z.bit0_odd, Z.odd_opp, Hm. reflexivity.
  - rewrite Z.bits_opp by lia.
    assert (E : m = 2 * (m / 2) + 1).
    { rewrite (Z.div_mod m 2) at 1 by lia. rewrite Zmod_odd, Hm. reflexivity. }
    assert (Ek : k = Z.succ (k - 1)) by lia.
    replace (Z.pred m) with (2 * (m / 2)) by lia.
    rewrite E at 1. rewrite Ek.
    rewrite Z.testbit_odd_succ, Z.testbit_even_succ by lia.
    rewrite andb_negb_r. symmetry.
    change 1 with (2^0). rewrite Z.pow2_bits_eqb by lia. apply Z.eqb_neq. lia.
Qed.

(** x & -x is the largest power of two that divides x. *)
Lemma land_opp_pow2 : forall x n, 0 <= n -> (2^n | x) -> Z.odd (x / 2^n) = true ->
  Z.land x (- x) = 2^n.
Proof.
  intros x n Hn (k & Hk) Ho. subst x. rewrite Z.div_mul in Ho by lia.
  rewrite <- Z.mul_opp_l, <- !Z.shiftl_mul_pow2, <- Z.shiftl_land by assumption.
  rewrite land_opp_odd by assumption. rewrite Z.shiftl_mul_pow2 by assumption. lia.
Qed.

Lemma ctz64_index_range : forall n, 0 <= ctz64_index n < 64.
Proof.
  intro n. unfold ctz64_index.
  pose proof (Z.mod_pos_bound (2^n * ctz64_const) (2^64) ltac:(lia)) as H.
  split; [apply Z.div_pos; lia|].
  apply Z.div_lt_upper_bound; [lia|]. change (2^58 * 64) with (2^64). lia.
Qed.

(** The entry of the table at the index for n is n. *)
Lemma ctz64_table_index : forall n, 0 <= n < 64 ->
  nth (Z.to_nat (ctz64_index n)) ctz64_table 0 = n.
Proof.
  assert (H : forallb (fun i => nth (Z.to_nat (ctz64_index (Z.of_nat i))) ctz64_table 0 =?
                                Z.of_nat i) (seq 0 64) = true) by (vm_compute; reflexivity).
  intros n Hn. rewrite forallb_forall in H.
  specialize (H (Z.to_nat n)). rewrite Z2Nat.id in H by lia.
  apply Z.eqb_eq, H, in_seq. lia.
Qed.
