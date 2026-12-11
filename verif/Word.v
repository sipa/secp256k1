(** Integer models of the machine operations that the field code uses.

    64-bit values and the values of the emulated 128-bit integers are modelled by nonnegative
    integers. Every operation that can wrap around in C wraps around here as well, so that a
    function of the C code and its model in terms of these operations correspond statement by
    statement, without any reasoning about ranges. That the operations do not in fact wrap
    around is proven about the models. *)
From Stdlib Require Import ZArith Lia.
Local Open Scope Z_scope.

(** uint64_t arithmetic. *)
Definition u64_add (x y : Z) : Z := (x + y) mod 2^64.
Definition u64_sub (x y : Z) : Z := (x - y) mod 2^64.
Definition u64_mul (x y : Z) : Z := (x * y) mod 2^64.

(** The operations of int128.h on a secp256k1_uint128 with value c. The specifications of the C
    functions (spec_int128.v) are stated with them; verif_i128.v proves those. *)
Definition u128_mul (a b : Z) : Z := a * b.
Definition u128_accum_mul (c a b : Z) : Z := (c + a * b) mod 2^128.
Definition u128_accum_u64 (c a : Z) : Z := (c + a) mod 2^128.
Definition u128_rshift (c n : Z) : Z := c / 2^n.
Definition u128_to_u64 (c : Z) : Z := c mod 2^64.

Lemma u64_add_range : forall x y, 0 <= u64_add x y < 2^64.
Proof. intros; unfold u64_add; apply Z.mod_pos_bound; reflexivity. Qed.
Lemma u64_sub_range : forall x y, 0 <= u64_sub x y < 2^64.
Proof. intros; unfold u64_sub; apply Z.mod_pos_bound; reflexivity. Qed.
Lemma u64_mul_range : forall x y, 0 <= u64_mul x y < 2^64.
Proof. intros; unfold u64_mul; apply Z.mod_pos_bound; reflexivity. Qed.
Lemma u128_mul_range : forall a b, 0 <= a < 2^64 -> 0 <= b < 2^64 -> 0 <= u128_mul a b < 2^128.
Proof. intros; unfold u128_mul; nia. Qed.
Lemma u128_accum_mul_range : forall c a b, 0 <= u128_accum_mul c a b < 2^128.
Proof. intros; unfold u128_accum_mul; apply Z.mod_pos_bound; reflexivity. Qed.
Lemma u128_accum_u64_range : forall c a, 0 <= u128_accum_u64 c a < 2^128.
Proof. intros; unfold u128_accum_u64; apply Z.mod_pos_bound; reflexivity. Qed.
Lemma u128_rshift_range_gen : forall c n k, 0 <= c < k -> 0 <= n -> 0 <= c / 2^n < k.
Proof.
  intros c n k Hc Hn. assert (0 < 2^n) by (apply Z.pow_pos_nonneg; lia). split.
  - apply Z.div_pos; lia.
  - apply Z.le_lt_trans with c; [|lia]. apply Z.div_le_upper_bound; [lia|]. nia.
Qed.
Lemma u128_rshift_range : forall c n, 0 <= c < 2^128 -> 0 <= n -> 0 <= u128_rshift c n < 2^128.
Proof. intros; unfold u128_rshift. apply u128_rshift_range_gen; assumption. Qed.
Lemma u128_to_u64_range : forall c, 0 <= u128_to_u64 c < 2^64.
Proof. intros; unfold u128_to_u64; apply Z.mod_pos_bound; reflexivity. Qed.
