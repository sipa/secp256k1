(** The rotation of secp256k1_rotr32 (eg_rotr32.v) and the rotation ROTR of FIPS 180-4
    (Sha256.v) are the same function. Mathematics only; no C code here. *)
From Stdlib Require Import ZArith Lia.
Require Import fv521.eg_rotr32 fv521.Sha256.
Local Open Scope Z_scope.

(** For a number of bits that is not a multiple of 32, on every integer. *)
Lemma rotr32_ROTR_pos : forall x n, 0 < n mod 32 -> rotr32 x n = ROTR (n mod 32) x.
Proof.
  intros x n Hn. unfold rotr32, ROTR.
  pose proof (Z.mod_pos_bound n 32 ltac:(lia)) as Hs.
  replace ((- n) mod 32) with (32 - n mod 32); [reflexivity|].
  apply Z.mod_unique_pos with (- (n / 32) - 1); [lia|].
  pose proof (Z.div_mod n 32 ltac:(lia)). lia.
Qed.

(** For every number of bits, on a 32-bit word. *)
Theorem rotr32_ROTR : forall x n, 0 <= x < 2 ^ 32 -> rotr32 x n = ROTR (n mod 32) x.
Proof.
  intros x n Hx.
  pose proof (Z.mod_pos_bound n 32 ltac:(lia)) as Hs.
  destruct (Z.eq_dec (n mod 32) 0) as [E|E]; [|apply rotr32_ROTR_pos; lia].
  unfold rotr32, ROTR. rewrite E.
  assert (E' : (- n) mod 32 = 0).
  { symmetry. apply Z.mod_unique_pos with (- (n / 32)); [lia|].
    pose proof (Z.div_mod n 32 ltac:(lia)). lia. }
  rewrite E'. change (32 - 0) with 32.
  rewrite Z.shiftr_0_r, Z.shiftl_0_r, Z.mod_small by lia.
  rewrite Z.shiftl_mul_pow2, Z.mod_mul by lia.
  rewrite Z.lor_diag, Z.lor_0_r. reflexivity.
Qed.

(** The rotations of SHA256 are by 2 to 25 bits. *)
Corollary rotr32_ROTR_small : forall x n, 0 < n < 32 -> rotr32 x n = ROTR n x.
Proof.
  intros x n Hn. rewrite <- (Z.mod_small n 32) at 2 by lia.
  apply rotr32_ROTR_pos. rewrite Z.mod_small by lia. lia.
Qed.
