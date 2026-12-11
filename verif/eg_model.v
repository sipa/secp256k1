(** The signed-digit multi-comb of secp521r1_ecmult_gen_gej (src/secp521r1/ecmult_gen_impl.h)
    as arithmetic on integers, for the default configuration: 11 blocks, 6 teeth, spacing 8,
    which are 528 bits and tables of 32 points.

    The function computes gn G as comb(d, G/2) + b G for d = gn + scalar_offset, with
    comb(d, P) = sum((2 d[i] - 1) 2^i P, i = 0..527). All points that occur before the last
    addition are multiples of H = G/2, so the model of the loops is an integer: the factor of
    H. [eg_acc d off blk] is that factor after the rounds comb_off = 7, ..., [off] + 1 (with
    their doublings) and the first [blk] blocks of the round [off]; [eg_acc_start],
    [eg_acc_block], [eg_acc_double] and [eg_acc_final] are the steps of the loops. The second
    part has the facts about the bits that the C code computes with. eg_comb.v has the points.
    Nothing here depends on C or on Verifiable C. *)
From Stdlib Require Import ZArith Lia List.
Import ListNotations.
Local Open Scope Z_scope.

(** * Sums *)

(** f 0 + ... + f (n - 1). *)
Fixpoint zsum (f : Z -> Z) (n : nat) : Z :=
  match n with
  | O => 0
  | S k => zsum f k + f (Z.of_nat k)
  end.

Lemma zsum_ext : forall f g n, (forall i, 0 <= i < Z.of_nat n -> f i = g i) -> zsum f n = zsum g n.
Proof.
  intros f g n. induction n as [|n IH]; intros H; cbn [zsum]; [reflexivity|].
  rewrite IH by (intros; apply H; lia). rewrite H by lia. reflexivity.
Qed.

Lemma zsum_add : forall f g n, zsum (fun i => f i + g i) n = zsum f n + zsum g n.
Proof. intros f g n. induction n as [|n IH]; cbn [zsum]; [reflexivity|]. rewrite IH. ring. Qed.

Lemma zsum_scale : forall c f n, zsum (fun i => c * f i) n = c * zsum f n.
Proof. intros c f n. induction n as [|n IH]; cbn [zsum]; [ring|]. rewrite IH. ring. Qed.

Lemma zsum_0 : forall n, zsum (fun _ => 0) n = 0.
Proof. induction n as [|n IH]; cbn [zsum]; [reflexivity|]. rewrite IH. reflexivity. Qed.

(** The first term apart. *)
Lemma zsum_shift : forall f n, zsum f (S n) = f 0 + zsum (fun i => f (i + 1)) n.
Proof.
  intros f n. induction n as [|n IH]; [cbn [zsum Z.of_nat]; ring|].
  change (zsum f (S (S n))) with (zsum f (S n) + f (Z.of_nat (S n))). rewrite IH.
  cbn [zsum]. replace (Z.of_nat n + 1) with (Z.of_nat (S n)) by lia. ring.
Qed.

(** The order of two sums. *)
Lemma zsum_swap : forall (f : Z -> Z -> Z) n m,
  zsum (fun i => zsum (fun j => f i j) m) n = zsum (fun j => zsum (fun i => f i j) n) m.
Proof.
  intros f n m. induction n as [|n IH]; cbn [zsum].
  - symmetry. apply zsum_0.
  - rewrite IH. symmetry. apply zsum_add.
Qed.

(** A sum in two parts. *)
Lemma zsum_app : forall f n m,
  zsum f (n + m) = zsum f n + zsum (fun i => f (Z.of_nat n + i)) m.
Proof.
  intros f n m. induction m as [|m IH]; [rewrite Nat.add_0_r; cbn [zsum]; ring|].
  replace (n + S m)%nat with (S (n + m))%nat by lia. cbn [zsum]. rewrite IH.
  replace (Z.of_nat (n + m)) with (Z.of_nat n + Z.of_nat m) by lia. ring.
Qed.

(** The indices below a b are the q b + r with q < a and r < b. *)
Lemma zsum_prod : forall f (a b : nat),
  zsum f (a * b) = zsum (fun q => zsum (fun r => f (q * Z.of_nat b + r)) b) a.
Proof.
  intros f a b. induction a as [|a IH]; [reflexivity|].
  cbn [zsum]. rewrite <- IH. replace (S a * b)%nat with (a * b + b)%nat by lia.
  rewrite zsum_app. f_equal. apply zsum_ext. intros i _. f_equal. lia.
Qed.

(** * Bits *)

(** Bit [i] of [d], as 0 or 1. *)
Definition bitz (d i : Z) : Z := Z.b2z (Z.testbit d i).

Lemma bitz_range : forall d i, 0 <= bitz d i <= 1.
Proof. intros. unfold bitz. destruct (Z.testbit d i); cbn; lia. Qed.

Lemma bitz_spec : forall d i, 0 <= i -> bitz d i = (d / 2 ^ i) mod 2.
Proof. intros. unfold bitz. apply Z.testbit_spec'. assumption. Qed.

(** One more bit. *)
Lemma mod_pow2_succ : forall d i, 0 <= i -> d mod 2 ^ (i + 1) = d mod 2 ^ i + bitz d i * 2 ^ i.
Proof.
  intros d i Hi. rewrite Z.pow_add_r by lia. change (2 ^ 1) with 2.
  rewrite Z.rem_mul_r by lia. rewrite bitz_spec by assumption. ring.
Qed.

(** The bits of a number that is given as low bits and one more bit. *)
Lemma bitz_low : forall lo b k i, 0 <= i < k -> bitz (lo + b * 2 ^ k) i = bitz lo i.
Proof.
  intros lo b k i Hi. rewrite !bitz_spec by lia.
  replace (2 ^ k) with (2 ^ i * 2 ^ (k - i)) by (rewrite <- Z.pow_add_r by lia; f_equal; lia).
  replace (lo + b * (2 ^ i * 2 ^ (k - i))) with (lo + b * 2 ^ (k - i) * 2 ^ i) by ring.
  rewrite Z.div_add by lia.
  replace (2 ^ (k - i)) with (2 * 2 ^ (k - i - 1))
    by (rewrite <- Z.pow_succ_r by lia; f_equal; lia).
  replace (b * (2 * 2 ^ (k - i - 1))) with (b * 2 ^ (k - i - 1) * 2) by ring.
  apply Z.mod_add. lia.
Qed.

Lemma bitz_high : forall lo b k, 0 <= k -> 0 <= lo < 2 ^ k -> 0 <= b <= 1 ->
  bitz (lo + b * 2 ^ k) k = b.
Proof.
  intros lo b k Hk Hlo Hb. rewrite bitz_spec by lia. rewrite Z.div_add by lia.
  rewrite Z.div_small by lia. rewrite Z.add_0_l. apply Z.mod_small. lia.
Qed.

(** * The comb *)

(** The digit of bit [i] of [d]: 1 for a bit that is set and -1 for one that is not. *)
Definition eg_digit (d i : Z) : Z := 2 * bitz d i - 1.

Lemma eg_digit_cases : forall d i, eg_digit d i = 1 \/ eg_digit d i = -1.
Proof. intros. unfold eg_digit. pose proof (bitz_range d i). lia. Qed.

(** comb(d, P) is (2 d - (2^n - 1)) P for a number d of n bits. *)
Lemma eg_digit_sum : forall d n,
  zsum (fun i => eg_digit d i * 2 ^ i) n = 2 * (d mod 2 ^ Z.of_nat n) - (2 ^ Z.of_nat n - 1).
Proof.
  intros d n. induction n as [|n IH].
  - cbn [zsum Z.of_nat]. rewrite Z.pow_0_r, Z.mod_1_r. reflexivity.
  - cbn [zsum]. rewrite IH. replace (Z.of_nat (S n)) with (Z.of_nat n + 1) by lia.
    rewrite mod_pow2_succ by lia. rewrite Z.pow_add_r by lia. unfold eg_digit. ring.
Qed.

(** The position in the scalar of the tooth [t] of the block [blk] in the round [off]
    (comb_off): the variable bit_pos. *)
Definition eg_pos (blk t off : Z) : Z := (blk * 6 + t) * 8 + off.

(** The definitions below are sealed, like [pt_mul] in Ecm.v: Rocq never unfolds them (a sum
    over 528 bits would appear), and the lemmas [..._eq] state them as equations. *)

(** The bits of [d] that the first [k] rounds of the loop over the teeth gather for the block
    [blk] in the round [off]: bit t is the bit [eg_pos blk t off] of [d]. For [k] = 6 this is
    what the low 6 bits of the variable bits are after the loop. *)
Definition eg_gather_def (d blk off k : Z) : Z :=
  zsum (fun t => bitz d (eg_pos blk t off) * 2 ^ t) (Z.to_nat k).
Definition eg_gather_sealed : {f | f = eg_gather_def}. Proof. eexists. reflexivity. Qed.
Definition eg_gather : Z -> Z -> Z -> Z -> Z := proj1_sig eg_gather_sealed.
Lemma eg_gather_eq : eg_gather = eg_gather_def.
Proof. exact (proj2_sig eg_gather_sealed). Qed.

(** The factor of G/2 for the 6 bits [m] of the block [blk]: the sum of the +-2^i over the
    positions i of its teeth. For m < 32 these are the entries of the table of the block. *)
Definition eg_entry_def (blk m : Z) : Z := zsum (fun t => eg_digit m t * 2 ^ eg_pos blk t 0) 6.
Definition eg_entry_sealed : {f | f = eg_entry_def}. Proof. eexists. reflexivity. Qed.
Definition eg_entry : Z -> Z -> Z := proj1_sig eg_entry_sealed.
Lemma eg_entry_eq : eg_entry = eg_entry_def.
Proof. exact (proj2_sig eg_entry_sealed). Qed.

(** The sum of the entries of the first [k] blocks in the round [off]. *)
Definition eg_row (d off k : Z) : Z :=
  zsum (fun blk => eg_entry blk (eg_gather d blk off 6)) (Z.to_nat k).

(** After [k] rounds of the outer loop (comb_off = 7, ..., 8 - k), without the doubling at
    the end of the last one. *)
Fixpoint eg_rounds (d : Z) (k : nat) : Z :=
  match k with
  | O => 0
  | S k' => 2 * eg_rounds d k' + eg_row d (7 - Z.of_nat k') 11
  end.

Lemma eg_rounds_S : forall d k,
  eg_rounds d (S k) = 2 * eg_rounds d k + eg_row d (7 - Z.of_nat k) 11.
Proof. reflexivity. Qed.

(** After the rounds comb_off = 7, ..., [off] + 1 with their doublings, and the first [blk]
    blocks of the round [off]. *)
Definition eg_acc_def (d off blk : Z) : Z :=
  2 * eg_rounds d (Z.to_nat (7 - off)) + eg_row d off blk.
Definition eg_acc_sealed : {f | f = eg_acc_def}. Proof. eexists. reflexivity. Qed.
Definition eg_acc : Z -> Z -> Z -> Z := proj1_sig eg_acc_sealed.
Lemma eg_acc_eq : eg_acc = eg_acc_def.
Proof. exact (proj2_sig eg_acc_sealed). Qed.

(** ** The steps of the loops *)

Lemma eg_pos_off : forall blk t off, eg_pos blk t off = eg_pos blk t 0 + off.
Proof. intros. unfold eg_pos. lia. Qed.

(** The range of bit_pos. *)
Lemma eg_pos_range : forall blk t off, 0 <= blk < 11 -> 0 <= t < 6 -> 0 <= off < 8 ->
  0 <= eg_pos blk t off < 528.
Proof. intros. unfold eg_pos. lia. Qed.

(** bit_pos += SECP521R1_COMB_SPACING, and the first value for the next block. *)
Lemma eg_pos_tooth : forall blk t off, eg_pos blk (t + 1) off = eg_pos blk t off + 8.
Proof. intros. unfold eg_pos. lia. Qed.

Lemma eg_pos_block : forall blk off, eg_pos (blk + 1) 0 off = eg_pos blk 6 off.
Proof. intros. unfold eg_pos. lia. Qed.

Lemma eg_pos_start : forall off, eg_pos 0 0 off = off.
Proof. intros. unfold eg_pos. lia. Qed.

Lemma eg_gather_0 : forall d blk off, eg_gather d blk off 0 = 0.
Proof. intros. rewrite eg_gather_eq. reflexivity. Qed.

(** One more tooth. *)
Lemma eg_gather_succ : forall d blk off k, 0 <= k ->
  eg_gather d blk off (k + 1) = eg_gather d blk off k + bitz d (eg_pos blk k off) * 2 ^ k.
Proof.
  intros d blk off k Hk. rewrite eg_gather_eq. unfold eg_gather_def.
  replace (Z.to_nat (k + 1)) with (S (Z.to_nat k)) by lia. cbn [zsum].
  rewrite Z2Nat.id by assumption. reflexivity.
Qed.

Lemma eg_gather_range : forall d blk off k, 0 <= k -> 0 <= eg_gather d blk off k < 2 ^ k.
Proof.
  intros d blk off k Hk. pattern k. apply natlike_ind; [|clear k Hk|exact Hk].
  - rewrite eg_gather_0. change (2 ^ 0) with 1. lia.
  - intros k Hk IH. unfold Z.succ. rewrite eg_gather_succ by assumption.
    rewrite Z.pow_add_r by lia. change (2 ^ 1) with 2.
    pose proof (bitz_range d (eg_pos blk k off)). nia.
Qed.

(** Bit t of what was gathered is the bit of the tooth t. *)
Lemma eg_gather_bit : forall d blk off k t, 0 <= t < k ->
  bitz (eg_gather d blk off k) t = bitz d (eg_pos blk t off).
Proof.
  intros d blk off k t Ht. assert (Hk : 0 <= k) by lia. revert t Ht. pattern k.
  apply natlike_ind; [|clear k Hk|exact Hk].
  - intros. lia.
  - intros k Hk IH t Ht. unfold Z.succ in *. rewrite eg_gather_succ by assumption.
    destruct (Z.eq_dec t k) as [-> | Hne].
    + apply bitz_high; [assumption | apply eg_gather_range; assumption | apply bitz_range].
    + rewrite bitz_low by lia. apply IH. lia.
Qed.

Lemma eg_row_0 : forall d off, eg_row d off 0 = 0.
Proof. reflexivity. Qed.

Lemma eg_row_succ : forall d off blk, 0 <= blk ->
  eg_row d off (blk + 1) = eg_row d off blk + eg_entry blk (eg_gather d blk off 6).
Proof.
  intros d off blk Hblk. unfold eg_row.
  replace (Z.to_nat (blk + 1)) with (S (Z.to_nat blk)) by lia. cbn [zsum].
  rewrite Z2Nat.id by assumption. reflexivity.
Qed.

(** Before the first lookup: nothing, which stands for the point at infinity. *)
Lemma eg_acc_start : forall d, eg_acc d 7 0 = 0.
Proof. intros. rewrite eg_acc_eq. reflexivity. Qed.

(** The lookup for the block [blk]. *)
Lemma eg_acc_block : forall d off blk, 0 <= blk ->
  eg_acc d off (blk + 1) = eg_acc d off blk + eg_entry blk (eg_gather d blk off 6).
Proof. intros. rewrite eg_acc_eq. unfold eg_acc_def. rewrite eg_row_succ by assumption. lia. Qed.

(** The doubling after the round [off]. *)
Lemma eg_acc_double : forall d off, 0 < off <= 7 -> eg_acc d (off - 1) 0 = 2 * eg_acc d off 11.
Proof.
  intros d off Hoff. rewrite eg_acc_eq. unfold eg_acc_def. rewrite eg_row_0.
  replace (Z.to_nat (7 - (off - 1))) with (S (Z.to_nat (7 - off))) by lia. cbn [eg_rounds].
  rewrite Z2Nat.id by lia. replace (7 - (7 - off)) with off by lia. lia.
Qed.

(** ** The result of the loops *)

Lemma eg_rounds_sum : forall d k,
  eg_rounds d k = zsum (fun j => 2 ^ j * eg_row d (8 - Z.of_nat k + j) 11) k.
Proof.
  intros d k. induction k as [|k IH]; [reflexivity|].
  cbn [eg_rounds]. rewrite IH. rewrite zsum_shift. rewrite <- zsum_scale.
  change (2 ^ 0) with 1. replace (8 - Z.of_nat (S k) + 0) with (7 - Z.of_nat k) by lia.
  rewrite Z.mul_1_l, Z.add_comm. f_equal. apply zsum_ext. intros j Hj.
  rewrite Z.pow_add_r by lia. change (2 ^ 1) with 2.
  replace (8 - Z.of_nat (S k) + (j + 1)) with (8 - Z.of_nat k + j) by lia. lia.
Qed.

(** The entry for the bits that were gathered, in terms of the bits of [d]. *)
Lemma eg_entry_gather : forall d blk off,
  eg_entry blk (eg_gather d blk off 6) =
  zsum (fun t => eg_digit d (eg_pos blk t off) * 2 ^ eg_pos blk t 0) 6.
Proof.
  intros d blk off. rewrite eg_entry_eq. unfold eg_entry_def. apply zsum_ext. intros t Ht.
  unfold eg_digit. rewrite eg_gather_bit by (cbn in Ht; lia). reflexivity.
Qed.

(** All rounds and blocks: every bit of [d] is used once. *)
Lemma eg_rounds_all : forall d, eg_rounds d 8 = zsum (fun i => eg_digit d i * 2 ^ i) 528.
Proof.
  intros d. rewrite eg_rounds_sum.
  change 528%nat with (66 * 8)%nat. rewrite zsum_prod.
  change 66%nat with (11 * 6)%nat. rewrite zsum_prod.
  (* sum over off of sum over blk of sum over t *)
  transitivity (zsum (fun off => zsum (fun blk => zsum (fun t =>
                  eg_digit d (eg_pos blk t off) * 2 ^ eg_pos blk t off) 6) 11) 8).
  - apply zsum_ext. intros off Hoff. cbn in Hoff. replace (8 - Z.of_nat 8 + off) with off by lia.
    unfold eg_row. change (Z.to_nat 11) with 11%nat. rewrite <- zsum_scale.
    apply zsum_ext. intros blk Hblk. cbn in Hblk. rewrite eg_entry_gather. rewrite <- zsum_scale.
    apply zsum_ext. intros t Ht. cbn in Ht.
    rewrite (eg_pos_off blk t off). rewrite Z.pow_add_r by (unfold eg_pos; lia). lia.
  - rewrite zsum_swap. apply zsum_ext. intros blk Hblk.
    rewrite zsum_swap. apply zsum_ext. intros t Ht. apply zsum_ext. intros off Hoff.
    unfold eg_pos. reflexivity.
Qed.

(** What the loops compute for a scalar [d] of at most 528 bits: comb(d, .). *)
Theorem eg_acc_final : forall d, 0 <= d < 2 ^ 528 -> eg_acc d 0 11 = 2 * d - (2 ^ 528 - 1).
Proof.
  intros d Hd. rewrite eg_acc_eq. unfold eg_acc_def. change (Z.to_nat (7 - 0)) with 7%nat.
  pose proof (eg_rounds_S d 7) as E. change (7 - Z.of_nat 7) with 0 in E. rewrite <- E.
  rewrite eg_rounds_all, eg_digit_sum. change (Z.of_nat 528) with 528.
  rewrite Z.mod_small by assumption. reflexivity.
Qed.

(** ** The entries of the tables, and the lookup *)

(** Bit t of 63 - m is the opposite of bit t of m, for the 6 bits of a lookup. *)
Lemma bitz_compl : forall m t, 0 <= t < 6 -> bitz (63 - m) t = 1 - bitz m t.
Proof.
  intros m t Ht. unfold bitz.
  replace (63 - m) with (Z.lnot m + 1 * 2 ^ 6) by (unfold Z.lnot; lia).
  rewrite <- (Z.mod_pow2_bits_low (Z.lnot m + 1 * 2 ^ 6) 6 t) by lia.
  rewrite Z.mod_add by lia. rewrite Z.mod_pow2_bits_low by lia.
  rewrite Z.lnot_spec by lia. destruct (Z.testbit m t); reflexivity.
Qed.

(** The entry for the bits that are all flipped is the opposite: half of each table is
    enough. *)
Lemma eg_entry_compl : forall blk m, eg_entry blk (63 - m) = - eg_entry blk m.
Proof.
  intros blk m. rewrite eg_entry_eq. unfold eg_entry_def.
  transitivity (-1 * zsum (fun t => eg_digit m t * 2 ^ eg_pos blk t 0) 6); [|lia].
  rewrite <- zsum_scale. apply zsum_ext. intros t Ht. cbn in Ht.
  unfold eg_digit. rewrite bitz_compl by lia. lia.
Qed.

(** The index and the sign of a lookup, from the 6 bits [m]: sign is bit 5, and abs is m
    without it, flipped if sign is set. The entry for m is the entry abs of the table, or its
    opposite. *)
Lemma eg_entry_lookup : forall blk m sign abs, 0 <= m < 64 -> sign = m / 32 ->
  abs = (if sign =? 1 then 63 - m else m) ->
  0 <= abs < 32 /\ eg_entry blk m = (if sign =? 1 then - eg_entry blk abs else eg_entry blk abs).
Proof.
  intros blk m sign abs Hm -> ->.
  assert (Hs : m / 32 = 0 \/ m / 32 = 1).
  { assert (0 <= m / 32 < 2) by (split; [apply Z.div_pos; lia | apply Z.div_lt_upper_bound; lia]).
    lia. }
  assert (E := Z.div_mod m 32 ltac:(lia)). assert (R := Z.mod_pos_bound m 32 ltac:(lia)).
  destruct Hs as [Hs | Hs]; rewrite Hs in *.
  - change (0 =? 1) with false. cbv iota. split; [lia | reflexivity].
  - change (1 =? 1) with true. cbv iota. split; [lia|]. rewrite eg_entry_compl. lia.
Qed.

(** The entries are not multiples of n (and so the points of the tables are not the point at
    infinity): they are 2^(48 blk) times a number of 41 bits that is not 0. *)
Lemma eg_entry_factor : forall blk m, 0 <= blk ->
  eg_entry blk m = 2 ^ (48 * blk) * zsum (fun t => eg_digit m t * 2 ^ (8 * t)) 6.
Proof.
  intros blk m Hblk. rewrite eg_entry_eq. unfold eg_entry_def. rewrite <- zsum_scale.
  apply zsum_ext. intros t Ht.
  cbn in Ht. unfold eg_pos. replace ((blk * 6 + t) * 8 + 0) with (48 * blk + 8 * t) by lia.
  rewrite Z.pow_add_r by lia. lia.
Qed.

Lemma eg_entry_range : forall blk m, 0 <= blk < 11 ->
  0 < Z.abs (eg_entry blk m) < 2 ^ 520 + 2 ^ 513.
Proof.
  intros blk m Hblk. rewrite eg_entry_factor by lia.
  set (S := zsum _ 6).
  assert (HS : 2 ^ 39 <= Z.abs S < 2 ^ 40 + 2 ^ 33).
  { unfold S. cbn [zsum Z.of_nat Pos.of_succ_nat Pos.succ]. change (8 * 0) with 0.
    change (8 * 1) with 8. change (8 * 2) with 16. change (8 * 3) with 24.
    change (8 * 4) with 32. change (8 * 5) with 40.
    destruct (eg_digit_cases m 0) as [-> | ->]; destruct (eg_digit_cases m 1) as [-> | ->];
      destruct (eg_digit_cases m 2) as [-> | ->]; destruct (eg_digit_cases m 3) as [-> | ->];
      destruct (eg_digit_cases m 4) as [-> | ->]; destruct (eg_digit_cases m 5) as [-> | ->];
      vm_compute; (split; [discriminate | reflexivity]). }
  clearbody S.
  assert (P : 0 < 2 ^ (48 * blk) <= 2 ^ 480)
    by (split; [apply Z.pow_pos_nonneg; lia | apply Z.pow_le_mono_r; lia]).
  rewrite Z.abs_mul. rewrite (Z.abs_eq (2 ^ (48 * blk))) by lia.
  change (2 ^ 520 + 2 ^ 513) with (2 ^ 480 * (2 ^ 40 + 2 ^ 33)).
  set (p := 2 ^ (48 * blk)) in *. clearbody p. set (a := Z.abs S) in *. clearbody a.
  split.
  - apply Z.mul_pos_pos; [lia|]. assert (0 < 2 ^ 39) by reflexivity. lia.
  - apply Z.le_lt_trans with (2 ^ 480 * a).
    + apply Z.mul_le_mono_nonneg_r; [|lia]. assert (0 < 2 ^ 39) by reflexivity. lia.
    + apply Z.mul_lt_mono_pos_l; [reflexivity|]. lia.
Qed.

(** * The bits that the C code computes with *)

(** ** The array recoded *)

(** The word [i] of the array recoded: the bits 32 i, ..., 32 i + 31 of [d]. *)
Definition eg_word (d i : Z) : Z := (d / 2 ^ (32 * i)) mod 2 ^ 32.

Lemma eg_word_range : forall d i, 0 <= eg_word d i < 2 ^ 32.
Proof. intros. unfold eg_word. apply Z.mod_pos_bound. reflexivity. Qed.

(** What secp521r1_scalar_get_bits_limb32(&d, 32 * i, count) returns in the loop that fills
    the array: count is 32, and for the last word (i = 16) it is 521 - 32 i = 9, which makes
    no difference for a scalar of 521 bits. *)
Lemma eg_word_last : forall d i, 0 <= d < 2 ^ 521 -> 0 <= i -> 0 < 521 - 32 * i <= 32 ->
  (d / 2 ^ (32 * i)) mod 2 ^ (521 - 32 * i) = eg_word d i.
Proof.
  intros d i Hd Hi Hc. unfold eg_word.
  assert (H : 0 <= d / 2 ^ (32 * i) < 2 ^ (521 - 32 * i)).
  { split; [apply Z.div_pos; [lia | apply Z.pow_pos_nonneg; lia]|].
    apply Z.div_lt_upper_bound; [apply Z.pow_pos_nonneg; lia|].
    rewrite <- Z.pow_add_r by lia. replace (32 * i + (521 - 32 * i)) with 521 by lia. lia. }
  assert (2 ^ (521 - 32 * i) <= 2 ^ 32) by (apply Z.pow_le_mono_r; lia).
  rewrite !Z.mod_small by lia. reflexivity.
Qed.

(** Bit [pos] of [d] in the array: recoded[bit_pos >> 5], bit bit_pos & 0x1f. *)
Lemma eg_word_bit : forall d pos, 0 <= pos ->
  Z.testbit (eg_word d (Z.shiftr pos 5)) (Z.land pos 31) = Z.testbit d pos.
Proof.
  intros d pos Hpos. unfold eg_word.
  rewrite Z.shiftr_div_pow2 by lia. change 31 with (Z.ones 5). rewrite Z.land_ones by lia.
  change (2 ^ 5) with 32.
  assert (E := Z.div_mod pos 32 ltac:(lia)). assert (R := Z.mod_pos_bound pos 32 ltac:(lia)).
  assert (Q : 0 <= pos / 32) by (apply Z.div_pos; lia).
  rewrite Z.mod_pow2_bits_low by lia. rewrite <- Z.shiftr_div_pow2 by lia.
  rewrite Z.shiftr_spec by lia. f_equal. lia.
Qed.

(** ** The loop over the teeth *)

(** Numbers with the same low bits. *)
Lemma mod_pow2_ext : forall a b t, 0 <= t ->
  (forall j, 0 <= j < t -> Z.testbit a j = Z.testbit b j) -> a mod 2 ^ t = b mod 2 ^ t.
Proof.
  intros a b t Ht H. apply Z.bits_inj'. intros j Hj.
  destruct (Z.lt_ge_cases j t).
  - rewrite !Z.mod_pow2_bits_low by lia. apply H. lia.
  - rewrite !Z.mod_pow2_bits_high by lia. reflexivity.
Qed.

Lemma testbit_1_shiftl : forall t j, 0 <= t -> 0 <= j -> Z.testbit (Z.shiftl 1 t) j = (j =? t).
Proof.
  intros t j Ht Hj. rewrite Z.shiftl_spec by lia.
  destruct (Z.eqb_spec j t) as [-> | Hne].
  - rewrite Z.sub_diag. reflexivity.
  - destruct (Z.lt_ge_cases j t).
    + apply Z.testbit_neg_r. lia.
    + apply Z.bits_above_log2; [lia|]. change (Z.log2 1) with 0. lia.
Qed.

(** One round: bits &= ~(1 << tooth); bits ^= bitdata << tooth. The bits below [tooth] stay,
    and bit [tooth] becomes bit 0 of bitdata. The bits above are of no interest. *)
Lemma eg_tooth_step : forall bits bitdata tooth, 0 <= tooth < 32 ->
  Z.lxor (Z.land bits (Z.lnot (Z.shiftl 1 tooth) mod 2 ^ 32)) (Z.shiftl bitdata tooth mod 2 ^ 32)
    mod 2 ^ (tooth + 1) =
  bits mod 2 ^ tooth + bitz bitdata 0 * 2 ^ tooth.
Proof.
  intros bits bitdata tooth Ht.
  set (r := Z.lxor _ _).
  assert (B : forall j, 0 <= j <= tooth -> Z.testbit r j =
            xorb (Z.testbit bits j && negb (j =? tooth)) (Z.testbit bitdata (j - tooth))).
  { intros j Hj. unfold r. rewrite Z.lxor_spec, Z.land_spec.
    rewrite !Z.mod_pow2_bits_low by lia. rewrite Z.lnot_spec by lia.
    rewrite testbit_1_shiftl by lia. rewrite Z.shiftl_spec by lia. reflexivity. }
  rewrite mod_pow2_succ by lia. f_equal.
  - apply mod_pow2_ext; [lia|]. intros j Hj. rewrite B by lia.
    destruct (Z.eqb_spec j tooth); [lia|]. rewrite (Z.testbit_neg_r bitdata) by lia.
    rewrite Bool.andb_true_r. apply Bool.xorb_false_r.
  - f_equal. unfold bitz. f_equal. rewrite B by lia. rewrite Z.eqb_refl, Z.sub_diag.
    rewrite Bool.andb_false_r. reflexivity.
Qed.

(** The invariant of the loop over the teeth, for the next round: the low bits of the variable
    bits are the bits gathered so far, and bit 0 of bitdata is the bit of the next tooth. *)
Lemma eg_gather_step : forall d blk off bits bitdata tooth, 0 <= tooth < 32 ->
  bits mod 2 ^ tooth = eg_gather d blk off tooth ->
  Z.testbit bitdata 0 = Z.testbit d (eg_pos blk tooth off) ->
  Z.lxor (Z.land bits (Z.lnot (Z.shiftl 1 tooth) mod 2 ^ 32)) (Z.shiftl bitdata tooth mod 2 ^ 32)
    mod 2 ^ (tooth + 1) =
  eg_gather d blk off (tooth + 1).
Proof.
  intros d blk off bits bitdata tooth Ht Hbits Hbit.
  rewrite eg_tooth_step by assumption. rewrite eg_gather_succ by lia.
  rewrite Hbits. unfold bitz. rewrite Hbit. reflexivity.
Qed.

(** ** sign and abs *)

(** sign = (bits >> 5) & 1. *)
Lemma eg_sign_eq : forall bits, 0 <= bits -> Z.land (Z.shiftr bits 5) 1 = (bits mod 64) / 32.
Proof.
  intros bits Hb. change 1 with (Z.ones 1). rewrite Z.land_ones by lia.
  rewrite Z.shiftr_div_pow2 by lia. change (2 ^ 5) with 32. change (2 ^ 1) with 2.
  change 64 with (32 * 2). rewrite Z.rem_mul_r by lia.
  rewrite Z.mul_comm, Z.div_add by lia. rewrite (Z.div_small (bits mod 32)); [reflexivity|].
  apply Z.mod_pos_bound. lia.
Qed.

(** bits ^ 0xffffffff, for a number of 32 bits. *)
Lemma lxor_ones_32 : forall a, 0 <= a < 2 ^ 32 -> Z.lxor a (2 ^ 32 - 1) = 2 ^ 32 - 1 - a.
Proof.
  intros a Ha. replace (2 ^ 32 - 1 - a) with ((Z.lnot a) mod 2 ^ 32).
  2:{ symmetry. apply (Z.mod_unique (Z.lnot a) (2 ^ 32) (-1)); unfold Z.lnot; lia. }
  apply Z.bits_inj'. intros j Hj. rewrite Z.lxor_spec.
  change (2 ^ 32 - 1) with (Z.ones 32).
  destruct (Z.lt_ge_cases j 32).
  - rewrite Z.ones_spec_low by lia. rewrite Z.mod_pow2_bits_low by lia.
    rewrite Z.lnot_spec by lia. apply Bool.xorb_true_r.
  - rewrite Z.ones_spec_high by lia. rewrite Z.mod_pow2_bits_high by lia.
    rewrite Bool.xorb_false_r. apply Z.bits_above_log2; [lia|].
    destruct (Z.eq_dec a 0) as [-> | Hne]; [cbn; lia|].
    apply Z.log2_lt_pow2; [lia|]. apply Z.lt_le_trans with (2 ^ 32); [lia|].
    apply Z.pow_le_mono_r; lia.
Qed.

(** abs = (bits ^ -sign) & 31, with the unsigned -sign. *)
Lemma eg_abs_eq : forall bits sign, 0 <= bits < 2 ^ 32 -> sign = (bits mod 64) / 32 ->
  Z.land (Z.lxor bits ((- sign) mod 2 ^ 32)) 31 =
  (if sign =? 1 then 63 - bits mod 64 else bits mod 64).
Proof.
  intros bits sign Hb ->.
  assert (R := Z.mod_pos_bound bits 64 ltac:(lia)).
  assert (E : bits mod 64 = bits mod 32 + 32 * ((bits / 32) mod 2)).
  { change 64 with (32 * 2). apply Z.rem_mul_r; lia. }
  assert (R32 := Z.mod_pos_bound bits 32 ltac:(lia)).
  assert (R2 := Z.mod_pos_bound (bits / 32) 2 ltac:(lia)).
  assert (Hs : (bits mod 64) / 32 = (bits / 32) mod 2).
  { rewrite E. rewrite Z.mul_comm, Z.div_add by lia. rewrite Z.div_small by lia. reflexivity. }
  rewrite Hs. change 31 with (Z.ones 5). rewrite Z.land_ones by lia. change (2 ^ 5) with 32.
  assert (C : (bits / 32) mod 2 = 0 \/ (bits / 32) mod 2 = 1) by lia.
  destruct C as [C | C]; rewrite C in *.
  - change (- 0 mod 2 ^ 32) with 0. rewrite Z.lxor_0_r. change (0 =? 1) with false. cbv iota. lia.
  - change (- (1) mod 2 ^ 32) with (2 ^ 32 - 1). rewrite lxor_ones_32 by assumption.
    change (1 =? 1) with true. cbv iota.
    assert (D := Z.div_mod bits 32 ltac:(lia)).
    symmetry. apply (Z.mod_unique (2 ^ 32 - 1 - bits) 32 (2 ^ 27 - 1 - bits / 32)); [lia|].
    change (2 ^ 32) with (32 * 2 ^ 27). lia.
Qed.

(** The lookup for a block, in the terms of the C code: with the 6 bits of [bits] that were
    gathered, sign is 0 or 1, abs is an index of the table, and the entry for the bits is the
    entry abs of the table, or its opposite if sign is 1. *)
Lemma eg_lookup : forall d blk off bits sign abs, 0 <= bits < 2 ^ 32 ->
  bits mod 2 ^ 6 = eg_gather d blk off 6 ->
  sign = Z.land (Z.shiftr bits 5) 1 ->
  abs = Z.land (Z.lxor bits ((- sign) mod 2 ^ 32)) 31 ->
  (sign = 0 \/ sign = 1) /\ 0 <= abs < 32 /\
  eg_entry blk (eg_gather d blk off 6) =
  (if sign =? 1 then - eg_entry blk abs else eg_entry blk abs).
Proof.
  intros d blk off bits sign abs Hb Hg Hs Ha. change (2 ^ 6) with 64 in Hg.
  rewrite eg_sign_eq in Hs by lia. rewrite (eg_abs_eq bits sign Hb Hs) in Ha.
  assert (R := Z.mod_pos_bound bits 64 ltac:(lia)).
  destruct (eg_entry_lookup blk (bits mod 64) sign abs R Hs Ha) as [Habs He].
  rewrite <- Hg. split; [|split; assumption].
  assert (0 <= sign < 2); [|lia].
  subst sign. split; [apply Z.div_pos; lia | apply Z.div_lt_upper_bound; lia].
Qed.
