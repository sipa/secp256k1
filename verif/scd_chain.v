(** Arithmetic of secp521r1_scalar_negate and secp521r1_scalar_half
    (src/secp521r1/scalar_9x64_impl.h): a chain of additions of two lists of limbs with a 128-bit
    accumulator, and the two sums that these functions compute with it. No C code here. *)
From Stdlib Require Import ZArith List Lia Bool.
Require Import VST.zlist.sublist.
Require Import fv521.Word fv521.Sc fv521.word_lemmas.
Import ListNotations.
Local Open Scope Z_scope.

(** ** Limbs *)

Lemma pow64_succ : forall i, 0 <= i -> 2^(64 * (i + 1)) = 2^(64 * i) * 2^64.
Proof. intros. replace (64 * (i + 1)) with (64 * i + 64) by lia. apply Z.pow_add_r; lia. Qed.

Lemma limbs_val_snoc : forall l a, limbs_val (l ++ [a]) = limbs_val l + 2^(64 * Zlength l) * a.
Proof.
  intros. rewrite limbs_val_app, <- Zlength_correct. cbn [limbs_val]. f_equal. f_equal. lia.
Qed.

Lemma limbs_val_sublist_succ : forall l i, 0 <= i < Zlength l ->
  limbs_val (sublist 0 (i + 1) l) = limbs_val (sublist 0 i l) + 2^(64 * i) * Znth i l.
Proof.
  intros l i Hi. rewrite (sublist_last_1 0 i l) by lia. rewrite limbs_val_snoc.
  rewrite Zlength_sublist by lia. do 3 f_equal. lia.
Qed.

Lemma limbs_val_range9 : forall l, Zlength l = 9 -> Forall (fun a => 0 <= a < 2^64) l ->
  0 <= limbs_val l < 2^576.
Proof.
  intros l Hlen Hl. pose proof (limbs_val_range l Hl) as H.
  rewrite <- Zlength_correct, Hlen in H. exact H.
Qed.

Lemma sc_limbs_Zlength' : forall x, Zlength (sc_limbs x) = 9.
Proof. intro. rewrite Zlength_correct, sc_limbs_length. reflexivity. Qed.

(** Limb [i] of [x]. *)
Lemma Znth_sc_limbs' : forall x i, 0 <= i < 9 ->
  Znth i (sc_limbs x) = (x / 2^(64 * i)) mod 2^64.
Proof.
  intros x i Hi. rewrite <- nth_Znth by (rewrite sc_limbs_Zlength'; lia).
  unfold sc_limbs. rewrite limbs_of_nth by lia. rewrite Z2Nat.id by lia. reflexivity.
Qed.

Lemma n521_lt_576 : n521 < 2^576.
Proof. reflexivity. Qed.

(** ** A chain of additions *)

(** The state of the loop "t += la[i]; t += lb[i]; r[i] = low 64 bits of t; t >>= 64" before
    iteration [i], for an accumulator that starts with [c0]: [lr] are the limbs written so far
    and [c] is the accumulator. *)
Definition chain_inv (c0 : Z) (la lb : list Z) (i : Z) (lr : list Z) (c : Z) : Prop :=
  Zlength lr = i /\ Forall (fun a => 0 <= a < 2^64) lr /\ 0 <= c <= 2 /\
  limbs_val lr + 2^(64 * i) * c = c0 + limbs_val (sublist 0 i la) + limbs_val (sublist 0 i lb).

Lemma chain_inv_init : forall c0 la lb, 0 <= c0 <= 2 -> chain_inv c0 la lb 0 [] c0.
Proof.
  intros c0 la lb Hc. unfold chain_inv. rewrite !sublist_nil. cbn [limbs_val].
  split; [reflexivity|]. split; [constructor|]. split; [exact Hc|].
  change (2^(64 * 0)) with 1. lia.
Qed.

Lemma chain_inv_Zlength : forall c0 la lb i lr c, chain_inv c0 la lb i lr c -> Zlength lr = i.
Proof. intros c0 la lb i lr c H. apply H. Qed.

Lemma chain_inv_carry : forall c0 la lb i lr c, chain_inv c0 la lb i lr c -> 0 <= c < 2^64.
Proof. intros c0 la lb i lr c (_ & _ & H & _). lia. Qed.

(** One iteration, in the terms that the symbolic execution of the C code leaves. *)
Lemma chain_inv_step : forall c0 la lb i lr c,
  chain_inv c0 la lb i lr c -> 0 <= i < Zlength la -> i < Zlength lb ->
  0 <= Znth i la < 2^64 -> 0 <= Znth i lb < 2^64 ->
  chain_inv c0 la lb (i + 1)
    (lr ++ [u128_to_u64 (u128_accum_u64 (u128_accum_u64 c (Znth i la)) (Znth i lb))])
    (u128_rshift (u128_accum_u64 (u128_accum_u64 c (Znth i la)) (Znth i lb)) 64).
Proof.
  intros c0 la lb i lr c (Hlen & Hr & Hc & Heq) Hi Hi' Ha Hb.
  unfold chain_inv. rewrite !limbs_val_sublist_succ by lia.
  set (a := Znth i la) in *. set (b := Znth i lb) in *.
  assert (Hs : u128_accum_u64 (u128_accum_u64 c a) b = c + a + b).
  { unfold u128_accum_u64. rewrite (Z.mod_small (c + a)) by lia. apply Z.mod_small. lia. }
  rewrite Hs. unfold u128_to_u64, u128_rshift.
  assert (Hdm : c + a + b = 2^64 * ((c + a + b) / 2^64) + (c + a + b) mod 2^64)
    by (apply Z.div_mod; lia).
  assert (Hm : 0 <= (c + a + b) mod 2^64 < 2^64) by (apply Z.mod_pos_bound; lia).
  set (q := (c + a + b) / 2^64) in *. set (r := (c + a + b) mod 2^64) in *.
  split; [|split; [|split]].
  - rewrite Zlength_app, Zlength_cons, Zlength_nil. lia.
  - apply Forall_app. split; [assumption | constructor; [exact Hm | constructor]].
  - lia.
  - rewrite limbs_val_snoc, Hlen, pow64_succ by lia.
    set (P := 2^(64 * i)) in *.
    assert (HP : P * (c + a + b) = P * (2^64 * q + r)) by (f_equal; exact Hdm).
    lia.
Qed.

(** ** secp521r1_scalar_negate *)

(** [~a] for 64 bits. *)
Definition lnot64 (a : Z) : Z := 2^64 - 1 - a.

Lemma lnot64_range : forall a, 0 <= a < 2^64 -> 0 <= lnot64 a < 2^64.
Proof. unfold lnot64; lia. Qed.

Lemma limbs_val_lnot : forall l, limbs_val (map lnot64 l) = 2^(64 * Zlength l) - 1 - limbs_val l.
Proof.
  induction l as [|a l IH].
  - reflexivity.
  - cbn [map limbs_val]. rewrite IH, Zlength_cons. unfold Z.succ.
    rewrite pow64_succ by apply Zlength_nonneg. unfold lnot64. ring.
Qed.

(** The mask of the result: all bits, or none for 0. *)
Definition neg_mask (x : Z) : Z := if x =? 0 then 0 else 2^64 - 1.

Lemma map_land_ones : forall l, Forall (fun a => 0 <= a < 2^64) l ->
  map (fun v => Z.land v (2^64 - 1)) l = l.
Proof.
  induction 1 as [|a l Ha _ IH]; cbn [map]; [reflexivity|].
  rewrite IH. f_equal. rewrite (land_ones a 64) by lia. apply Z.mod_small. exact Ha.
Qed.

Lemma limbs_val_land_0 : forall l, limbs_val (map (fun v => Z.land v 0) l) = 0.
Proof.
  induction l as [|a l IH]; cbn [map limbs_val]; [reflexivity|].
  rewrite IH, Z.land_0_r. reflexivity.
Qed.

Lemma Forall_land_0 : forall l,
  Forall (fun a => 0 <= a < 2^64) (map (fun v => Z.land v 0) l).
Proof.
  induction l as [|a l IH]; cbn [map]; constructor; [|exact IH].
  rewrite Z.land_0_r. lia.
Qed.

(** After the loop of secp521r1_scalar_negate: the limbs are those of -x modulo n. *)
Lemma neg_chain_final : forall x lr c, 0 <= x < n521 ->
  chain_inv 1 (map lnot64 (sc_limbs x)) sc_order_limbs 9 lr c ->
  Zlength (map (fun v => Z.land v (neg_mask x)) lr) = 9 /\
  Forall (fun a => 0 <= a < 2^64) (map (fun v => Z.land v (neg_mask x)) lr) /\
  limbs_val (map (fun v => Z.land v (neg_mask x)) lr) = (- x) mod n521.
Proof.
  intros x lr c Hx (Hlen & Hr & Hc & Heq).
  pose proof (sc_limbs_Zlength' x) as Hl.
  pose proof n521_lt_576 as Hn.
  rewrite (sublist_same 0 9 (map lnot64 (sc_limbs x))) in Heq by (rewrite ?Zlength_map; lia).
  rewrite (sublist_same 0 9 sc_order_limbs) in Heq by reflexivity.
  rewrite limbs_val_lnot, Hl, limbs_val_sc_limbs in Heq by lia.
  assert (Hnv : limbs_val sc_order_limbs = n521) by reflexivity.
  rewrite Hnv in Heq.
  pose proof (limbs_val_range9 lr Hlen Hr) as Hrange.
  change (64 * 9) with 576 in Heq.
  assert (Hv : limbs_val lr = n521 - x) by lia.
  rewrite Zlength_map. split; [exact Hlen|].
  unfold neg_mask. destruct (Z.eqb_spec x 0) as [-> | Hx0].
  - split; [apply Forall_land_0|]. rewrite limbs_val_land_0. reflexivity.
  - rewrite map_land_ones by exact Hr. split; [exact Hr|].
    rewrite Hv. apply Z.mod_unique with (-1); lia.
Qed.

(** ** secp521r1_scalar_half *)

Lemma sc_half_eq : forall x, 0 <= x < n521 ->
  sc_half x = x / 2 + (if Z.odd x then n521 / 2 + 1 else 0).
Proof.
  intros x Hx. unfold sc_half.
  assert (Hh : 2 * ((n521 + 1) / 2) = n521 + 1) by reflexivity.
  assert (Hh' : n521 / 2 + 1 = (n521 + 1) / 2) by reflexivity.
  rewrite Hh'. set (h := (n521 + 1) / 2) in *.
  pose proof (Z.div_mod x 2 ltac:(lia)) as Hd. rewrite Zmod_odd in Hd.
  set (k := x / 2) in *.
  assert (Hkh : k * (2 * h) = k * (n521 + 1)) by (rewrite Hh; reflexivity).
  symmetry. revert Hd. destruct (Z.odd x); intro Hd.
  - apply Z.mod_unique with k; [left; lia|]. rewrite Hd at 1. lia.
  - apply Z.mod_unique with k; [left; lia|]. rewrite Hd at 1. lia.
Qed.

Lemma sc_half_range : forall x, 0 <= sc_half x < n521.
Proof. intro. unfold sc_half. apply Z.mod_pos_bound. exact n521_pos. Qed.

(** The mask of secp521r1_scalar_half: all bits for an odd number. *)
Definition half_mask (x : Z) : Z := if Z.odd x then 2^64 - 1 else 0.

(** [a->d[0] & 1] *)
Lemma half_low_bit : forall x, Z.land (Znth 0 (sc_limbs x)) 1 = if Z.odd x then 1 else 0.
Proof.
  intro x. rewrite Znth_sc_limbs' by lia. change (2^(64 * 0)) with 1. rewrite Z.div_1_r.
  rewrite (land_ones _ 1) by lia. rewrite <- Zmod_odd.
  change (2^1) with 2. Z.div_mod_to_equations. lia.
Qed.

(** The second summand: the limbs of n / 2 + 1 for an odd number, and of 0 for an even one. *)
Definition half_add_limbs (odd : bool) : list Z :=
  if odd then sc_limbs (n521 / 2 + 1) else sc_limbs 0.

Lemma half_add_limbs_Zlength : forall b, Zlength (half_add_limbs b) = 9.
Proof. intro b. destruct b; reflexivity. Qed.

Lemma half_add_limbs_range : forall b, Forall (fun a => 0 <= a < 2^64) (half_add_limbs b).
Proof. intro b. destruct b; apply sc_limbs_range. Qed.

Lemma half_add_limbs_val : forall b,
  limbs_val (half_add_limbs b) = if b then n521 / 2 + 1 else 0.
Proof. intro b. destruct b; reflexivity. Qed.

(** [(secp521r1_scalar_order_half[i] + (i == 0)) & mask] *)
Lemma half_addend : forall x i, 0 <= i < 9 ->
  Z.land (u64_add (Znth i sc_order_half_limbs) (if i =? 0 then 1 else 0)) (half_mask x) =
  Znth i (half_add_limbs (Z.odd x)).
Proof.
  intros x i Hi. unfold half_mask.
  assert (Hc : i = 0 \/ i = 1 \/ i = 2 \/ i = 3 \/ i = 4 \/ i = 5 \/ i = 6 \/ i = 7 \/ i = 8)
    by lia.
  destruct (Z.odd x);
    repeat (destruct Hc as [Hc | Hc]; [subst i; vm_compute; reflexivity | ]);
    subst i; vm_compute; reflexivity.
Qed.

(** [(a->d[i] >> 1) | (a->d[i + 1] << 63)], modulo 2^64, is limb [i] of x / 2. *)
Lemma half_shifted : forall x i, 0 <= x -> 0 <= i < 8 ->
  (Z.lor (Z.shiftr (Znth i (sc_limbs x)) 1) (Z.shiftl (Znth (i + 1) (sc_limbs x)) 63)) mod 2^64 =
  Znth i (sc_limbs (x / 2)).
Proof.
  intros x i Hx Hi. rewrite !Znth_sc_limbs' by lia.
  rewrite pow64_succ by lia.
  assert (HP : 0 < 2^(64 * i)) by (apply Z.pow_pos_nonneg; lia).
  set (P := 2^(64 * i)) in *.
  rewrite <- (Z.div_div x P (2^64)) by lia.
  rewrite (Z.div_div x 2 P), (Z.mul_comm 2 P), <- (Z.div_div x P 2) by lia.
  assert (Hy : 0 <= x / P) by (apply Z.div_pos; lia).
  set (y := x / P) in *.
  rewrite shiftr_div, shiftl_mul by lia.
  change (2^1) with 2.
  rewrite lor_add_disjoint by (Z.div_mod_to_equations; lia).
  Z.div_mod_to_equations. lia.
Qed.

(** [a->d[8] >> 1] is limb 8 of x / 2. *)
Lemma half_shifted_top : forall x, 0 <= x < 2^576 ->
  Z.shiftr (Znth 8 (sc_limbs x)) 1 = Znth 8 (sc_limbs (x / 2)).
Proof.
  intros x Hx. rewrite !Znth_sc_limbs' by lia. rewrite shiftr_div by lia.
  change (64 * 8) with 512. change (2^1) with 2.
  rewrite (Z.div_div x 2 (2^512)), (Z.mul_comm 2 (2^512)), <- (Z.div_div x (2^512) 2) by lia.
  assert (Hy : 0 <= x / 2^512 < 2^64).
  { split; [apply Z.div_pos; lia|]. apply Z.div_lt_upper_bound; lia. }
  set (y := x / 2^512) in *.
  Z.div_mod_to_equations. lia.
Qed.

(** After the loop of secp521r1_scalar_half: the limbs are those of x / 2 modulo n. *)
Lemma half_chain_final : forall x lr c, 0 <= x < n521 ->
  chain_inv 0 (sc_limbs (x / 2)) (half_add_limbs (Z.odd x)) 9 lr c ->
  Zlength lr = 9 /\ Forall (fun a => 0 <= a < 2^64) lr /\ limbs_val lr = sc_half x.
Proof.
  intros x lr c Hx (Hlen & Hr & Hc & Heq).
  pose proof n521_lt_576 as Hn.
  assert (Hx2 : 0 <= x / 2 < 2^576).
  { split; [apply Z.div_pos; lia|]. apply Z.div_lt_upper_bound; lia. }
  rewrite (sublist_same 0 9 (sc_limbs (x / 2))) in Heq by (rewrite ?sc_limbs_Zlength'; lia).
  rewrite (sublist_same 0 9 (half_add_limbs _)) in Heq
    by (rewrite ?half_add_limbs_Zlength; lia).
  rewrite limbs_val_sc_limbs, half_add_limbs_val in Heq by assumption.
  pose proof (sc_half_eq x Hx) as Hhalf.
  pose proof (limbs_val_range9 lr Hlen Hr) as Hrange.
  pose proof (sc_half_range x) as Hh.
  change (64 * 9) with 576 in Heq.
  split; [exact Hlen|]. split; [exact Hr|]. lia.
Qed.
