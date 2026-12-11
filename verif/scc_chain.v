(** The carry chains of secp521r1_scalar_reduce and secp521r1_scalar_add
    (src/secp521r1/scalar_9x64_impl.h): limb by limb, a 128-bit accumulator takes the carry and
    two limbs, gives its low 64 bits as the limb of the result, and is shifted down by 64. *)
From Stdlib Require Import ZArith List Lia Bool.
Require Import VST.zlist.sublist.
Require Import fv521.Word fv521.Sc fv521.word_lemmas.
Import ListNotations.
Local Open Scope Z_scope.

Lemma limbs_val_app_Zl : forall l1 l2,
  limbs_val (l1 ++ l2) = limbs_val l1 + 2^(64 * Zlength l1) * limbs_val l2.
Proof. intros. rewrite Zlength_correct. apply limbs_val_app. Qed.

Lemma limbs_val_range_Zl : forall l, Forall (fun a => 0 <= a < 2^64) l ->
  0 <= limbs_val l < 2^(64 * Zlength l).
Proof. intros l Hl. rewrite Zlength_correct. apply limbs_val_range. exact Hl. Qed.

Lemma limbs_val_one : forall a, limbs_val [a] = a.
Proof. intro. cbn [limbs_val]. lia. Qed.

(** ** The invariant *)

(** After [i] limbs of the chain for c + la + lb: [lres] are the limbs of the result so far
    and [t] is the accumulator, which is the carry into limb [i]. *)
Definition chain_inv (c : Z) (la lb : list Z) (i : Z) (lres : list Z) (t : Z) : Prop :=
  Zlength lres = i /\ Forall (fun a => 0 <= a < 2^64) lres /\ 0 <= t <= 1 /\
  limbs_val lres + 2^(64 * i) * t = c + limbs_val (sublist 0 i la) + limbs_val (sublist 0 i lb).

Lemma chain_inv_init : forall c la lb, 0 <= c <= 1 -> chain_inv c la lb 0 [] c.
Proof.
  intros c la lb Hc. unfold chain_inv. rewrite !sublist_nil.
  repeat split; try lia; [constructor|]. cbn [limbs_val]. change (2^(64 * 0)) with 1. lia.
Qed.

Lemma chain_inv_Zlength : forall c la lb i lres t, chain_inv c la lb i lres t -> Zlength lres = i.
Proof. intros c la lb i lres t H. apply H. Qed.

Lemma chain_inv_range : forall c la lb i lres t,
  chain_inv c la lb i lres t -> Forall (fun a => 0 <= a < 2^64) lres.
Proof. intros c la lb i lres t H. apply H. Qed.

Lemma chain_inv_carry : forall c la lb i lres t, chain_inv c la lb i lres t -> 0 <= t < 2^64.
Proof. intros c la lb i lres t H. destruct H as (_ & _ & H & _). lia. Qed.

(** One limb: the two additions to the accumulator do not wrap around. *)
Lemma chain_inv_step : forall c la lb i lres t,
  chain_inv c la lb i lres t -> 0 <= i < Zlength la -> i < Zlength lb ->
  Forall (fun a => 0 <= a < 2^64) la -> Forall (fun a => 0 <= a < 2^64) lb ->
  chain_inv c la lb (i + 1)
    (lres ++ [u128_to_u64 (u128_accum_u64 (u128_accum_u64 t (Znth i la)) (Znth i lb))])
    (u128_rshift (u128_accum_u64 (u128_accum_u64 t (Znth i la)) (Znth i lb)) 64).
Proof.
  intros c la lb i lres t (Hlen & Hres & Ht & Hv) Hi Hib Hla Hlb.
  pose proof (Forall_Znth _ la i ltac:(lia) Hla) as Ha. cbv beta in Ha.
  pose proof (Forall_Znth _ lb i ltac:(lia) Hlb) as Hb. cbv beta in Hb.
  set (a := Znth i la) in *. set (b := Znth i lb) in *.
  assert (E1 : u128_accum_u64 t a = t + a) by (unfold u128_accum_u64; apply Z.mod_small; lia).
  assert (E2 : u128_accum_u64 (t + a) b = t + a + b)
    by (unfold u128_accum_u64; apply Z.mod_small; lia).
  rewrite E1, E2. unfold u128_to_u64, u128_rshift.
  set (s := t + a + b) in *.
  assert (Hs : 0 <= s < 2 * 2^64) by lia.
  pose proof (Z.div_mod s (2^64) ltac:(lia)) as Hdm.
  pose proof (Z.mod_pos_bound s (2^64) ltac:(lia)) as Hm.
  assert (Hq : 0 <= s / 2^64 <= 1).
  { split; [apply Z.div_pos; lia|].
    assert (s / 2^64 < 2) by (apply Z.div_lt_upper_bound; lia). lia. }
  unfold chain_inv. split; [|split; [|split]].
  - rewrite Zlength_app, Zlength_cons, Zlength_nil. lia.
  - apply Forall_app. split; [exact Hres | constructor; [exact Hm | constructor]].
  - exact Hq.
  - rewrite !(sublist_last_1 0 i) by lia.
    rewrite !limbs_val_app_Zl, !limbs_val_one, !Zlength_sublist by lia.
    rewrite Hlen. replace (i - 0) with i by lia.
    replace (64 * (i + 1)) with (64 * i + 64) by lia. rewrite Z.pow_add_r by lia.
    fold a b. set (P := 2^(64 * i)) in *.
    transitivity (limbs_val lres + P * t + P * (a + b)); [|lia].
    replace (limbs_val lres + P * (s mod 2^64) + P * 2^64 * (s / 2^64))
      with (limbs_val lres + P * (2^64 * (s / 2^64) + s mod 2^64)) by ring.
    rewrite <- Hdm. unfold s. ring.
Qed.

(** After all the limbs. *)
Lemma chain_inv_final : forall c la lb n lres t,
  chain_inv c la lb n lres t -> Zlength la = n -> Zlength lb = n ->
  limbs_val lres + 2^(64 * n) * t = c + limbs_val la + limbs_val lb.
Proof.
  intros c la lb n lres t (_ & _ & _ & Hv) Hla Hlb.
  rewrite !sublist_same in Hv by lia. exact Hv.
Qed.

(** ** secp521r1_scalar_reduce *)

(** The limbs that are added: [~(n_i & mask)], for the mask of all ones or zero. *)
Definition reduce_addend (overflow : bool) : list Z :=
  map (fun n => 2^64 - 1 - (if overflow then n else 0)) sc_order_limbs.

Lemma reduce_addend_Zlength : forall ov, Zlength (reduce_addend ov) = 9.
Proof. intro. reflexivity. Qed.

Lemma reduce_addend_range : forall ov, Forall (fun a => 0 <= a < 2^64) (reduce_addend ov).
Proof.
  intro ov. unfold reduce_addend, sc_order_limbs. cbn [map].
  destruct ov; repeat constructor; lia.
Qed.

Lemma reduce_addend_Znth : forall ov i, 0 <= i < 9 ->
  Znth i (reduce_addend ov) = 2^64 - 1 - (if ov then Znth i sc_order_limbs else 0).
Proof.
  intros ov i Hi. unfold reduce_addend.
  rewrite Znth_map by (change (Zlength sc_order_limbs) with 9; lia). reflexivity.
Qed.

(** The limbs stand for 2^576 - 1 - n, or 2^576 - 1. *)
Lemma reduce_addend_val : forall ov,
  limbs_val (reduce_addend ov) = 2^576 - 1 - (if ov then n521 else 0).
Proof. intros [|]; reflexivity. Qed.

(** With the carry 1 at the start, the nine limbs are those of l - n (or l): the sum is
    l - n + 2^576, and 2^576 leaves as the last carry. *)
Lemma reduce_final : forall l ov lres t,
  Zlength l = 9 -> Forall (fun a => 0 <= a < 2^64) l -> (ov = true -> n521 <= limbs_val l) ->
  chain_inv 1 l (reduce_addend ov) 9 lres t ->
  lres = sc_limbs (limbs_val l - (if ov then n521 else 0)).
Proof.
  intros l ov lres t Hlen Hl Hov Hc.
  pose proof (chain_inv_final _ _ _ _ _ _ Hc Hlen (reduce_addend_Zlength ov)) as Hv.
  destruct Hc as (Hlres & Hres & Ht & _).
  rewrite reduce_addend_val in Hv.
  pose proof (limbs_val_range_Zl l Hl) as Rl. rewrite Hlen in Rl.
  pose proof (limbs_val_range_Zl lres Hres) as Rr. rewrite Hlres in Rr.
  change (64 * 9) with 576 in *.
  set (N := if ov then n521 else 0) in *.
  assert (HN : 0 <= N <= limbs_val l).
  { unfold N. destruct ov; [|lia]. pose proof n521_pos. specialize (Hov eq_refl). lia. }
  set (B := 2^576) in *.
  assert (Hr : limbs_val lres = limbs_val l - N) by nia.
  rewrite <- Hr. symmetry. apply sc_limbs_limbs_val; [|exact Hres].
  rewrite Zlength_correct in Hlres. lia.
Qed.

(** ** secp521r1_scalar_add *)

(** The nine limbs of the sum of two scalars, before the reduction. No carry leaves: the
    accumulator is 0 at the end, which is the VERIFY_CHECK after the loop. *)
Lemma add_final : forall xa xb lres t,
  0 <= xa < n521 -> 0 <= xb < n521 ->
  chain_inv 0 (sc_limbs xa) (sc_limbs xb) 9 lres t ->
  Zlength lres = 9 /\ Forall (fun a => 0 <= a < 2^64) lres /\ limbs_val lres = xa + xb /\
  t = 0.
Proof.
  intros xa xb lres t Ha Hb Hc.
  assert (Hla : Zlength (sc_limbs xa) = 9) by (rewrite Zlength_correct, sc_limbs_length; reflexivity).
  assert (Hlb : Zlength (sc_limbs xb) = 9) by (rewrite Zlength_correct, sc_limbs_length; reflexivity).
  pose proof (chain_inv_final _ _ _ _ _ _ Hc Hla Hlb) as Hv.
  destruct Hc as (Hlres & Hres & Ht & _).
  pose proof n521_range as Hn.
  assert (H576 : 2 * 2^521 < 2^576) by reflexivity.
  rewrite !limbs_val_sc_limbs in Hv by lia.
  pose proof (limbs_val_range_Zl lres Hres) as Rr. rewrite Hlres in Rr.
  change (64 * 9) with 576 in *.
  set (B := 2^576) in *. set (P := 2^521) in *.
  assert (Et : t = 0) by nia.
  repeat split; [exact Hlres | exact Hres | nia | exact Et].
Qed.

(** The conditional subtraction of n is the reduction modulo n. *)
Lemma add_mod_n : forall xa xb, 0 <= xa < n521 -> 0 <= xb < n521 ->
  xa + xb - (if n521 <=? xa + xb then n521 else 0) = (xa + xb) mod n521.
Proof.
  intros xa xb Ha Hb. destruct (Z.leb_spec n521 (xa + xb)).
  - apply Zmod_unique with 1; lia.
  - symmetry. rewrite Z.sub_0_r. apply Z.mod_small. lia.
Qed.
