(** Integers in secp521r1_ecmult_gen_gej (src/secp521r1/ecmult_gen_impl.h): the array recoded,
    the bits that the loop over the teeth gathers, the entry that the loop over a table
    selects, and the flag first. The model of the comb is in eg_model.v. *)
From Stdlib Require Import ZArith Lia List Bool.
Require Import VST.zlist.sublist VST.zlist.list_solver.
Require Import fv521.Sc fv521.eg_model fv521.eg_rotr32.
Import ListNotations.
Local Open Scope Z_scope.

(** ** The array recoded *)

(** The array after [i] rounds of the loop that fills it: the words 0, ..., i - 1 of the
    scalar [d] ([eg_word] of eg_model.v), then zeros. *)
Definition eg_recoded (d i : Z) : list Z :=
  map (fun k => if k <? i then eg_word d k else 0) (upto 17).

Lemma eg_recoded_Zlength : forall d i, Zlength (eg_recoded d i) = 17.
Proof. intros. unfold eg_recoded. rewrite Zlength_map. reflexivity. Qed.

(** Before the loop: the zeros of the initializer. *)
Lemma eg_recoded_0 : forall d, eg_recoded d 0 = Zrepeat 0 17.
Proof. intros. reflexivity. Qed.

Lemma eg_recoded_Znth_gen : forall d i k, 0 <= k < 17 ->
  Znth k (eg_recoded d i) = if k <? i then eg_word d k else 0.
Proof.
  intros d i k Hk. unfold eg_recoded.
  rewrite Znth_map by (rewrite Zlength_upto; simpl; lia).
  rewrite Znth_upto by (simpl; lia). reflexivity.
Qed.

(** recoded[i] = the word i of d. *)
Lemma eg_recoded_step : forall d i, 0 <= i < 17 ->
  upd_Znth i (eg_recoded d i) (eg_word d i) = eg_recoded d (i + 1).
Proof.
  intros d i Hi. apply Znth_eq_ext.
  - rewrite upd_Znth_Zlength by (rewrite eg_recoded_Zlength; lia).
    rewrite !eg_recoded_Zlength. reflexivity.
  - intros k Hk. rewrite upd_Znth_Zlength in Hk by (rewrite eg_recoded_Zlength; lia).
    rewrite eg_recoded_Zlength in Hk.
    rewrite (eg_recoded_Znth_gen d (i + 1) k Hk).
    destruct (Z.eq_dec k i) as [-> | Hne].
    + rewrite upd_Znth_same by (rewrite eg_recoded_Zlength; lia).
      destruct (Z.ltb_spec i (i + 1)); [reflexivity | lia].
    + rewrite upd_Znth_diff by (rewrite ?eg_recoded_Zlength; lia).
      rewrite (eg_recoded_Znth_gen d i k Hk).
      destruct (Z.ltb_spec k i), (Z.ltb_spec k (i + 1)); try reflexivity; lia.
Qed.

(** After the loop: the 17 words of d. *)
Lemma eg_recoded_Znth : forall d k, 0 <= k < 17 -> Znth k (eg_recoded d 17) = eg_word d k.
Proof.
  intros d k Hk. rewrite eg_recoded_Znth_gen by assumption.
  destruct (Z.ltb_spec k 17); [reflexivity | lia].
Qed.

(** Round [i] of that loop reads 32 bits of d at the position 32 i, or the 9 bits that are
    left of the 521 in the last round. The arguments are as secp521r1_scalar_get_bits_limb32
    wants them, and the result is the word i of d. *)
Definition eg_count (i : Z) : Z := if i <? 16 then 32 else 9.

Lemma eg_count_args : forall i, 0 <= i < 17 ->
  0 <= 32 * i /\ 1 <= eg_count i <= 32 /\ 32 * i + eg_count i <= 576 /\
  (32 * i + eg_count i - 1) / 32 = 32 * i / 32.
Proof.
  intros i Hi. unfold eg_count. destruct (Z.ltb_spec i 16).
  - repeat split; try lia.
    replace (32 * i + 32 - 1) with (31 + i * 32) by lia.
    rewrite Z.div_add by lia. rewrite (Z.mul_comm 32 i), Z.div_mul by lia. reflexivity.
  - assert (i = 16) by lia. subst i. repeat split; try lia; reflexivity.
Qed.

Lemma eg_count_word : forall d i, 0 <= d < n521 -> 0 <= i < 17 ->
  (d / 2 ^ (32 * i)) mod 2 ^ eg_count i = eg_word d i.
Proof.
  intros d i Hd Hi. unfold eg_count. destruct (Z.ltb_spec i 16).
  - reflexivity.
  - assert (i = 16) by lia. subst i.
    apply (eg_word_last d 16); [pose proof n521_range; lia | lia | lia].
Qed.

(** ** The loop over the teeth *)

(** The word of the array with the bit at the position [pos], and the number of that bit in
    the word. *)
Lemma eg_pos_word : forall pos, 0 <= pos < 528 -> 0 <= Z.shiftr pos 5 < 17.
Proof.
  intros pos Hp. rewrite Z.shiftr_div_pow2 by lia. change (2 ^ 5) with 32.
  split; [apply Z.div_pos; lia | apply Z.div_lt_upper_bound; lia].
Qed.

Lemma eg_pos_bit : forall pos, 0 <= Z.land pos 31 < 32.
Proof.
  intro pos. change 31 with (Z.ones 5). rewrite Z.land_ones by lia.
  apply Z.mod_pos_bound. reflexivity.
Qed.

(** bitdata, the word rotated by that number: its bit 0 is the bit of d at [pos]. *)
Definition eg_bitdata (d pos : Z) : Z := rotr32 (eg_word d (Z.shiftr pos 5)) (Z.land pos 31).

Lemma eg_bitdata_range : forall d pos, 0 <= eg_bitdata d pos < 2 ^ 32.
Proof. intros. unfold eg_bitdata. apply rotr32_range. apply eg_word_range. Qed.

Lemma eg_bitdata_bit : forall d pos, 0 <= pos ->
  Z.testbit (eg_bitdata d pos) 0 = Z.testbit d pos.
Proof.
  intros d pos Hp. unfold eg_bitdata.
  rewrite rotr32_bit0 by (first [apply eg_word_range | apply eg_pos_bit]).
  apply eg_word_bit. exact Hp.
Qed.

(** The variable bits after bits &= ~(1 << tooth); bits ^= bitdata << tooth, in the form of
    [eg_gather_step]. *)
Definition eg_bits_next (bits bitdata tooth : Z) : Z :=
  Z.lxor (Z.land bits (Z.lnot (Z.shiftl 1 tooth) mod 2 ^ 32)) (Z.shiftl bitdata tooth mod 2 ^ 32).

Lemma lxor_range32 : forall a b, 0 <= a < 2 ^ 32 -> 0 <= b < 2 ^ 32 -> 0 <= Z.lxor a b < 2 ^ 32.
Proof.
  intros a b Ha Hb.
  assert (H0 : 0 <= Z.lxor a b) by (apply Z.lxor_nonneg; lia).
  split; [exact H0|].
  destruct (Z.eq_dec (Z.lxor a b) 0) as [E | E]; [rewrite E; reflexivity|].
  apply Z.log2_lt_pow2; [lia|].
  pose proof (Z.log2_lxor a b ltac:(lia) ltac:(lia)) as Hl.
  assert (La : Z.log2 a < 32).
  { destruct (Z.eq_dec a 0) as [-> | Na]; [reflexivity | apply Z.log2_lt_pow2; lia]. }
  assert (Lb : Z.log2 b < 32).
  { destruct (Z.eq_dec b 0) as [-> | Nb]; [reflexivity | apply Z.log2_lt_pow2; lia]. }
  lia.
Qed.

Lemma land_range32 : forall a b, 0 <= a < 2 ^ 32 -> 0 <= b -> 0 <= Z.land a b < 2 ^ 32.
Proof.
  intros a b Ha Hb.
  assert (H0 : 0 <= Z.land a b) by (apply Z.land_nonneg; lia).
  split; [exact H0|].
  destruct (Z.eq_dec (Z.land a b) 0) as [E | E]; [rewrite E; reflexivity|].
  apply Z.log2_lt_pow2; [lia|].
  pose proof (Z.log2_land a b ltac:(lia) ltac:(lia)) as Hl.
  assert (La : Z.log2 a < 32).
  { destruct (Z.eq_dec a 0) as [-> | Na]; [reflexivity | apply Z.log2_lt_pow2; lia]. }
  lia.
Qed.

Lemma eg_bits_next_range : forall bits bitdata tooth, 0 <= bits < 2 ^ 32 ->
  0 <= eg_bits_next bits bitdata tooth < 2 ^ 32.
Proof.
  intros bits bitdata tooth Hb. unfold eg_bits_next.
  pose proof (Z.mod_pos_bound (Z.lnot (Z.shiftl 1 tooth)) (2 ^ 32) ltac:(lia)) as Hm.
  pose proof (Z.mod_pos_bound (Z.shiftl bitdata tooth) (2 ^ 32) ltac:(lia)) as Hs.
  apply lxor_range32; [|exact Hs].
  apply land_range32; [exact Hb | lia].
Qed.

(** One round keeps the invariant of the loop: the low bits of the variable bits are the bits
    of d gathered so far. *)
Lemma eg_bits_next_gather : forall d blk off bits tooth,
  0 <= blk -> 0 <= off -> 0 <= tooth < 32 ->
  bits mod 2 ^ tooth = eg_gather d blk off tooth ->
  eg_bits_next bits (eg_bitdata d (eg_pos blk tooth off)) tooth mod 2 ^ (tooth + 1) =
  eg_gather d blk off (tooth + 1).
Proof.
  intros d blk off bits tooth Hblk Hoff Ht Hb. unfold eg_bits_next.
  apply eg_gather_step; [exact Ht | exact Hb|].
  apply eg_bitdata_bit. unfold eg_pos. lia.
Qed.

(** ** The loop over the entries of a table *)

(** The pair that the variable adds holds after [i] rounds of the loop that copies the entry
    [abs] of the table of the block [blk] into it without a branch; [c] is what it had
    before. [l] is the table of all blocks, 32 entries for each. *)
Definition eg_adds (l : list (Z * Z)) (blk abs : Z) (c : Z * Z) (i : Z) : Z * Z :=
  if abs <? i then Znth (32 * blk + abs) l else c.

Lemma eg_adds_0 : forall l blk abs c, 0 <= abs -> eg_adds l blk abs c 0 = c.
Proof. intros. unfold eg_adds. destruct (Z.ltb_spec abs 0); [lia | reflexivity]. Qed.

Lemma eg_adds_step : forall l blk abs c i,
  (if i =? abs then Znth (32 * blk + i) l else eg_adds l blk abs c i) =
  eg_adds l blk abs c (i + 1).
Proof.
  intros. unfold eg_adds.
  destruct (Z.eqb_spec i abs), (Z.ltb_spec abs i), (Z.ltb_spec abs (i + 1));
    try lia; subst; reflexivity.
Qed.

Lemma eg_adds_step_fst : forall l blk abs c i,
  (if i =? abs then fst (Znth (32 * blk + i) l) else fst (eg_adds l blk abs c i)) =
  fst (eg_adds l blk abs c (i + 1)).
Proof. intros. rewrite <- eg_adds_step. destruct (i =? abs); reflexivity. Qed.

Lemma eg_adds_step_snd : forall l blk abs c i,
  (if i =? abs then snd (Znth (32 * blk + i) l) else snd (eg_adds l blk abs c i)) =
  snd (eg_adds l blk abs c (i + 1)).
Proof. intros. rewrite <- eg_adds_step. destruct (i =? abs); reflexivity. Qed.

Lemma eg_adds_32 : forall l blk abs c, abs < 32 ->
  eg_adds l blk abs c 32 = Znth (32 * blk + abs) l.
Proof. intros. unfold eg_adds. destruct (Z.ltb_spec abs 32); [reflexivity | lia]. Qed.

(** ** The flag first *)

(** It is set until the first table lookup is done: in the round [off] = 7 of the outer loop,
    before the block 0. *)
Definition eg_first (off blk : Z) : bool := (off =? 7) && (blk =? 0).

Lemma eg_first_true : forall off blk, eg_first off blk = true -> off = 7 /\ blk = 0.
Proof. intros off blk H. unfold eg_first in H. apply andb_true_iff in H. lia. Qed.

Lemma eg_first_block : forall off blk, 0 < blk -> eg_first off blk = false.
Proof.
  intros. unfold eg_first. destruct (Z.eqb_spec blk 0); [lia | apply andb_false_r].
Qed.

Lemma eg_first_off : forall off blk, off < 7 -> eg_first off blk = false.
Proof. intros. unfold eg_first. destruct (Z.eqb_spec off 7); [lia | reflexivity]. Qed.

Lemma eg_first_start : eg_first 7 0 = true.
Proof. reflexivity. Qed.
