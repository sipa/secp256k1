(** A test, by computation on integers, that a list of coordinates has the contents that
    secp521r1_ecmult_gen_gej (src/secp521r1/ecmult_gen_impl.h) needs of
    secp521r1_ecmult_gen_prec_table in the default configuration (11 blocks, 6 teeth, spacing
    8): 11 rows of 32 entries, one row after the other, where the entry idx of the row blk is
    the multiple [eg_entry blk idx] of H = G/2 ([eg_table_pt] of eg_comb.v). [eg_list_check]
    is the test, and [eg_list_check_sound] says that a list that passes it has these contents.

    What is tested: the list has 352 entries, and for the row blk, with T for its 32 entries:
    - T[0] is a point of the curve;
    - T[2^t + i] = T[i] + 2^(48 blk + 8 t) G for t < 5 and i < 2^t: these are all entries but
      the first, each as the sum of an earlier entry and the point of the tooth t, which is
      how secp521r1_ecmult_gen_compute_table fills the row;
    - T[31] + T[0] = - 2^(48 blk + 40) G.
    The points 2^(48 blk + 8 t) G are computed from G by doublings, each of them tested
    ([dbl_iter] of pg_curve.v). The equations are tested with [chord_ok] of pg_curve.v, a few
    products modulo p each.

    Why this is enough: by the second item all entries of the row are T[0] plus known
    multiples of G, so the last item gives 2 T[0] as a multiple k of G. A point P of the
    curve with 2 P = k G is k H ([pt_half_unique]), because n P is infinity and
    H = ((n + 1)/2) G.

    Nothing here is about C or about the table of the library: pgn_check.v applies it to that
    table. *)
From Stdlib Require Import ZArith Lia Bool List Ring Setoid Morphisms.
Require Import fv521.Fe fv521.fe_field fv521.curve fv521.cg_group fv521.Sc fv521.Ecm.
Require Import fv521.curve_order fv521.eg_model fv521.eg_comb fv521.pg_curve.
Import ListNotations.
Local Open Scope Z_scope.

(** * Lists *)

(** Lists that are related entry by entry have related entries at every index. *)
Lemma Forall2_nth_error_l : forall {A B} (R : A -> B -> Prop) l l' i a,
  Forall2 R l l' -> nth_error l i = Some a -> exists b, nth_error l' i = Some b /\ R a b.
Proof.
  intros A B R l l' i a H. revert i.
  induction H as [|x y l l' Hxy Hl IH]; intros i Hi; destruct i as [|i]; cbn [nth_error] in *;
    try discriminate Hi.
  - injection Hi as <-. exists y. split; [reflexivity | exact Hxy].
  - apply IH. exact Hi.
Qed.

(** A list that is related to a list with a first entry has a first entry. *)
Lemma Forall2_cons_inv_r : forall {A B} (R : A -> B -> Prop) l y l',
  Forall2 R l (y :: l') -> exists x t, l = x :: t /\ R x y /\ Forall2 R t l'.
Proof.
  intros A B R l y l' H. inversion H as [|x y0 t l0 Hxy Ht]; subst.
  exists x, t. split; [reflexivity|]. split; assumption.
Qed.

(** * Points *)

(** The point with the coordinates [c] is on the curve. *)
Definition curve_ok (c : Z * Z) : bool :=
  let '(x, y) := c in fzero (y * y - (fred (x * x) * x - 3 * x + b521)).

Lemma curve_ok_sound : forall c, curve_ok c = true -> on_curve (aff c).
Proof.
  intros [x y] H. unfold curve_ok in H. apply fzero_sub in H.
  unfold aff. cbn [fst snd on_curve].
  transitivity (y * y); [ring|]. rewrite H, fred_feq. ring.
Qed.

(** The coordinates of the opposite point. *)
Definition neg_pt (c : Z * Z) : Z * Z := (fst c, p521 - snd c).

Lemma neg_pt_sound : forall c, pt_eq (aff (neg_pt c)) (pt_neg (aff c)).
Proof.
  intros [x y]. unfold aff, neg_pt. cbn [fst snd pt_neg pt_eq]. split; [reflexivity|].
  apply (feq_intro _ _ 1). lia.
Qed.

(** A multiple of G as a multiple of H = G/2. *)
Lemma eg_G_mul : forall k, pt_eq (pt_mul k G521) (pt_mul (k * 2) eg_H).
Proof.
  intros k. rewrite pt_mul_mul by exact eg_H_on_curve. rewrite eg_H_double. reflexivity.
Qed.

(** Halves are unique: a point of the curve whose double is k G is k H. The order of the
    point divides n, which is odd, and H is ((n + 1)/2) G. *)
Lemma pt_half_unique : forall P k, on_curve P ->
  pt_eq (pt_double P) (pt_mul k G521) -> pt_eq P (pt_mul k eg_H).
Proof.
  intros P k HP H.
  pose proof (on_curve_n_torsion P HP) as HT. unfold n_torsion in HT.
  transitivity (pt_mul (n521 + 1) P).
  - rewrite pt_mul_add by exact HP. rewrite HT, pt_mul_1. symmetry. apply pt_add_Inf_l.
  - replace (n521 + 1) with (eg_half * 2) by (pose proof eg_half_double; lia).
    rewrite pt_mul_mul by exact HP. rewrite pt_mul_2, H.
    rewrite <- pt_mul_mul by exact G521_on_curve. rewrite eg_H_mul.
    replace (eg_half * k) with (k * eg_half) by lia. reflexivity.
Qed.

(** * Entries that are an earlier entry plus a known point *)

(** The point with the coordinates [c] is [P0] plus [k] times [Q]. *)
Definition rel_mul (P0 Q : point) (c : Z * Z) (k : Z) : Prop :=
  pt_eq (aff c) (pt_add P0 (pt_mul k Q)).

(** The lists have the same length, and each entry of [l'] is the entry of [l] at the same
    index plus [D]. *)
Fixpoint zip_ok (D : Z * Z) (l l' : list (Z * Z)) : bool :=
  match l, l' with
  | [], [] => true
  | P :: t, Q :: t' => chord_ok D P Q && zip_ok D t t'
  | _, _ => false
  end.

(** If [D] is [d] times [Q], the multipliers of [Q] of the entries of [l'] are those of [l]
    plus [d]. *)
Lemma zip_ok_sound : forall P0 Q D d, on_curve P0 -> on_curve Q ->
  pt_eq (aff D) (pt_mul d Q) ->
  forall l l' ks, zip_ok D l l' = true -> Forall2 (rel_mul P0 Q) l ks ->
  Forall2 (rel_mul P0 Q) l' (map (fun k => k + d) ks).
Proof.
  intros P0 Q D d HP HQ HD. induction l as [|P l IH]; intros l' ks Hz HF.
  - destruct l' as [|P' l']; [|discriminate Hz]. inversion HF; subst. constructor.
  - destruct l' as [|P' l']; [discriminate Hz|]. cbn [zip_ok] in Hz.
    apply andb_prop in Hz. destruct Hz as [Hc Hz].
    inversion HF as [|P1 k l1 ks' Hk HF']; subst. cbn [map]. constructor.
    + unfold rel_mul in *. apply chord_ok_sound in Hc. rewrite <- Hc, Hk, HD.
      rewrite <- pt_add_assoc by auto using pt_mul_on_curve.
      rewrite <- pt_mul_add by exact HQ. reflexivity.
    + apply IH; assumption.
Qed.

(** The list [rest] continues the list [done] by doubling its length once for each point
    of [ds]: for the point [D], as many entries as there are so far come next, and each of
    them is the entry that many places before it plus [D]. Nothing is left of [rest] after
    the last point. *)
Fixpoint grow_ok (ds : list (Z * Z)) (done rest : list (Z * Z)) : bool :=
  match ds with
  | [] => match rest with [] => true | _ :: _ => false end
  | D :: ds' =>
      let next := firstn (length done) rest in
      zip_ok D done next && grow_ok ds' (done ++ next) (skipn (length done) rest)
  end.

(** The multipliers that go with it: for each number [d] of [dks], the list so far is
    followed by its entries plus [d]. *)
Fixpoint grow_ks (dks ks : list Z) : list Z :=
  match dks with
  | [] => ks
  | d :: dks' => grow_ks dks' (ks ++ map (fun k => k + d) ks)
  end.

(** If the points [ds] are the multiples [dks] of [Q] and the entries of [done] are [P0] plus
    the multiples [ks] of [Q], then the entries of the whole list are [P0] plus the multiples
    [grow_ks dks ks] of [Q]. *)
Lemma grow_ok_sound : forall P0 Q, on_curve P0 -> on_curve Q ->
  forall ds dks done rest ks,
  Forall2 (fun D d => pt_eq (aff D) (pt_mul d Q)) ds dks ->
  grow_ok ds done rest = true ->
  Forall2 (rel_mul P0 Q) done ks ->
  Forall2 (rel_mul P0 Q) (done ++ rest) (grow_ks dks ks).
Proof.
  intros P0 Q HP HQ. induction ds as [|D ds IH]; intros dks done rest ks Hds Hg HF.
  - inversion Hds; subst. cbn [grow_ok grow_ks] in *. destruct rest; [|discriminate Hg].
    rewrite app_nil_r. exact HF.
  - inversion Hds as [|D1 d ds1 dks' HD Hds']; subst. cbn [grow_ok grow_ks] in *.
    cbv zeta in Hg. apply andb_prop in Hg. destruct Hg as [Hz Hg].
    rewrite <- (firstn_skipn (length done) rest), app_assoc.
    apply (IH dks' _ _ _ Hds' Hg). apply Forall2_app; [exact HF|].
    exact (zip_ok_sound P0 Q D d HP HQ HD _ _ _ Hz HF).
Qed.

(** The first entry from the sum of an entry with it: if P0 + k Q + P0 = m Q for the
    multiple Q = b G of the generator, then P0 is ((m - k) b) H. *)
Lemma rel_mul_first : forall P0 b k m, on_curve P0 ->
  pt_eq (pt_add (pt_add P0 (pt_mul k (pt_mul b G521))) P0) (pt_mul m (pt_mul b G521)) ->
  pt_eq P0 (pt_mul ((m - k) * b) eg_H).
Proof.
  intros P0 b k m HP H.
  assert (HQ : on_curve (pt_mul b G521)) by apply pt_mul_on_curve, G521_on_curve.
  set (Q := pt_mul b G521) in *.
  apply pt_half_unique; [exact HP|].
  rewrite pt_mul_mul by exact G521_on_curve. fold Q.
  apply (pt_add_cancel_r _ _ (pt_mul k Q));
    auto using pt_double_on_curve, pt_mul_on_curve.
  rewrite <- pt_mul_add by exact HQ. replace (m - k + k) with m by lia.
  rewrite <- H, <- pt_add_same.
  rewrite <- (pt_add_assoc P0 P0 (pt_mul k Q)) by auto using pt_mul_on_curve.
  apply pt_add_comm.
Qed.

(** * The points of the teeth *)

(** The points [B], 2^8 [B], 2^16 [B], ..., [n] of them, and the next one, 2^(8 n) [B]. *)
Fixpoint teeth_pts (n : nat) (B : Z * Z) : option (list (Z * Z) * (Z * Z)) :=
  match n with
  | O => Some ([], B)
  | S n' =>
      match dbl_iter 8 B with
      | Some B' =>
          match teeth_pts n' B' with
          | Some (l, E) => Some (B :: l, E)
          | None => None
          end
      | None => None
      end
  end.

(** Their multipliers: [k], 2^8 [k], 2^16 [k], ... *)
Fixpoint teeth_ks (n : nat) (k : Z) : list Z :=
  match n with
  | O => []
  | S n' => k :: teeth_ks n' (2 ^ 8 * k)
  end.

(** For [B] = [k] [b] G, the points are the multiples [teeth_ks n k] of [b] G, and the next
    one is 2^(8 n) [k] [b] G. *)
Lemma teeth_pts_sound : forall n B b k l E,
  teeth_pts n B = Some (l, E) -> pt_eq (aff B) (pt_mul (k * b) G521) ->
  Forall2 (fun D d => pt_eq (aff D) (pt_mul d (pt_mul b G521))) l (teeth_ks n k) /\
  pt_eq (aff E) (pt_mul (2 ^ (8 * Z.of_nat n) * k * b) G521).
Proof.
  induction n as [|n IH]; intros B b k l E H HB.
  - cbn [teeth_pts] in H. injection H as <- <-. split; [constructor|].
    change (2 ^ (8 * Z.of_nat 0)) with 1. rewrite Z.mul_1_l. exact HB.
  - cbn [teeth_pts] in H. destruct (dbl_iter 8 B) as [B'|] eqn:Ed; [|discriminate H].
    destruct (teeth_pts n B') as [[l' E']|] eqn:Et; [|discriminate H].
    injection H as <- <-.
    pose proof (dbl_iter_sound 8 B B' (k * b) Ed HB) as HB'. change (Z.of_nat 8) with 8 in HB'.
    rewrite Z.mul_assoc in HB'.
    destruct (IH B' b (2 ^ 8 * k) l' E' Et HB') as [Hl HE]. split.
    + cbn [teeth_ks]. constructor; [|exact Hl].
      rewrite HB. apply pt_mul_mul, G521_on_curve.
    + replace (2 ^ (8 * Z.of_nat (S n)) * k * b) with (2 ^ (8 * Z.of_nat n) * (2 ^ 8 * k) * b);
        [exact HE|].
      rewrite Nat2Z.inj_succ. replace (8 * Z.succ (Z.of_nat n)) with (8 * Z.of_nat n + 8) by lia.
      rewrite Z.pow_add_r by lia. lia.
Qed.

(** * One row *)

(** The test of a row, for the point [B] of its first tooth (2^(48 blk) G for the row blk):
    the points of its 6 teeth are computed, the first entry is on the curve, the 31 other
    entries are sums of an earlier entry and the point of one of the first 5 teeth, and the
    last entry plus the first one is the opposite of the point of the last tooth. The result
    is the point of the first tooth of the next row. *)
Definition row_ok (B : Z * Z) (row : list (Z * Z)) : option (Z * Z) :=
  match teeth_pts 6 B, row with
  | Some (ds, E), P0 :: rest =>
      if curve_ok P0 && grow_ok (firstn 5 ds) [P0] rest
         && chord_ok P0 (nth 30 rest (0, 0)) (neg_pt (nth 5 ds (0, 0)))
      then Some E else None
  | _, _ => None
  end.

(** The multipliers of the point of the first tooth in the entries of a row, relative to the
    first entry: the entry [idx] is the first entry plus the points of the teeth whose bit is
    set in [idx], and with the multiplier - (1 + 2^8 + ... + 2^40) of H for the first entry
    this is the sum of [eg_entry_factor]. *)
Lemma grow_ks_entry : forall idx k,
  nth_error (grow_ks [1; 2 ^ 8; 2 ^ 16; 2 ^ 24; 2 ^ 32] [0]) idx = Some k ->
  2 * k - (2 ^ 40 + 2 ^ 32 + 2 ^ 24 + 2 ^ 16 + 2 ^ 8 + 1) =
  zsum (fun t => eg_digit (Z.of_nat idx) t * 2 ^ (8 * t)) 6.
Proof.
  intros idx k H.
  remember (grow_ks [1; 2 ^ 8; 2 ^ 16; 2 ^ 24; 2 ^ 32] [0]) as ks eqn:E.
  vm_compute in E. subst ks.
  do 32 (destruct idx as [|idx];
         [cbn [nth_error] in H; injection H as <-; vm_compute; reflexivity|]).
  cbn [nth_error] in H. destruct idx; discriminate H.
Qed.

(** A row that passes the test has 32 entries, the entry [idx] is the multiple of H that
    [eg_entry_factor] gives for the row whose first tooth is [b] G, and the result is the
    point of the first tooth of the next row. *)
Lemma row_ok_sound : forall B row E b,
  row_ok B row = Some E -> pt_eq (aff B) (pt_mul b G521) ->
  length row = 32%nat /\
  (forall idx, (idx < 32)%nat ->
     pt_eq (aff (nth idx row (0, 0)))
       (pt_mul (b * zsum (fun t => eg_digit (Z.of_nat idx) t * 2 ^ (8 * t)) 6) eg_H)) /\
  pt_eq (aff E) (pt_mul (2 ^ 48 * b) G521).
Proof.
  intros B row E b H HB. unfold row_ok in H.
  destruct (teeth_pts 6 B) as [[ds E']|] eqn:Et; [|discriminate H].
  destruct row as [|P0 rest]; [discriminate H|].
  destruct (curve_ok P0 && grow_ok (firstn 5 ds) [P0] rest
            && chord_ok P0 (nth 30 rest (0, 0)) (neg_pt (nth 5 ds (0, 0)))) eqn:Ec;
    [|discriminate H].
  injection H as <-.
  apply andb_prop in Ec. destruct Ec as [Ec Hlast].
  apply andb_prop in Ec. destruct Ec as [Hcurve Hgrow].
  apply curve_ok_sound in Hcurve.
  (* the points of the teeth *)
  assert (HB1 : pt_eq (aff B) (pt_mul (1 * b) G521)) by (rewrite Z.mul_1_l; exact HB).
  destruct (teeth_pts_sound 6 B b 1 ds E' Et HB1) as [Hds HE].
  change (teeth_ks 6 1) with [1; 2 ^ 8; 2 ^ 16; 2 ^ 24; 2 ^ 32; 2 ^ 40] in Hds.
  destruct (Forall2_cons_inv_r _ _ _ _ Hds) as (D0 & ds0 & -> & HD0 & Hds0).
  destruct (Forall2_cons_inv_r _ _ _ _ Hds0) as (D1 & ds1 & -> & HD1 & Hds1).
  destruct (Forall2_cons_inv_r _ _ _ _ Hds1) as (D2 & ds2 & -> & HD2 & Hds2).
  destruct (Forall2_cons_inv_r _ _ _ _ Hds2) as (D3 & ds3 & -> & HD3 & Hds3).
  destruct (Forall2_cons_inv_r _ _ _ _ Hds3) as (D4 & ds4 & -> & HD4 & Hds4).
  destruct (Forall2_cons_inv_r _ _ _ _ Hds4) as (D5 & ds5 & -> & HD5 & _).
  clear Hds Hds0 Hds1 Hds2 Hds3 Hds4.
  cbn [firstn nth] in Hgrow, Hlast.
  assert (HQ : on_curve (pt_mul b G521)) by apply pt_mul_on_curve, G521_on_curve.
  (* every entry is the first one plus a multiple of the point of the first tooth *)
  assert (HF : Forall2 (rel_mul (aff P0) (pt_mul b G521)) (P0 :: rest)
                 (grow_ks [1; 2 ^ 8; 2 ^ 16; 2 ^ 24; 2 ^ 32] [0])).
  { apply (grow_ok_sound (aff P0) (pt_mul b G521) Hcurve HQ [D0; D1; D2; D3; D4] _ [P0] rest [0]);
      [repeat constructor; assumption | exact Hgrow|].
    constructor; [|constructor]. unfold rel_mul. rewrite pt_mul_0. symmetry.
    apply pt_add_Inf_r. }
  assert (Hlen : length (P0 :: rest) = 32%nat) by (rewrite (Forall2_length HF); reflexivity).
  (* the first entry, from the sum of the last entry with it *)
  assert (H31 : nth_error (P0 :: rest) 31 = Some (nth 30 rest (0, 0))).
  { change (nth_error (P0 :: rest) 31) with (nth_error rest 30). apply nth_error_nth'.
    cbn [length] in Hlen. lia. }
  destruct (Forall2_nth_error_l _ _ _ _ _ HF H31) as (k31 & Hk31 & Hrel31).
  vm_compute in Hk31. injection Hk31 as <-.
  apply chord_ok_sound in Hlast. rewrite neg_pt_sound, HD5, <- pt_mul_opp in Hlast.
  unfold rel_mul in Hrel31. rewrite Hrel31 in Hlast.
  apply (rel_mul_first _ _ _ _ Hcurve) in Hlast.
  split; [exact Hlen|]. split.
  - intros idx Hidx.
    assert (Hp : nth_error (P0 :: rest) idx = Some (nth idx (P0 :: rest) (0, 0)))
      by (apply nth_error_nth'; rewrite Hlen; exact Hidx).
    destruct (Forall2_nth_error_l _ _ _ _ _ HF Hp) as (k & Hk & Hrel).
    rewrite <- (grow_ks_entry idx k Hk).
    unfold rel_mul in Hrel. rewrite Hrel, Hlast.
    rewrite <- (pt_mul_mul k b G521) by exact G521_on_curve. rewrite eg_G_mul.
    rewrite <- pt_mul_add by exact eg_H_on_curve.
    match goal with
    | |- pt_eq (pt_mul ?x _) (pt_mul ?y _) => replace x with y by lia
    end.
    reflexivity.
  - rewrite Z.mul_1_r in HE. exact HE.
Qed.

(** * The table *)

(** The test of [n] rows of 32 entries, one after the other in [l], for the point [B] of the
    first tooth of the first of them. Nothing is left of [l] after the last row. *)
Fixpoint rows_ok (n : nat) (B : Z * Z) (l : list (Z * Z)) : bool :=
  match n with
  | O => match l with [] => true | _ :: _ => false end
  | S n' =>
      match row_ok B (firstn 32 l) with
      | Some B' => rows_ok n' B' (skipn 32 l)
      | None => false
      end
  end.

(** The test of the table: 352 entries, which are 11 rows, from the generator on. *)
Definition eg_list_check (l : list (Z * Z)) : bool :=
  (length l =? 352)%nat && rows_ok 11 (gx521, gy521) l.

(** Rows that pass the test, with [B] = 2^(48 k) G: there are 32 [n] entries, and the entry
    [idx] of the row [j] of them is the entry [idx] of the row [k + j] of the table. *)
Lemma rows_ok_sound : forall n B l k,
  rows_ok n B l = true -> pt_eq (aff B) (pt_mul (2 ^ (48 * Z.of_nat k)) G521) ->
  length l = (32 * n)%nat /\
  forall j idx, (j < n)%nat -> (idx < 32)%nat ->
    pt_eq (aff (nth (32 * j + idx) l (0, 0))) (eg_table_pt (Z.of_nat (k + j)) (Z.of_nat idx)).
Proof.
  induction n as [|n IH]; intros B l k H HB.
  - cbn [rows_ok] in H. destruct l; [|discriminate H]. split; [reflexivity|]. intros; lia.
  - cbn [rows_ok] in H. destruct (row_ok B (firstn 32 l)) as [B'|] eqn:Er; [|discriminate H].
    destruct (row_ok_sound B _ B' _ Er HB) as (Hlen & Hent & HB').
    assert (HB'' : pt_eq (aff B') (pt_mul (2 ^ (48 * Z.of_nat (S k))) G521)).
    { replace (2 ^ (48 * Z.of_nat (S k))) with (2 ^ 48 * 2 ^ (48 * Z.of_nat k)); [exact HB'|].
      rewrite <- Z.pow_add_r by lia. f_equal. lia. }
    destruct (IH B' (skipn 32 l) (S k) H HB'') as [Hlen' Hent'].
    rewrite length_firstn in Hlen. rewrite length_skipn in Hlen'.
    split; [lia|]. intros j idx Hj Hidx. destruct j as [|j].
    + rewrite Nat.mul_0_r, Nat.add_0_l, Nat.add_0_r.
      specialize (Hent idx Hidx). rewrite nth_firstn in Hent.
      destruct (idx <? 32)%nat eqn:E; [|apply Nat.ltb_ge in E; lia].
      unfold eg_table_pt. rewrite eg_entry_factor by lia. exact Hent.
    + specialize (Hent' j idx ltac:(lia) Hidx). rewrite nth_skipn in Hent'.
      replace (32 * S j + idx)%nat with (32 + (32 * j + idx))%nat by lia.
      replace (k + S j)%nat with (S k + j)%nat by lia. exact Hent'.
Qed.

(** A list that passes the test has the contents that secp521r1_ecmult_gen_gej needs of its
    table: 352 entries, and the entry 32 blk + idx is the point [eg_table_pt blk idx]. *)
Theorem eg_list_check_sound : forall l, eg_list_check l = true ->
  length l = 352%nat /\
  forall blk idx, (blk < 11)%nat -> (idx < 32)%nat ->
    pt_eq (aff (nth (32 * blk + idx) l (0, 0))) (eg_table_pt (Z.of_nat blk) (Z.of_nat idx)).
Proof.
  intros l H. unfold eg_list_check in H. apply andb_prop in H. destruct H as [Hlen Hrows].
  apply Nat.eqb_eq in Hlen. split; [exact Hlen|].
  refine (proj2 (rows_ok_sound 11 (gx521, gy521) l 0 Hrows _)).
  change (2 ^ (48 * Z.of_nat 0)) with 1. rewrite pt_mul_1. reflexivity.
Qed.
