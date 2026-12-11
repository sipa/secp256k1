(** Tests, by computation on integers, that a point is the sum or the double of points with
    given affine coordinates, and that the entries of a list are the odd multiples of a
    multiple of the generator.

    [pt_add] and [pt_double] of curve.v divide by raising to the power p - 2, which Rocq cannot
    evaluate for numbers of 521 bits. The tests here multiply the equations of the chord and of
    the tangent by the denominators, so they need a few products modulo p; the lemmas
    [chord_ok_sound] and [tangent_ok_sound] say that they imply the equations with [pt_add] and
    [pt_double]. Where a quotient is needed (the multiples 2^k G are not in the C file),
    [inv_cand] computes a candidate that is not proved to be the inverse: the result is tested.

    Nothing here is about C or about the tables: pg_tables.v applies it to them. *)
From Stdlib Require Import ZArith Lia Bool List Ring Field Setoid Morphisms.
Require Import fv521.Fe fv521.fe_field fv521.curve fv521.cg_group fv521.Ecm.
Import ListNotations.
Local Open Scope Z_scope.

(** ** Reduction modulo p = 2^521 - 1 by a shift *)

(** A number that is congruent to [x] and has about 521 bits less (for [x] of more than 521
    bits): the low 521 bits plus the rest. *)
Definition fred (x : Z) : Z := Z.land x (Z.ones 521) + Z.shiftr x 521.

Lemma fred_feq : forall x, feq (fred x) x.
Proof.
  intros x. unfold fred. rewrite Z.land_ones, Z.shiftr_div_pow2 by lia.
  rewrite (Z.div_mod x (2 ^ 521)) at 3 by lia.
  set (q := x / 2 ^ 521). set (r := x mod 2 ^ 521).
  apply (feq_intro _ _ (- q)). unfold p521. lia.
Qed.

(** [x] is 0 modulo p. For a number below 2^1563 in absolute value three reductions give a
    number from -1 to 2^521, so the test fails only if [x] is not 0 modulo p. *)
Definition fzero (x : Z) : bool :=
  let r := fred (fred (fred x)) in (r =? 0) || (r =? p521).

Lemma fzero_sound : forall x, fzero x = true -> feq x 0.
Proof.
  intros x H. unfold fzero in H. cbv zeta in H.
  rewrite <- (fred_feq x), <- (fred_feq (fred x)), <- (fred_feq (fred (fred x))).
  apply orb_prop in H. destruct H as [H | H]; apply Z.eqb_eq in H; rewrite H.
  - reflexivity.
  - apply (feq_intro _ _ 1). lia.
Qed.

Lemma fzero_sub : forall x y, fzero (x - y) = true -> feq x y.
Proof.
  intros x y H. apply fzero_sound in H.
  transitivity (x - y + y); [ring|]. rewrite H. ring.
Qed.

(** [x] is not 0 and between -p and p, so it is not 0 modulo p. *)
Definition fnonzero (x : Z) : bool := negb (x =? 0) && (- p521 <? x) && (x <? p521).

Lemma fnonzero_sound : forall x, fnonzero x = true -> ~ feq x 0.
Proof.
  intros x H. unfold fnonzero in H.
  apply andb_prop in H. destruct H as [H H3]. apply andb_prop in H. destruct H as [H1 H2].
  apply negb_true_iff, Z.eqb_neq in H1. apply Z.ltb_lt in H2. apply Z.ltb_lt in H3.
  intro E. apply feq_iff in E. destruct E as [k E]. rewrite Z.add_0_l in E.
  pose proof p521_pos.
  assert (Hk : k = 0 \/ 1 <= k \/ k <= -1) by lia.
  destruct Hk as [Hk | [Hk | Hk]].
  - subst k. lia.
  - assert (1 * p521 <= k * p521) by (apply Z.mul_le_mono_nonneg_r; lia). lia.
  - assert (k * p521 <= -1 * p521) by (apply Z.mul_le_mono_nonneg_r; lia). lia.
Qed.

(** ** The chord and the tangent *)

(** The sum of two points with different x, with the equations multiplied by the
    denominators. *)
Lemma chord_sound : forall x1 y1 x2 y2 x3 y3,
  ~ feq (x2 - x1) 0 ->
  feq ((x3 + x1 + x2) * (x2 - x1) ^ 2) ((y2 - y1) ^ 2) ->
  feq ((y3 + y1) * (x2 - x1)) ((y2 - y1) * (x1 - x3)) ->
  pt_eq (pt_add (Aff x1 y1) (Aff x2 y2)) (Aff x3 y3).
Proof.
  intros x1 y1 x2 y2 x3 y3 Hd H1 H2. cbn [pt_add].
  assert (Hx : feqb x1 x2 = false).
  { apply feqb_false. intro E. apply Hd. rewrite E. ring. }
  rewrite Hx. cbv zeta. cbn [pt_eq].
  assert (E3 : feq (fdiv (y2 - y1) (x2 - x1) ^ 2 - x1 - x2) x3).
  { transitivity (fdiv ((x3 + x1 + x2) * (x2 - x1) ^ 2) ((x2 - x1) ^ 2) - x1 - x2).
    - rewrite H1. field. exact Hd.
    - field. exact Hd. }
  split; [exact E3|]. rewrite E3.
  transitivity (fdiv ((y3 + y1) * (x2 - x1)) (x2 - x1) - y1).
  - rewrite H2. field. exact Hd.
  - field. exact Hd.
Qed.

(** The double of a point with y other than 0, in the same way; [n] is 3 x^2 - 3. *)
Lemma tangent_sound : forall x1 y1 x3 y3 n,
  ~ feq y1 0 ->
  feq n (3 * x1 ^ 2 - 3) ->
  feq ((x3 + 2 * x1) * (2 * y1) ^ 2) (n ^ 2) ->
  feq ((y3 + y1) * (2 * y1)) (n * (x1 - x3)) ->
  pt_eq (pt_double (Aff x1 y1)) (Aff x3 y3).
Proof.
  intros x1 y1 x3 y3 n Hy Hn H1 H2. cbn [pt_double].
  rewrite (proj2 (feqb_false y1 0) Hy). cbv zeta. cbn [pt_eq].
  assert (Hd : ~ feq (2 * y1) 0) by (apply feq_mul_neq_0; [exact feq_2_neq_0 | exact Hy]).
  rewrite <- Hn.
  assert (E3 : feq (fdiv n (2 * y1) ^ 2 - 2 * x1) x3).
  { transitivity (fdiv ((x3 + 2 * x1) * (2 * y1) ^ 2) ((2 * y1) ^ 2) - 2 * x1).
    - rewrite H1. field; repeat split; first [exact Hy | exact Hd | exact feq_2_neq_0].
    - field; repeat split; first [exact Hy | exact Hd | exact feq_2_neq_0]. }
  split; [exact E3|]. rewrite E3.
  transitivity (fdiv ((y3 + y1) * (2 * y1)) (2 * y1) - y1).
  - rewrite H2. field; repeat split; first [exact Hy | exact Hd | exact feq_2_neq_0].
  - field; repeat split; first [exact Hy | exact Hd | exact feq_2_neq_0].
Qed.

(** The point with the coordinates [c]. *)
Definition aff (c : Z * Z) : point := Aff (fst c) (snd c).

(** [Q] is the sum of [P] and [D]. The coordinates are expected in [0, p). *)
Definition chord_ok (D P Q : Z * Z) : bool :=
  let '(x1, y1) := P in
  let '(x2, y2) := D in
  let '(x3, y3) := Q in
  let d := x2 - x1 in
  let e := y2 - y1 in
  fnonzero d &&
  fzero ((x3 + x1 + x2) * fred (d * d) - e * e) &&
  fzero ((y3 + y1) * d - e * (x1 - x3)).

Lemma chord_ok_sound : forall D P Q,
  chord_ok D P Q = true -> pt_eq (pt_add (aff P) (aff D)) (aff Q).
Proof.
  intros [x2 y2] [x1 y1] [x3 y3] H. unfold chord_ok in H. cbv zeta in H.
  apply andb_prop in H. destruct H as [H H2]. apply andb_prop in H. destruct H as [Hd H1].
  apply fnonzero_sound in Hd. apply fzero_sub in H1. apply fzero_sub in H2.
  unfold aff. cbn [fst snd]. apply chord_sound; [exact Hd | | exact H2].
  transitivity ((x3 + x1 + x2) * fred ((x2 - x1) * (x2 - x1))).
  - rewrite fred_feq. ring.
  - rewrite H1. ring.
Qed.

(** [Q] is the double of [P]. *)
Definition tangent_ok (P Q : Z * Z) : bool :=
  let '(x1, y1) := P in
  let '(x3, y3) := Q in
  let n := fred (3 * (x1 * x1) - 3) in
  let d := 2 * y1 in
  fnonzero y1 &&
  fzero ((x3 + 2 * x1) * fred (d * d) - n * n) &&
  fzero ((y3 + y1) * d - n * (x1 - x3)).

Lemma tangent_ok_sound : forall P Q,
  tangent_ok P Q = true -> pt_eq (pt_double (aff P)) (aff Q).
Proof.
  intros [x1 y1] [x3 y3] H. unfold tangent_ok in H. cbv zeta in H.
  apply andb_prop in H. destruct H as [H H2]. apply andb_prop in H. destruct H as [Hy H1].
  apply fnonzero_sound in Hy. apply fzero_sub in H1. apply fzero_sub in H2.
  unfold aff. cbn [fst snd].
  apply (tangent_sound x1 y1 x3 y3 (fred (3 * (x1 * x1) - 3))); [exact Hy | | | exact H2].
  - rewrite fred_feq. ring.
  - transitivity ((x3 + 2 * x1) * fred (2 * y1 * (2 * y1))).
    + rewrite fred_feq. ring.
    + rewrite H1. ring.
Qed.

(** ** Candidates for quotients *)

(** A candidate for the inverse of [a] modulo p, by the binary algorithm of Euclid: with
    x1 a = u and x2 a = v modulo p, halve u or v while one is even, else subtract the smaller
    from the larger. Nothing is proved about it. *)
Definition fhalf (x : Z) : Z := if Z.even x then Z.div2 x else Z.div2 (x + p521).

Fixpoint inv_loop (fuel : nat) (u v x1 x2 : Z) : Z :=
  match fuel with
  | O => 0
  | S fuel' =>
      if u =? 1 then x1
      else if v =? 1 then x2
      else if Z.even u then inv_loop fuel' (Z.div2 u) v (fhalf x1) x2
      else if Z.even v then inv_loop fuel' u (Z.div2 v) x1 (fhalf x2)
      else if v <=? u then inv_loop fuel' (u - v) v (x1 - x2) x2
      else inv_loop fuel' u (v - u) x1 (x2 - x1)
  end.

Definition inv_cand (a : Z) : Z := inv_loop 2200 (a mod p521) p521 1 0 mod p521.

(** A candidate for the double of a point, with coordinates in [0, p). *)
Definition dbl_cand (P : Z * Z) : Z * Z :=
  let '(x, y) := P in
  let l := (3 * (x * x) - 3) * inv_cand (2 * y) mod p521 in
  let x3 := (l * l - 2 * x) mod p521 in
  (x3, (l * (x - x3) - y) mod p521).

(** [n] doublings, each of them tested. *)
Fixpoint dbl_iter (n : nat) (P : Z * Z) : option (Z * Z) :=
  match n with
  | O => Some P
  | S n' =>
      let Q := dbl_cand P in
      if tangent_ok P Q then dbl_iter n' Q else None
  end.

Lemma dbl_iter_sound : forall n P Q k,
  dbl_iter n P = Some Q ->
  pt_eq (aff P) (pt_mul k G521) ->
  pt_eq (aff Q) (pt_mul (2 ^ Z.of_nat n * k) G521).
Proof.
  induction n as [|n IH]; intros P Q k H HP.
  - cbn [dbl_iter] in H. injection H as <-. change (2 ^ Z.of_nat 0) with 1.
    rewrite Z.mul_1_l. exact HP.
  - cbn [dbl_iter] in H. cbv zeta in H.
    destruct (tangent_ok P (dbl_cand P)) eqn:E; [|discriminate H].
    apply tangent_ok_sound in E.
    replace (2 ^ Z.of_nat (S n) * k) with (2 ^ Z.of_nat n * (2 * k))
      by (rewrite Nat2Z.inj_succ, Z.pow_succ_r by lia; lia).
    apply (IH _ _ _ H). rewrite <- E, HP. symmetry.
    apply pt_mul_double. exact G521_on_curve.
Qed.

(** One doubling with given coordinates of the result. *)
Lemma tangent_ok_mul : forall P Q k,
  tangent_ok P Q = true ->
  pt_eq (aff P) (pt_mul k G521) ->
  pt_eq (aff Q) (pt_mul (2 * k) G521).
Proof.
  intros P Q k H HP. apply tangent_ok_sound in H. rewrite <- H, HP. symmetry.
  apply pt_mul_double. exact G521_on_curve.
Qed.

(** ** Lists of odd multiples *)

(** Each entry of [l] is the one before it plus [D], and the first is [P] plus [D]. *)
Fixpoint chain_ok (D P : Z * Z) (l : list (Z * Z)) : bool :=
  match l with
  | [] => true
  | Q :: l' => chord_ok D P Q && chain_ok D Q l'
  end.

Lemma chain_ok_sound : forall D l P d i,
  chain_ok D P l = true -> (i < length l)%nat ->
  pt_eq (pt_add (aff (nth i (P :: l) d)) (aff D)) (aff (nth (S i) (P :: l) d)).
Proof.
  intros D. induction l as [|Q l IH]; intros P d i H Hi; cbn [length] in Hi; [lia|].
  cbn [chain_ok] in H. apply andb_prop in H. destruct H as [H1 H2].
  destruct i as [|i].
  - cbn [nth]. apply chord_ok_sound. exact H1.
  - change (nth (S i) (P :: Q :: l) d) with (nth i (Q :: l) d).
    change (nth (S (S i)) (P :: Q :: l) d) with (nth (S i) (Q :: l) d).
    apply IH; [exact H2 | lia].
Qed.

(** The same for the entries [lo + 1], ..., [lo + n] of [l] (those of them that exist). *)
Definition seg_ok (D : Z * Z) (lo n : nat) (l : list (Z * Z)) : bool :=
  match skipn lo l with
  | [] => true
  | P :: t => chain_ok D P (firstn n t)
  end.

(** Entry [i + 1] of [l] is entry [i] plus [D]. *)
Definition step_at (D : Z * Z) (l : list (Z * Z)) (i : nat) : Prop :=
  pt_eq (pt_add (aff (nth i l (0, 0))) (aff D)) (aff (nth (S i) l (0, 0))).

Lemma seg_ok_sound : forall D lo n l i,
  seg_ok D lo n l = true -> (lo <= i < lo + n)%nat -> (S i < length l)%nat ->
  step_at D l i.
Proof.
  intros D lo n l i H Hi Hl. unfold seg_ok in H. unfold step_at.
  replace i with (lo + (i - lo))%nat by lia.
  replace (S (lo + (i - lo))) with (lo + S (i - lo))%nat by lia.
  rewrite <- !nth_skipn.
  assert (Hs : length (skipn lo l) = (length l - lo)%nat) by apply length_skipn.
  destruct (skipn lo l) as [|P t]; cbn [length] in Hs; [lia|].
  assert (Hf : (i - lo < length (firstn n t))%nat) by (rewrite length_firstn; lia).
  pose proof (chain_ok_sound D (firstn n t) P (0, 0) (i - lo)%nat H Hf) as E.
  destruct (i - lo)%nat as [|j] eqn:Ej.
  - cbn [nth] in E |- *. rewrite nth_firstn in E.
    destruct (0 <? n)%nat eqn:E0; [exact E | apply Nat.ltb_ge in E0; lia].
  - cbn [nth] in E |- *. rewrite !nth_firstn in E.
    destruct (j <? n)%nat eqn:E0; [|apply Nat.ltb_ge in E0; lia].
    destruct (S j <? n)%nat eqn:E1; [exact E | apply Nat.ltb_ge in E1; lia].
Qed.

(** The segments [k m], ..., [k m + m] for k < [c] cover the steps below [c m]. *)
Lemma segs_ok_sound : forall D m c l,
  (0 < m)%nat ->
  (forall k, (k < c)%nat -> seg_ok D (k * m) m l = true) ->
  forall i, (i < c * m)%nat -> (S i < length l)%nat -> step_at D l i.
Proof.
  intros D m c l Hm H i Hi Hl.
  apply (seg_ok_sound D ((i / m) * m) m l i).
  - apply H. apply Nat.Div0.div_lt_upper_bound. lia.
  - pose proof (Nat.div_mod_eq i m). pose proof (Nat.mod_upper_bound i m). lia.
  - exact Hl.
Qed.

(** If the first entry is k0 G, [D] is 2 k0 G and each entry is the one before it plus [D],
    then entry [i] is (2 i + 1) k0 G. *)
Lemma chain_mul : forall k0 D l,
  pt_eq (aff (nth 0 l (0, 0))) (pt_mul k0 G521) ->
  pt_eq (aff D) (pt_mul (2 * k0) G521) ->
  (forall i, (S i < length l)%nat -> step_at D l i) ->
  forall i, (i < length l)%nat ->
  pt_eq (aff (nth i l (0, 0))) (pt_mul ((2 * Z.of_nat i + 1) * k0) G521).
Proof.
  intros k0 D l H0 HD Hs. induction i as [|i IH]; intros Hi.
  - change (2 * Z.of_nat 0 + 1) with 1. rewrite Z.mul_1_l. exact H0.
  - pose proof (Hs i Hi) as E. unfold step_at in E. rewrite <- E, IH by lia. rewrite HD.
    replace ((2 * Z.of_nat (S i) + 1) * k0) with ((2 * Z.of_nat i + 1) * k0 + 2 * k0) by lia.
    symmetry. apply pt_mul_add. exact G521_on_curve.
Qed.

(** ** Coordinates in [0, p) *)

Definition coord_ok (c : Z * Z) : bool :=
  (0 <=? fst c) && (fst c <? p521) && (0 <=? snd c) && (snd c <? p521).

Lemma coord_ok_sound : forall c, coord_ok c = true ->
  0 <= fst c < p521 /\ 0 <= snd c < p521.
Proof.
  intros c H. unfold coord_ok in H.
  apply andb_prop in H. destruct H as [H H4]. apply andb_prop in H. destruct H as [H H3].
  apply andb_prop in H. destruct H as [H1 H2].
  apply Z.leb_le in H1. apply Z.ltb_lt in H2. apply Z.leb_le in H3. apply Z.ltb_lt in H4.
  lia.
Qed.
