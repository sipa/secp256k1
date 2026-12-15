(** The encoding of points of the signature scheme (Schnorr.v): point_to_bytes(P) is an array of
    66 bytes that determines the point, and point_from_bytes(x) is the point with point_to_bytes(P)
    = x, if there is one.

    Two points with the same x have the y coordinates y and p - y, of which one is even and
    one is odd, because the curve has no point with y = 0 ([on_curve_odd] of curve_order2.v):
    this is [same_x_parity], and the other statements follow from it.

    Most of this file is about the code of a point, the integer x(P) + 2^521 (y(P) mod 2)
    below 2^522: [bytes_pt] is its encoding in 66 bytes, and [point_of] is the point of a
    code. point_to_bytes(P) is [bytes_pt P] with 8 added to the first byte, the header byte, and
    point_from_bytes is [point_of] for the code of an array whose header byte is in the range 8..11
    ([point_to_bytes_bytes_pt], [point_from_bytes_point_of]). *)
From Stdlib Require Import ZArith List Lia Bool Zpow_facts Setoid Morphisms.
Require Import VST.zlist.sublist.
Require Import fv521.Fe fv521.fe_field fv521.curve fv521.cg_group fv521.curve_order2.
Require Import fv521.inv_sqrt_theory fv521.inv_sqrt_facts.
Require Import fv521.conv_b66_lemmas fv521.Schnorr fv521.sp_bytes.
Import ListNotations.
Local Open Scope Z_scope.

Lemma p521_eq : p521 = 2 ^ 521 - 1.
Proof. reflexivity. Qed.

(** ** The code of a point *)

(** The code of a point in 66 bytes. *)
Definition bytes_pt (P : point) : list Z := bytes 66 (x_of P + 2 ^ 521 * (y_of P mod 2)).

(** The steps of point_from_bytes from "fail if u >= p" on, for an X coordinate [u] and the parity
    [par] of the Y coordinate. *)
Definition point_xo (u par : Z) : option point :=
  if p521 <=? u then None else
  let c := (u ^ 3 - 3 * u + b521) mod p521 in
  let y := c ^ ((p521 + 1) / 4) mod p521 in
  if negb (c =? y ^ 2 mod p521) then None else
  Some (Aff u (if y mod 2 =? par then y else p521 - y)).

(** The point of a code [v]: the X coordinate is v mod 2^521, and the parity of the Y
    coordinate is floor(v / 2^521). *)
Definition point_of (v : Z) : option point :=
  if 2 ^ 522 <=? v then None else point_xo (v mod 2 ^ 521) (v / 2 ^ 521).


(** ** x(P), y(P) and is_infinite(P) *)

Lemma x_of_range : forall P, 0 <= x_of P < p521.
Proof.
  intros [|x y]; cbn [x_of]; [pose proof p521_pos; lia | apply Z.mod_pos_bound, p521_pos].
Qed.

Lemma y_of_range : forall P, 0 <= y_of P < p521.
Proof.
  intros [|x y]; cbn [y_of]; [pose proof p521_pos; lia | apply Z.mod_pos_bound, p521_pos].
Qed.

Lemma is_infinite_false_iff : forall P, is_infinite P = false <-> ~ pt_eq P Inf.
Proof.
  intros [|x y]; cbn [is_infinite pt_eq]; split; intro H.
  - discriminate.
  - exfalso. apply H. exact I.
  - intro H0. exact H0.
  - reflexivity.
Qed.

Lemma is_infinite_true_iff : forall P, is_infinite P = true <-> pt_eq P Inf.
Proof.
  intros [|x y]; cbn [is_infinite pt_eq]; split; intro H;
    first [reflexivity | exact I | discriminate | contradiction].
Qed.

(** They depend only on the point up to [pt_eq]. *)
#[export] Instance is_infinite_Proper : Proper (pt_eq ==> eq) is_infinite.
Proof. intros [|x y] [|x' y'] H; cbn [pt_eq] in H; try contradiction; reflexivity. Qed.

Lemma pt_eq_coords : forall P Q, pt_eq P Q -> x_of P = x_of Q /\ y_of P = y_of Q.
Proof.
  intros [|x y] [|x' y'] H; cbn [pt_eq] in H; try contradiction; cbn [x_of y_of].
  - split; reflexivity.
  - exact H.
Qed.

#[export] Instance x_of_Proper : Proper (pt_eq ==> eq) x_of.
Proof. intros P Q H. apply (pt_eq_coords P Q H). Qed.

#[export] Instance y_of_Proper : Proper (pt_eq ==> eq) y_of.
Proof. intros P Q H. apply (pt_eq_coords P Q H). Qed.

(** Points other than infinity with the same coordinates are equal. *)
Lemma coords_pt_eq : forall P Q, is_infinite P = false -> is_infinite Q = false ->
  x_of P = x_of Q -> y_of P = y_of Q -> pt_eq P Q.
Proof.
  intros [|x y] [|x' y'] HP HQ Hx Hy; try discriminate.
  cbn [x_of y_of] in Hx, Hy. cbn [pt_eq]. split; assumption.
Qed.

Lemma pt_eq_Aff_coords : forall P, is_infinite P = false -> pt_eq P (Aff (x_of P) (y_of P)).
Proof.
  intros [|x y] HP; [discriminate|]. cbn [x_of y_of pt_eq].
  split; symmetry; apply feq_mod.
Qed.

(** The Y coordinate of a point of the curve other than infinity is not 0. *)
Lemma y_of_pos : forall P, on_curve P -> is_infinite P = false -> 0 < y_of P < p521.
Proof.
  intros [|x y] HP HI; [discriminate|].
  pose proof (on_curve_odd _ HP) as Hy. cbn [pt_odd] in Hy. cbn [y_of].
  rewrite feq_zero_iff in Hy. pose proof (Z.mod_pos_bound y p521 p521_pos). lia.
Qed.

(** ** Points with the same X coordinate *)

(** y and p - y have different parities. *)
Lemma neg_parity : forall y, (p521 - y) mod 2 <> y mod 2.
Proof. intro y. pose proof p521_eq. Z.to_euclidean_division_equations. lia. Qed.

Lemma feq_p_sub : forall y, feq (p521 - y) (- y).
Proof. intro y. apply (feq_intro _ _ 1). lia. Qed.

Lemma feq_sqr_p_sub : forall y, feq ((p521 - y) ^ 2) (y ^ 2).
Proof. intro y. rewrite feq_p_sub. ring. Qed.

(** Points of the curve other than infinity with the same X coordinate and the same parity
    of the Y coordinate are equal. *)
Lemma same_x_parity : forall P Q, on_curve P -> on_curve Q ->
  is_infinite P = false -> is_infinite Q = false ->
  x_of P = x_of Q -> y_of P mod 2 = y_of Q mod 2 -> pt_eq P Q.
Proof.
  intros [|x y] [|x' y'] HP HQ IP IQ Hx Hy; try discriminate.
  pose proof (y_of_pos _ HQ IQ) as Hq.
  cbn [x_of y_of] in Hx, Hy, Hq. cbn [pt_eq]. split; [exact Hx|].
  destruct (feq_dec y y') as [E | E]; [exact E | exfalso].
  pose proof (same_x_opposite x y x' y' HP HQ Hx E) as Ho. unfold feq in Ho.
  rewrite (Z.mod_opp_l_nz y' p521) in Ho by lia.
  rewrite Ho in Hy. exact (neg_parity _ Hy).
Qed.

(** ** The bytes of the code of a point *)

Lemma bytes_pt_arg_range : forall P, 0 <= x_of P + 2 ^ 521 * (y_of P mod 2) < 2 ^ 522.
Proof.
  intro P. pose proof (x_of_range P). pose proof (Z.mod_pos_bound (y_of P) 2 ltac:(lia)).
  pose proof p521_eq. lia.
Qed.

Lemma Zlength_bytes_pt : forall P, Zlength (bytes_pt P) = 66.
Proof. intro P. unfold bytes_pt. apply Zlength_bytes. lia. Qed.

Lemma bytes_pt_range : forall P, bytes_ok (bytes_pt P).
Proof. intro P. unfold bytes_pt. apply bytes_range. Qed.

(** The integer that [bytes_pt P] encodes: the code of P. *)
Lemma int_bytes_pt_eq : forall P, int (bytes_pt P) = x_of P + 2 ^ 521 * (y_of P mod 2).
Proof.
  intro P. unfold bytes_pt. apply int_bytes; [lia|]. change (8 * 66) with 528.
  pose proof (bytes_pt_arg_range P). lia.
Qed.

Lemma int_bytes_pt_range : forall P, 0 <= int (bytes_pt P) < 2 ^ 522.
Proof. intro P. rewrite int_bytes_pt_eq. apply bytes_pt_arg_range. Qed.

Lemma int_bytes_pt_mod : forall P, int (bytes_pt P) mod 2 ^ 521 = x_of P.
Proof.
  intro P. rewrite int_bytes_pt_eq. pose proof (x_of_range P). pose proof p521_eq.
  symmetry. apply Z.mod_unique with (y_of P mod 2); lia.
Qed.

Lemma int_bytes_pt_div : forall P, int (bytes_pt P) / 2 ^ 521 = y_of P mod 2.
Proof.
  intro P. rewrite int_bytes_pt_eq. pose proof (x_of_range P). pose proof p521_eq.
  symmetry. apply Z.div_unique with (x_of P); lia.
Qed.

Lemma bytes_int_bytes_pt : forall P, bytes 66 (int (bytes_pt P)) = bytes_pt P.
Proof. intro P. apply bytes_int; [apply Zlength_bytes_pt | apply bytes_pt_range]. Qed.

(** An integer is the code of P exactly if its low 521 bits are x(P) and the bit above
    them is the parity of y(P). *)
Lemma int_bytes_pt_iff : forall P v, int (bytes_pt P) = v <->
  0 <= v < 2 ^ 522 /\ x_of P = v mod 2 ^ 521 /\ y_of P mod 2 = v / 2 ^ 521.
Proof.
  intros P v. split.
  - intros <-. rewrite int_bytes_pt_mod, int_bytes_pt_div.
    split; [apply int_bytes_pt_range | split; reflexivity].
  - intros (Hv & Hx & Hy). rewrite int_bytes_pt_eq, Hx, Hy.
    pose proof (Z.div_mod v (2 ^ 521)). lia.
Qed.

Lemma int_bytes_pt_eqb : forall P r, 0 <= r < 2 ^ 522 ->
  (int (bytes_pt P) =? r) = (y_of P mod 2 =? r / 2 ^ 521) && (x_of P =? r mod 2 ^ 521).
Proof.
  intros P r Hr. pose proof (int_bytes_pt_iff P r) as H.
  destruct (Z.eqb_spec (int (bytes_pt P)) r) as [E | E].
  - apply H in E. destruct E as (_ & -> & ->). rewrite !Z.eqb_refl. reflexivity.
  - destruct (Z.eqb_spec (y_of P mod 2) (r / 2 ^ 521)) as [Ey | Ey]; [|reflexivity].
    destruct (Z.eqb_spec (x_of P) (r mod 2 ^ 521)) as [Ex | Ex]; [|reflexivity].
    exfalso. apply E. apply H. auto.
Qed.

(** The first byte of [bytes_pt P] holds the parity of y(P) and the top bit of x(P), and
    the other 65 bytes are the encoding of the low 520 bits of x(P). *)
Lemma bytes_pt_cons : forall P,
  bytes_pt P = (2 * (y_of P mod 2) + x_of P / 2 ^ 520) :: be_bytes 65 (x_of P mod 2 ^ 520).
Proof.
  intro P. unfold bytes_pt. pose proof (bytes_pt_arg_range P) as Hr.
  rewrite bytes66_cons by lia.
  replace (x_of P + 2 ^ 521 * (y_of P mod 2))
    with (x_of P + 2 * (y_of P mod 2) * 2 ^ 520) by lia.
  rewrite Z.div_add, Z.mod_add by lia. f_equal. lia.
Qed.

Lemma bytes_pt_first : forall P, Znth 0 (bytes_pt P) = 2 * (y_of P mod 2) + x_of P / 2 ^ 520.
Proof. intro P. rewrite bytes_pt_cons. apply Znth_0_cons. Qed.

(** The first byte is at most 3. *)
Lemma bytes_pt_first_range : forall P, 0 <= Znth 0 (bytes_pt P) <= 3.
Proof.
  intro P. rewrite bytes_pt_first. pose proof (x_of_range P). pose proof p521_eq.
  pose proof (Z.mod_pos_bound (y_of P) 2 ltac:(lia)).
  assert (0 <= x_of P / 2 ^ 520 < 2)
    by (split; [apply Z.div_pos; lia | apply Z.div_lt_upper_bound; lia]).
  lia.
Qed.

(** [bytes_pt P] depends only on the point up to [pt_eq]. *)
#[export] Instance bytes_pt_Proper : Proper (pt_eq ==> eq) bytes_pt.
Proof.
  intros P Q H. unfold bytes_pt. destruct (pt_eq_coords P Q H) as [-> ->]. reflexivity.
Qed.

Lemma bytes_pt_proper : forall P Q, pt_eq P Q -> bytes_pt P = bytes_pt Q.
Proof. exact bytes_pt_Proper. Qed.

(** Points with the same code are equal. *)
Lemma int_bytes_pt_inj : forall P Q, on_curve P -> on_curve Q ->
  is_infinite P = false -> is_infinite Q = false ->
  int (bytes_pt P) = int (bytes_pt Q) -> pt_eq P Q.
Proof.
  intros P Q HP HQ IP IQ H.
  apply (int_bytes_pt_iff P) in H. destruct H as (_ & Hx & Hy).
  rewrite int_bytes_pt_mod in Hx. rewrite int_bytes_pt_div in Hy.
  apply same_x_parity; assumption.
Qed.

(** ** The point of a code *)

(** The exponent (p + 1) / 4 of the square root is 2^519, the exponent of [fsqrt]. *)
Lemma sqrt_exp : (p521 + 1) / 4 = 2 ^ 519.
Proof. reflexivity. Qed.

Lemma pow_sqrt_exp : forall c, c ^ ((p521 + 1) / 4) mod p521 = fsqrt c.
Proof. intro c. rewrite sqrt_exp. unfold fsqrt. reflexivity. Qed.

Lemma fsqrt_mod : forall c, fsqrt (c mod p521) = fsqrt c.
Proof. intro c. unfold fsqrt. symmetry. apply Zpower_mod. exact p521_pos. Qed.

Lemma fsqrt_range : forall c, 0 <= fsqrt c < p521.
Proof. intro c. unfold fsqrt. apply Z.mod_pos_bound. exact p521_pos. Qed.

(** [fsqrt] is a power with the exponent 2^519: nothing below may unfold it. *)
Local Opaque fsqrt.

(** The square root of the right hand side of the equation of the curve is not 0: the
    cubic has no root ([cubic_no_root]). *)
Lemma fsqrt_curve_pos : forall x,
  feq (fsqrt (x ^ 3 - 3 * x + b521) ^ 2) (x ^ 3 - 3 * x + b521) ->
  0 < fsqrt (x ^ 3 - 3 * x + b521) < p521.
Proof.
  intros x H. pose proof (fsqrt_range (x ^ 3 - 3 * x + b521)) as Hr.
  assert (Hn : fsqrt (x ^ 3 - 3 * x + b521) <> 0).
  { intro E. rewrite E in H. apply (cubic_no_root x).
    transitivity (0 ^ 2); [symmetry; exact H | reflexivity]. }
  lia.
Qed.

(** [point_of], with the square root as [fsqrt] and the comparison of c and y^2 as
    [feqb]. *)
Lemma point_of_eq : forall v,
  point_of v =
  if 2 ^ 522 <=? v then None else
  if p521 <=? v mod 2 ^ 521 then None else
  if feqb (fsqrt ((v mod 2 ^ 521) ^ 3 - 3 * (v mod 2 ^ 521) + b521) ^ 2)
          ((v mod 2 ^ 521) ^ 3 - 3 * (v mod 2 ^ 521) + b521)
  then Some (Aff (v mod 2 ^ 521)
               (if fsqrt ((v mod 2 ^ 521) ^ 3 - 3 * (v mod 2 ^ 521) + b521) mod 2 =? v / 2 ^ 521
                then fsqrt ((v mod 2 ^ 521) ^ 3 - 3 * (v mod 2 ^ 521) + b521)
                else p521 - fsqrt ((v mod 2 ^ 521) ^ 3 - 3 * (v mod 2 ^ 521) + b521)))
  else None.
Proof.
  intro v. unfold point_of, point_xo. cbv zeta. rewrite pow_sqrt_exp, fsqrt_mod.
  set (x := v mod 2 ^ 521). set (c := x ^ 3 - 3 * x + b521). set (y := fsqrt c).
  replace (c mod p521 =? y ^ 2 mod p521) with (feqb (y ^ 2) c)
    by (unfold feqb; apply Z.eqb_sym).
  destruct (2 ^ 522 <=? v); [reflexivity|]. destruct (p521 <=? x); [reflexivity|].
  destruct (feqb (y ^ 2) c); reflexivity.
Qed.

Lemma Some_inj : forall (A : Type) (a b : A), Some a = Some b -> a = b.
Proof. intros A a b H. injection H. trivial. Qed.

(** What a result of [point_of] is. *)
Lemma point_of_inv : forall v P, point_of v = Some P ->
  v < 2 ^ 522 /\ v mod 2 ^ 521 < p521 /\
  feq (fsqrt ((v mod 2 ^ 521) ^ 3 - 3 * (v mod 2 ^ 521) + b521) ^ 2)
      ((v mod 2 ^ 521) ^ 3 - 3 * (v mod 2 ^ 521) + b521) /\
  P = Aff (v mod 2 ^ 521)
        (if fsqrt ((v mod 2 ^ 521) ^ 3 - 3 * (v mod 2 ^ 521) + b521) mod 2 =? v / 2 ^ 521
         then fsqrt ((v mod 2 ^ 521) ^ 3 - 3 * (v mod 2 ^ 521) + b521)
         else p521 - fsqrt ((v mod 2 ^ 521) ^ 3 - 3 * (v mod 2 ^ 521) + b521)).
Proof.
  intros v P H. rewrite point_of_eq in H.
  destruct (Z.leb_spec (2 ^ 522) v) as [|Hv]; [discriminate|].
  destruct (Z.leb_spec p521 (v mod 2 ^ 521)) as [|Hx]; [discriminate|].
  destruct (feqb _ _) eqn:Hc in H; [|discriminate].
  apply feqb_true in Hc. apply Some_inj in H.
  split; [exact Hv | split; [exact Hx | split; [exact Hc | symmetry; exact H]]].
Qed.

(** [point_of] fails exactly in three cases. *)
Lemma point_of_none_iff : forall v,
  point_of v = None <->
  2 ^ 522 <= v \/ p521 <= v mod 2 ^ 521 \/
  feqb (fsqrt ((v mod 2 ^ 521) ^ 3 - 3 * (v mod 2 ^ 521) + b521) ^ 2)
       ((v mod 2 ^ 521) ^ 3 - 3 * (v mod 2 ^ 521) + b521) = false.
Proof.
  intro v. rewrite point_of_eq.
  destruct (Z.leb_spec (2 ^ 522) v) as [Hv|Hv]; [tauto|].
  destruct (Z.leb_spec p521 (v mod 2 ^ 521)) as [Hx|Hx]; [tauto|].
  destruct (feqb _ _); split; intro H; try reflexivity; try discriminate; try tauto.
  destruct H as [H | [H | H]]; [lia | lia | discriminate].
Qed.

(** A result of [point_of] is a point of the curve other than infinity. This does not need
    0 <= v. *)
Lemma point_of_on_curve : forall v P, point_of v = Some P -> on_curve P /\ is_infinite P = false.
Proof.
  intros v P H. destruct (point_of_inv v P H) as (_ & _ & Hc & ->). split; [|reflexivity].
  cbn [on_curve]. destruct (_ =? _); [exact Hc|].
  etransitivity; [apply feq_sqr_p_sub | exact Hc].
Qed.

(** Its X coordinate is v mod 2^521. *)
Lemma point_of_x : forall v P, point_of v = Some P -> x_of P = v mod 2 ^ 521.
Proof.
  intros v P H. destruct (point_of_inv v P H) as (_ & Hx & _ & ->). cbn [x_of].
  apply Z.mod_small. pose proof (Z.mod_pos_bound v (2 ^ 521) ltac:(lia)). lia.
Qed.

(** Its Y coordinate is the square root y that [fsqrt] gives, or p - y. *)
Lemma point_of_y : forall v P, point_of v = Some P ->
  y_of P = if fsqrt ((v mod 2 ^ 521) ^ 3 - 3 * (v mod 2 ^ 521) + b521) mod 2 =? v / 2 ^ 521
           then fsqrt ((v mod 2 ^ 521) ^ 3 - 3 * (v mod 2 ^ 521) + b521)
           else p521 - fsqrt ((v mod 2 ^ 521) ^ 3 - 3 * (v mod 2 ^ 521) + b521).
Proof.
  intros v P H. destruct (point_of_inv v P H) as (_ & _ & Hc & ->). cbn [y_of].
  pose proof (fsqrt_curve_pos _ Hc) as Hy.
  destruct (_ =? _); apply Z.mod_small; lia.
Qed.

(** The parity of its Y coordinate is the bit 521 of v. *)
Lemma point_of_y_parity : forall v P, 0 <= v -> point_of v = Some P ->
  y_of P mod 2 = v / 2 ^ 521.
Proof.
  intros v P Hv H. rewrite (point_of_y v P H).
  destruct (point_of_inv v P H) as (Hv2 & _ & Hc & _).
  pose proof (fsqrt_curve_pos _ Hc) as Hy.
  set (y := fsqrt ((v mod 2 ^ 521) ^ 3 - 3 * (v mod 2 ^ 521) + b521)) in *.
  assert (Hh : 0 <= v / 2 ^ 521 < 2)
    by (split; [apply Z.div_pos; lia | apply Z.div_lt_upper_bound; lia]).
  destruct (Z.eqb_spec (y mod 2) (v / 2 ^ 521)) as [E | E]; [exact E|].
  pose proof (neg_parity y). pose proof (Z.mod_pos_bound y 2 ltac:(lia)).
  pose proof (Z.mod_pos_bound (p521 - y) 2 ltac:(lia)). lia.
Qed.

(** What [point_of] returns for v is a point with the code v. *)
Lemma point_of_some_enc : forall v P, 0 <= v -> point_of v = Some P ->
  on_curve P /\ is_infinite P = false /\ int (bytes_pt P) = v.
Proof.
  intros v P Hv H. destruct (point_of_on_curve v P H) as [HP HI].
  split; [exact HP | split; [exact HI|]].
  apply int_bytes_pt_iff. destruct (point_of_inv v P H) as (Hv2 & _).
  split; [lia | split; [exact (point_of_x v P H) | exact (point_of_y_parity v P Hv H)]].
Qed.

(** It is the only such point. *)
Lemma point_of_unique : forall v P Q, 0 <= v -> point_of v = Some P ->
  on_curve Q -> is_infinite Q = false -> int (bytes_pt Q) = v -> pt_eq P Q.
Proof.
  intros v P Q Hv H HQ IQ E. destruct (point_of_some_enc v P Hv H) as (HP & IP & EP).
  apply int_bytes_pt_inj; try assumption. congruence.
Qed.

(** [point_of] succeeds if the curve has a point with the X coordinate v mod 2^521. *)
Lemma point_of_is_some : forall v y, v < 2 ^ 522 -> v mod 2 ^ 521 < p521 ->
  on_curve (Aff (v mod 2 ^ 521) y) -> exists P, point_of v = Some P.
Proof.
  intros v y Hv Hx Hy. rewrite point_of_eq.
  destruct (Z.leb_spec (2 ^ 522) v); [lia|].
  destruct (Z.leb_spec p521 (v mod 2 ^ 521)); [lia|].
  rewrite (proj2 (xo_test (v mod 2 ^ 521))) by (exists y; exact Hy).
  eexists. reflexivity.
Qed.

(** It returns the point P, up to [pt_eq], for the code of P. *)
Lemma point_of_int_bytes_pt : forall P, on_curve P -> is_infinite P = false ->
  exists P', point_of (int (bytes_pt P)) = Some P' /\ pt_eq P' P.
Proof.
  intros P HP HI. pose proof (int_bytes_pt_range P) as Hr.
  destruct (point_of_is_some (int (bytes_pt P)) (y_of P)) as [P' H'].
  - lia.
  - rewrite int_bytes_pt_mod. apply x_of_range.
  - rewrite int_bytes_pt_mod. rewrite <- (pt_eq_Aff_coords P HI). exact HP.
  - exists P'. split; [exact H'|].
    apply (point_of_unique (int (bytes_pt P))); auto. lia.
Qed.

(** If it fails, no point has the code v. *)
Lemma point_of_none_enc : forall v P, 0 <= v -> point_of v = None ->
  on_curve P -> is_infinite P = false -> int (bytes_pt P) <> v.
Proof.
  intros v P Hv H HP HI E. destruct (point_of_int_bytes_pt P HP HI) as (P' & H' & _).
  rewrite E in H'. congruence.
Qed.

(** [point_of] for a point that is given by its coordinates: if x = v mod 2^521 is below p,
    the cubic of x is a square, and y is a square root of it with the parity that bit 521
    of v gives, then the point of v is the point (x, y). (secp521r1_ge_set_xo_var gives such a
    y; a root y of a point of the curve is never 0.) *)
Lemma point_of_xo : forall v y, 0 <= v < 2 ^ 522 -> v mod 2 ^ 521 < p521 ->
  feqb (fsqrt ((v mod 2 ^ 521) ^ 3 - 3 * (v mod 2 ^ 521) + b521) ^ 2)
       ((v mod 2 ^ 521) ^ 3 - 3 * (v mod 2 ^ 521) + b521) = true ->
  feq (y ^ 2) (fsqrt ((v mod 2 ^ 521) ^ 3 - 3 * (v mod 2 ^ 521) + b521) ^ 2) ->
  (~ feq y 0 -> (y mod p521) mod 2 = v / 2 ^ 521) ->
  exists P, point_of v = Some P /\ pt_eq P (Aff (v mod 2 ^ 521) y).
Proof.
  intros v y Hv Hx Hc Hy Hpar. apply feqb_true in Hc.
  assert (HQ : on_curve (Aff (v mod 2 ^ 521) y)).
  { cbn [on_curve]. etransitivity; [exact Hy | exact Hc]. }
  destruct (point_of_is_some v y) as [P HP]; [lia | exact Hx | exact HQ|].
  exists P. split; [exact HP|].
  apply (point_of_unique v); [lia | exact HP | exact HQ | reflexivity|].
  apply int_bytes_pt_iff. cbn [x_of y_of]. split; [exact Hv | split].
  - apply Z.mod_small. pose proof (Z.mod_pos_bound v (2 ^ 521) ltac:(lia)). lia.
  - apply Hpar. exact (on_curve_odd _ HQ).
Qed.

(** ** point_to_bytes(P) *)

(** An array of one byte. *)
Lemma bytes1 : forall v, 0 <= v < 256 -> bytes 1 v = [v].
Proof.
  intros v Hv. change (bytes 1 v) with (be_bytes 1 v).
  rewrite be_bytes_cons. cbn [Nat.pred Z.of_nat be_bytes].
  change (256 ^ 0) with 1. rewrite Z.div_1_r, Z.mod_small by lia. reflexivity.
Qed.

Lemma int1 : forall b, int [b] = b.
Proof. intro b. unfold int. cbn. lia. Qed.

(** The header byte x[0:1] of an array, as an integer. *)
Lemma int_header : forall x : list Z, 0 < Zlength x -> int (sublist 0 1 x) = Znth 0 x.
Proof.
  intros x Hl. rewrite sublist_one by lia. apply int1.
Qed.

(** The bit operations of the document as arithmetic: "x & 1" is x mod 2, and "x >> i" is
    floor(x / 2^i). *)
Lemma land1_mod2 : forall x, Z.land x 1 = x mod 2.
Proof. intro x. change (Z.land x (Z.ones 1) = x mod 2 ^ 1). apply Z.land_ones. lia. Qed.

Lemma shiftr_pow2_div : forall x i, 0 <= i -> Z.shiftr x i = x / 2 ^ i.
Proof. intros x i Hi. apply Z.shiftr_div_pow2. exact Hi. Qed.

(** "bytes(66, x)[1:66]" is the encoding of the low 520 bits of x. *)
Lemma bytes66_tail : forall x, sublist 1 66 (bytes 66 x) = bytes 65 (x mod 2 ^ 520).
Proof.
  intro x. rewrite (bytes_cons 66 x) by lia. rewrite sublist_1_cons.
  change (66 - 1) with 65. rewrite sublist_same by (rewrite ?Zlength_bytes; lia).
  symmetry. change (2 ^ 520) with (2 ^ (8 * 65)). apply bytes_mod. lia.
Qed.

(** "int(bytes(1, b) || x[1:66])" for a byte b and an array x of 66 bytes or more: b is in
    front of the 520 bits of the 65 bytes. *)
Lemma int_byte_tail65 : forall b (x : list Z), 0 <= b < 256 -> 66 <= Zlength x ->
  int (bytes 1 b ++ sublist 1 66 x) = 2 ^ 520 * b + int (sublist 1 66 x).
Proof.
  intros b x Hb Hl. rewrite bytes1 by exact Hb. cbn [app].
  apply int_cons65. rewrite Zlength_sublist by lia. reflexivity.
Qed.

(** The header byte of point_to_bytes(P) is in the range 8..11. *)
Lemma point_to_bytes_header_range : forall P, 8 <= 8 + 2 * (y_of P mod 2) + x_of P / 2 ^ 520 <= 11.
Proof.
  intro P. pose proof (x_of_range P). pose proof p521_eq.
  pose proof (Z.mod_pos_bound (y_of P) 2 ltac:(lia)).
  assert (0 <= x_of P / 2 ^ 520 < 2)
    by (split; [apply Z.div_pos; lia | apply Z.div_lt_upper_bound; lia]).
  lia.
Qed.

(** point_to_bytes(P) with its bit operations as arithmetic: "y(P) & 1" is y(P) mod 2,
    "x(P) >> 520" is floor(x(P) / 2^520), and "bytes(66, x(P))[1:66]" is
    bytes(65, x(P) mod 2^520). *)
Lemma point_to_bytes_eq : forall P,
  point_to_bytes P =
  bytes 1 (8 + 2 * (y_of P mod 2) + x_of P / 2 ^ 520) ++ bytes 65 (x_of P mod 2 ^ 520).
Proof.
  intro P. unfold point_to_bytes.
  rewrite land1_mod2, shiftr_pow2_div, bytes66_tail by lia. reflexivity.
Qed.

(** point_to_bytes(P) is the header byte and the encoding of the low 520 bits of x(P). *)
Lemma point_to_bytes_cons : forall P,
  point_to_bytes P
  = (8 + 2 * (y_of P mod 2) + x_of P / 2 ^ 520) :: be_bytes 65 (x_of P mod 2 ^ 520).
Proof.
  intro P. rewrite point_to_bytes_eq. pose proof (point_to_bytes_header_range P).
  rewrite bytes1 by lia. reflexivity.
Qed.

(** It is the bytes of the code of P, with 8 added to the first byte. *)
Lemma point_to_bytes_bytes_pt : forall P,
  point_to_bytes P = (8 + Znth 0 (bytes_pt P)) :: sublist 1 66 (bytes_pt P).
Proof.
  intro P. rewrite point_to_bytes_cons, bytes_pt_cons. rewrite Znth_0_cons.
  rewrite sublist_1_cons. rewrite sublist_same; [f_equal; lia | reflexivity|].
  rewrite Zlength_be_bytes. reflexivity.
Qed.

Lemma Zlength_point_to_bytes : forall P, Zlength (point_to_bytes P) = 66.
Proof.
  intro P. rewrite point_to_bytes_cons, Zlength_cons, Zlength_be_bytes. reflexivity.
Qed.

Lemma point_to_bytes_range : forall P, bytes_ok (point_to_bytes P).
Proof.
  intro P. rewrite point_to_bytes_cons. pose proof (point_to_bytes_header_range P).
  apply Forall_cons; [lia | apply be_bytes_range].
Qed.

Lemma point_to_bytes_first : forall P,
  Znth 0 (point_to_bytes P) = 8 + 2 * (y_of P mod 2) + x_of P / 2 ^ 520.
Proof. intro P. rewrite point_to_bytes_cons. apply Znth_0_cons. Qed.

Lemma point_to_bytes_first_range : forall P, 8 <= Znth 0 (point_to_bytes P) <= 11.
Proof. intro P. rewrite point_to_bytes_first. apply point_to_bytes_header_range. Qed.

(** point_to_bytes(P) depends only on the point up to [pt_eq]. *)
#[export] Instance point_to_bytes_Proper : Proper (pt_eq ==> eq) point_to_bytes.
Proof.
  intros P Q H. unfold point_to_bytes. destruct (pt_eq_coords P Q H) as [-> ->]. reflexivity.
Qed.

(** ** point_from_bytes(x) *)

(** The code of an array of 66 bytes with the header byte of a point: the header byte
    without bit 3, and the other 65 bytes. *)
Definition code_of (x : list Z) : Z := (Znth 0 x - 8) * 2 ^ 520 + int (sublist 1 66 x).

Lemma int_tail65_range : forall x, Zlength x = 66 -> bytes_ok x ->
  0 <= int (sublist 1 66 x) < 2 ^ 520.
Proof.
  intros x Hl Hb. pose proof (int_range (sublist 1 66 x) (Forall_sublist _ 1 66 x Hb)) as H.
  rewrite Zlength_sublist in H by lia. exact H.
Qed.

Lemma code_of_range : forall x, Zlength x = 66 -> bytes_ok x -> 8 <= Znth 0 x <= 11 ->
  0 <= code_of x < 2 ^ 522.
Proof.
  intros x Hl Hb Hh. pose proof (int_tail65_range x Hl Hb). unfold code_of. lia.
Qed.

(** Its low 521 bits and the bit above them, as point_from_bytes computes them. *)
Lemma code_of_mod : forall x, Zlength x = 66 -> bytes_ok x -> 8 <= Znth 0 x <= 11 ->
  code_of x mod 2 ^ 521 = 2 ^ 520 * (Znth 0 x mod 2) + int (sublist 1 66 x).
Proof.
  intros x Hl Hb Hh. pose proof (int_tail65_range x Hl Hb). unfold code_of.
  symmetry. apply Z.mod_unique with ((Znth 0 x - 8) / 2).
  - left. pose proof (Z.mod_pos_bound (Znth 0 x) 2 ltac:(lia)). lia.
  - assert (Znth 0 x - 8 = 2 * ((Znth 0 x - 8) / 2) + Znth 0 x mod 2)
      by (Z.to_euclidean_division_equations; lia).
    lia.
Qed.

Lemma code_of_div : forall x, Zlength x = 66 -> bytes_ok x -> 8 <= Znth 0 x <= 11 ->
  code_of x / 2 ^ 521 = (Znth 0 x / 2) mod 2.
Proof.
  intros x Hl Hb Hh. pose proof (int_tail65_range x Hl Hb). unfold code_of.
  symmetry. apply Z.div_unique with (2 ^ 520 * (Znth 0 x mod 2) + int (sublist 1 66 x)).
  - left. pose proof (Z.mod_pos_bound (Znth 0 x) 2 ltac:(lia)). lia.
  - assert (Znth 0 x - 8 = 2 * ((Znth 0 x / 2) mod 2) + Znth 0 x mod 2)
      by (Z.to_euclidean_division_equations; lia).
    lia.
Qed.

(** The pseudocode of point_from_bytes with its bit operations as arithmetic, for an array
    of 66 bytes or more: the check of the header byte h, and then [point_xo] for
    "u = int(bytes(1, h & 1) || x[1:66])", which is 2^520 (h mod 2) + int(x[1:66]), and for
    the parity "(h >> 1) & 1", which is floor(h / 2) mod 2. *)
Lemma point_from_bytes_eq : forall x, 66 <= Zlength x ->
  point_from_bytes x =
  if (Znth 0 x <? 8) || (11 <? Znth 0 x) then None
  else point_xo (2 ^ 520 * (Znth 0 x mod 2) + int (sublist 1 66 x)) ((Znth 0 x / 2) mod 2).
Proof.
  intros x Hl. unfold point_from_bytes, point_xo. cbv zeta. rewrite int_header by lia.
  pose proof (Z.mod_pos_bound (Znth 0 x) 2 ltac:(lia)) as Hm.
  rewrite !land1_mod2, (shiftr_pow2_div _ 1) by lia. change (2 ^ 1) with 2.
  rewrite int_byte_tail65 by lia. reflexivity.
Qed.

(** point_from_bytes is [point_of] for the code of the array, if the header byte is that of
    a point. *)
Lemma point_from_bytes_point_of : forall x, Zlength x = 66 -> bytes_ok x ->
  point_from_bytes x
  = if (Znth 0 x <? 8) || (11 <? Znth 0 x) then None else point_of (code_of x).
Proof.
  intros x Hl Hb. rewrite point_from_bytes_eq by lia.
  destruct (Z.ltb_spec (Znth 0 x) 8) as [|H8]; [reflexivity|].
  destruct (Z.ltb_spec 11 (Znth 0 x)) as [|H11]; [reflexivity|]. cbn [orb].
  unfold point_of. pose proof (code_of_range x Hl Hb ltac:(lia)) as Hr.
  rewrite (proj2 (Z.leb_gt (2 ^ 522) (code_of x))) by lia.
  rewrite (code_of_mod x Hl Hb) by lia. rewrite (code_of_div x Hl Hb) by lia.
  reflexivity.
Qed.

(** The code of point_to_bytes(P) is the code of P. *)
Lemma code_of_point_to_bytes : forall P, code_of (point_to_bytes P) = int (bytes_pt P).
Proof.
  intro P. unfold code_of. rewrite point_to_bytes_bytes_pt. rewrite Znth_0_cons.
  rewrite sublist_1_cons.
  rewrite (sublist_same 0 65) by (try rewrite Zlength_sublist; rewrite ?Zlength_bytes_pt; lia).
  destruct (int66_parts (bytes_pt P) (Zlength_bytes_pt P) (bytes_pt_range P)) as (E & _).
  rewrite E. lia.
Qed.

(** An array of 66 bytes with the header byte of a point is point_to_bytes(P) exactly if its code
    is the code of P. *)
Lemma point_to_bytes_code_of : forall x P, Zlength x = 66 -> bytes_ok x -> 8 <= Znth 0 x <= 11 ->
  int (bytes_pt P) = code_of x -> point_to_bytes P = x.
Proof.
  intros x P Hl Hb Hh E. rewrite point_to_bytes_bytes_pt.
  destruct (int66_parts (bytes_pt P) (Zlength_bytes_pt P) (bytes_pt_range P)) as (E1 & H0 & H1).
  pose proof (int_tail65_range x Hl Hb) as Ht.
  rewrite E1 in E. unfold code_of in E.
  assert (E0 : Znth 0 (bytes_pt P) = Znth 0 x - 8) by nia.
  assert (Et : int (sublist 1 66 (bytes_pt P)) = int (sublist 1 66 x)) by nia.
  rewrite E0. replace (8 + (Znth 0 x - 8)) with (Znth 0 x) by lia.
  transitivity (Znth 0 x :: sublist 1 66 x); [|symmetry; apply bytes66_split; exact Hl]. f_equal.
  apply int_inj; [rewrite !Zlength_sublist; rewrite ?Zlength_bytes_pt; lia
                 | apply Forall_sublist, bytes_pt_range | apply Forall_sublist, Hb | exact Et].
Qed.

(** "The function point_from_bytes(x) [...] returns the point P for which point_to_bytes(P) = x, or
    fails if no such point exists": for the encoding of a point it returns that point, what it
    returns has the encoding x, and if it fails then no point has the encoding x. *)
Lemma point_from_bytes_point_to_bytes_ex : forall P, on_curve P -> is_infinite P = false ->
  exists P', point_from_bytes (point_to_bytes P) = Some P' /\ pt_eq P' P.
Proof.
  intros P HP HI. pose proof (point_to_bytes_first_range P) as Hh.
  rewrite (point_from_bytes_point_of _ (Zlength_point_to_bytes P) (point_to_bytes_range P)).
  rewrite (proj2 (Z.ltb_ge _ _)), (proj2 (Z.ltb_ge _ _)) by lia. cbn [orb].
  rewrite code_of_point_to_bytes. apply point_of_int_bytes_pt; assumption.
Qed.

Lemma point_from_bytes_some_enc : forall x P,
  Zlength x = 66 -> bytes_ok x -> point_from_bytes x = Some P ->
  on_curve P /\ is_infinite P = false /\ point_to_bytes P = x.
Proof.
  intros x P Hl Hb H. rewrite (point_from_bytes_point_of x Hl Hb) in H.
  destruct (Z.ltb_spec (Znth 0 x) 8) as [|H8]; [discriminate|].
  destruct (Z.ltb_spec 11 (Znth 0 x)) as [|H11]; [discriminate|]. cbn [orb] in H.
  pose proof (code_of_range x Hl Hb ltac:(lia)) as Hr.
  destruct (point_of_some_enc (code_of x) P (proj1 Hr) H) as (HP & HI & E).
  split; [exact HP | split; [exact HI|]].
  apply point_to_bytes_code_of; [exact Hl | exact Hb | lia | exact E].
Qed.

Lemma point_from_bytes_none_enc : forall x P,
  Zlength x = 66 -> bytes_ok x -> point_from_bytes x = None ->
  on_curve P -> is_infinite P = false -> point_to_bytes P <> x.
Proof.
  intros x P Hl Hb H HP HI E.
  destruct (point_from_bytes_point_to_bytes_ex P HP HI) as (P' & H' & _).
  rewrite E in H'. congruence.
Qed.

(** What a result of point_from_bytes is, for any list: a point of the curve other than infinity.
    This does not need that the list is 66 bytes. *)
Lemma point_from_bytes_on_curve : forall x P, point_from_bytes x = Some P ->
  on_curve P /\ is_infinite P = false.
Proof.
  intros x P H. unfold point_from_bytes in H. cbv zeta in H.
  destruct (_ || _); [discriminate|].
  set (u := int (bytes 1 _ ++ sublist 1 66 x)) in *.
  set (par := Z.land (Z.shiftr _ 1) 1) in *.
  rewrite land1_mod2 in H.
  assert (H' : point_xo u par = Some P) by exact H. clear H.
  unfold point_xo in H'. cbv zeta in H'. rewrite pow_sqrt_exp, fsqrt_mod in H'.
  destruct (p521 <=? u); [discriminate|].
  set (c := u ^ 3 - 3 * u + b521) in *. set (y := fsqrt c) in *.
  destruct (Z.eqb_spec (c mod p521) (y ^ 2 mod p521)) as [Hc|]; [|discriminate].
  cbn [negb] in H'. apply Some_inj in H'. subst P. split; [|reflexivity].
  assert (Hc' : feq (y ^ 2) c) by (unfold feq; symmetry; exact Hc).
  cbn [on_curve]. destruct (_ =? _); [exact Hc'|].
  etransitivity; [apply feq_sqr_p_sub | exact Hc'].
Qed.

(** Every point has exactly one encoding: points with the same encoding are equal. *)
Lemma point_to_bytes_inj : forall P Q, on_curve P -> on_curve Q ->
  is_infinite P = false -> is_infinite Q = false ->
  point_to_bytes P = point_to_bytes Q -> pt_eq P Q.
Proof.
  intros P Q HP HQ IP IQ E. apply int_bytes_pt_inj; try assumption.
  rewrite <- !code_of_point_to_bytes, E. reflexivity.
Qed.

(** The X coordinate and the parity of the Y coordinate that an array of 66 bytes encodes,
    as point_from_bytes reads them: "u = int(bytes(1, h & 1) || x[1:66])", which is
    2^520 (h mod 2) + int(x[1:66]), and "(h >> 1) & 1", which is floor(h / 2) mod 2. *)
Definition enc_x (x : list Z) : Z := 2 ^ 520 * (Znth 0 x mod 2) + int (sublist 1 66 x).
Definition enc_par (x : list Z) : Z := (Znth 0 x / 2) mod 2.

Lemma enc_x_range : forall x, Zlength x = 66 -> bytes_ok x -> 0 <= enc_x x < 2 ^ 521.
Proof.
  intros x Hl Hb. pose proof (int_tail65_range x Hl Hb).
  pose proof (Z.mod_pos_bound (Znth 0 x) 2 ltac:(lia)). unfold enc_x. lia.
Qed.

Lemma enc_par_range : forall x, 0 <= enc_par x < 2.
Proof. intro x. unfold enc_par. apply Z.mod_pos_bound. lia. Qed.

(** They are those of a result of point_from_bytes. *)
Lemma point_from_bytes_x : forall x P,
  Zlength x = 66 -> bytes_ok x -> point_from_bytes x = Some P ->
  x_of P = enc_x x.
Proof.
  intros x P Hl Hb H. rewrite (point_from_bytes_point_of x Hl Hb) in H.
  destruct (Z.ltb_spec (Znth 0 x) 8) as [|H8]; [discriminate|].
  destruct (Z.ltb_spec 11 (Znth 0 x)) as [|H11]; [discriminate|]. cbn [orb] in H.
  rewrite (point_of_x _ P H). apply code_of_mod; [exact Hl | exact Hb | lia].
Qed.

Lemma point_from_bytes_y_parity : forall x P,
  Zlength x = 66 -> bytes_ok x -> point_from_bytes x = Some P ->
  y_of P mod 2 = enc_par x.
Proof.
  intros x P Hl Hb H. rewrite (point_from_bytes_point_of x Hl Hb) in H.
  destruct (Z.ltb_spec (Znth 0 x) 8) as [|H8]; [discriminate|].
  destruct (Z.ltb_spec 11 (Znth 0 x)) as [|H11]; [discriminate|]. cbn [orb] in H.
  pose proof (code_of_range x Hl Hb ltac:(lia)) as Hr.
  rewrite (point_of_y_parity (code_of x) P (proj1 Hr) H).
  apply code_of_div; [exact Hl | exact Hb | lia].
Qed.

(** point_from_bytes succeeds for an array with the header byte of a point whose X coordinate is
    that of a point of the curve. *)
Lemma point_from_bytes_is_some : forall x y, Zlength x = 66 -> bytes_ok x -> 8 <= Znth 0 x <= 11 ->
  enc_x x < p521 -> on_curve (Aff (enc_x x) y) -> exists P, point_from_bytes x = Some P.
Proof.
  intros x y Hl Hb Hh Hu Hy. rewrite (point_from_bytes_point_of x Hl Hb).
  rewrite (proj2 (Z.ltb_ge _ _)), (proj2 (Z.ltb_ge _ _)) by lia. cbn [orb].
  pose proof (code_of_range x Hl Hb Hh) as Hr.
  apply (point_of_is_some (code_of x) y); [lia | |]; rewrite (code_of_mod x Hl Hb Hh); assumption.
Qed.

(** point_from_bytes fails exactly in the cases of the pseudocode: for a header byte that is not
    the one of a point, for an X coordinate that is not below p, and if the cubic of the X
    coordinate is not a square. *)
Lemma point_from_bytes_none_iff : forall x, Zlength x = 66 -> bytes_ok x ->
  (point_from_bytes x = None <->
   Znth 0 x < 8 \/ 11 < Znth 0 x \/ p521 <= enc_x x \/
   feqb (fsqrt (enc_x x ^ 3 - 3 * enc_x x + b521) ^ 2) (enc_x x ^ 3 - 3 * enc_x x + b521)
   = false).
Proof.
  intros x Hl Hb. rewrite (point_from_bytes_point_of x Hl Hb).
  destruct (Z.ltb_spec (Znth 0 x) 8) as [H8|H8]; [cbn [orb]; split; auto|].
  destruct (Z.ltb_spec 11 (Znth 0 x)) as [H11|H11]; [cbn [orb]; split; auto|]. cbn [orb].
  pose proof (code_of_range x Hl Hb ltac:(lia)) as Hr.
  rewrite point_of_none_iff. rewrite (code_of_mod x Hl Hb) by lia. fold (enc_x x).
  split; [intros [H | [H | H]]; [lia | auto | auto] | intros [H | [H | [H | H]]]; [lia | lia | auto | auto]].
Qed.

(** point_from_bytes for a point that is given by its coordinates: if the header byte is the one
    of a point, the X coordinate x is below p, the cubic of x is a square, and y is a square
    root of it with the parity that the header byte gives, then point_from_bytes returns the point
    (x, y). (secp521r1_ge_set_xo_var gives such a y; a root y of a point of the curve is
    never 0.) *)
Lemma point_from_bytes_xo : forall x y, Zlength x = 66 -> bytes_ok x -> 8 <= Znth 0 x <= 11 ->
  enc_x x < p521 ->
  feqb (fsqrt (enc_x x ^ 3 - 3 * enc_x x + b521) ^ 2) (enc_x x ^ 3 - 3 * enc_x x + b521)
  = true ->
  feq (y ^ 2) (fsqrt (enc_x x ^ 3 - 3 * enc_x x + b521) ^ 2) ->
  (~ feq y 0 -> (y mod p521) mod 2 = enc_par x) ->
  exists P, point_from_bytes x = Some P /\ pt_eq P (Aff (enc_x x) y).
Proof.
  intros x y Hl Hb Hh Hu Hc Hy Hpar. rewrite (point_from_bytes_point_of x Hl Hb).
  rewrite (proj2 (Z.ltb_ge _ _)), (proj2 (Z.ltb_ge _ _)) by lia. cbn [orb].
  pose proof (code_of_range x Hl Hb Hh) as Hr.
  pose proof (code_of_mod x Hl Hb Hh) as Em. fold (enc_x x) in Em.
  pose proof (code_of_div x Hl Hb Hh) as Ed. fold (enc_par x) in Ed.
  rewrite <- Em. apply point_of_xo; rewrite ?Em, ?Ed; assumption.
Qed.
