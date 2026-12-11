(** The base point G of secp521r1 has order n: n G is infinity ([G521_order]).

    Rocq computes (n - 1) G in Jacobian coordinates, with the digits 0, 1, -1 of the
    non-adjacent form of n - 1 (a doubling for each digit, and then a sum with G or - G),
    and finds that the result has the x of G and another y. The formulas are those of
    [jac_double_correct] and [jac_add_ge_correct]; the numbers are those of [Z], so nothing
    but computation is needed. *)
From Stdlib Require Import ZArith Lia Bool Ring Field Setoid Morphisms.
Require Import fv521.Fe fv521.fe_field fv521.curve fv521.cg_group fv521.curve_order2.
Require Import fv521.ga_lemmas fv521.Sc fv521.Ecm.
Local Open Scope Z_scope.

Module G521_calc.

(** ** Arithmetic modulo p = 2^521 - 1 without a division *)

(** The sum of the low 521 bits and the rest. *)
Definition fold521 (x : Z) : Z := Z.land x p521 + Z.shiftr x 521.

Lemma fold521_feq : forall x, feq (fold521 x) x.
Proof.
  intro x. unfold fold521. change p521 with (Z.ones 521).
  rewrite Z.land_ones, Z.shiftr_div_pow2 by lia.
  apply (feq_intro _ _ (- (x / 2 ^ 521))). unfold p521.
  pose proof (Z.div_mod x (2 ^ 521)). lia.
Qed.

(** A number of about 521 bits that is congruent to [x], for [x] of up to 1563 bits. *)
Definition red (x : Z) : Z := fold521 (fold521 x).

Lemma red_feq : forall x, feq (red x) x.
Proof. intro x. unfold red. rewrite !fold521_feq. reflexivity. Qed.

#[local] Instance red_Proper : Proper (feq ==> feq) red.
Proof. intros x y H. rewrite !red_feq. exact H. Qed.

Ltac unred := repeat match goal with |- context [red ?x] => rewrite (red_feq x) end.

(** [x] is 0 modulo p. *)
Definition fzero (x : Z) : bool := feqb (red x) 0.

Lemma fzero_true : forall x, fzero x = true -> feq x 0.
Proof. intros x H. apply feqb_true in H. rewrite red_feq in H. exact H. Qed.

Lemma fzero_false : forall x, fzero x = false -> ~ feq x 0.
Proof. intros x H. apply feqb_false in H. rewrite red_feq in H. exact H. Qed.

(** x / 2 modulo p. *)
Definition half (x : Z) : Z := Z.div2 (if Z.odd x then x + p521 else x).

Lemma half_feq : forall x, feq (2 * half x) x.
Proof.
  intro x. unfold half. destruct (Z.odd x) eqn:E.
  - apply (feq_intro _ _ 1). pose proof (Z.div2_odd (x + p521)) as H.
    rewrite Z.odd_add, E in H. change (Z.odd p521) with true in H.
    cbn [xorb Z.b2z] in H. lia.
  - apply feq_of_eq. pose proof (Z.div2_odd x) as H. rewrite E in H.
    cbn [Z.b2z] in H. lia.
Qed.

Lemma half_intro : forall x y, feq x (2 * y) -> feq (half x) y.
Proof.
  intros x y H. transitivity (2 ^ 520 * (2 * half x)); [ring|]. rewrite half_feq, H. ring.
Qed.

(** ** Points in Jacobian coordinates *)

Definition jac : Set := (Z * Z * Z)%type.

(** [J] has the Jacobian coordinates of the point [P], which is not infinity. *)
Definition jac_is (P : point) (J : jac) : Prop :=
  let '(X, Y, Zc) := J in gej_pt P X Y Zc false.

#[local] Instance jac_is_Proper : Proper (pt_eq ==> eq ==> iff) jac_is.
Proof.
  assert (H : forall P Q J, pt_eq P Q -> jac_is P J -> jac_is Q J).
  { intros [|px py] [|qx qy] [[X Y] Zc]; cbn [pt_eq jac_is gej_pt]; try tauto.
    intros [Hx Hy] (Hi & Hz & HX & HY). rewrite <- Hx, <- Hy. auto. }
  intros P Q HPQ J J' <-. split; apply H; [exact HPQ | symmetry; exact HPQ].
Qed.

(** The double, with L = 3/2 (X^2 - Z^4), and Y Z as the half of (Y + Z)^2 - Y^2 - Z^2. *)
Definition jdbl (J : jac) : jac :=
  let '(X, Y, Zc) := J in
  let Y2 := red (Z.square Y) in
  let T := red (X * Y2) in
  let Z2 := red (Z.square Zc) in
  let L := half (red (3 * ((X - Z2) * (X + Z2)))) in
  let X3 := red (Z.square L - 2 * T) in
  (X3, red (- (L * (X3 - T) + Z.square Y2)), half (red (Z.square (Y + Zc) - Y2 - Z2))).

Lemma jdbl_sound : forall P J, on_curve P -> jac_is P J -> jac_is (pt_double P) (jdbl J).
Proof.
  intros P [[X Y] Zc] HP H. unfold jac_is, jdbl in *. cbv beta iota zeta.
  set (L := half (red (3 * _))).
  assert (HL : feq (2 * L) (3 * (X ^ 2 - Zc ^ 4))).
  { unfold L. rewrite half_feq. rewrite !Z.square_spec. unred. ring. }
  clearbody L.
  apply (jac_double_correct P X Y Zc false L);
    [exact H | exact (on_curve_odd P HP) | exact HL |..].
  - rewrite !Z.square_spec. unred. ring.
  - set (X3 := red (Z.square L - _)). clearbody X3. rewrite !Z.square_spec. unred. ring.
  - apply half_intro. rewrite !Z.square_spec. unred. ring.
Qed.

(** The sum with the point (x2, y2), for a point with another x coordinate. *)
Definition jadd (x2 y2 : Z) (J : jac) : option jac :=
  let '(X1, Y1, Z1) := J in
  let Z2 := red (Z.square Z1) in
  let h := red (x2 * Z2 - X1) in
  if fzero h then None
  else
    let i := red (Y1 - y2 * red (Z2 * Z1)) in
    let h2 := red (Z.square h) in
    let h3 := red (h2 * h) in
    let T := red (X1 * h2) in
    let X3 := red (Z.square i - h3 - 2 * T) in
    Some (X3, red (i * (X3 - T) - h3 * Y1), red (Z1 * h)).

Lemma jadd_sound : forall P x2 y2 J, jac_is P J ->
  match jadd x2 y2 J with
  | Some J' => jac_is (pt_add P (Aff x2 y2)) J'
  | None => True
  end.
Proof.
  intros P x2 y2 [[X1 Y1] Z1] HJ. unfold jac_is, jadd in *. cbv beta iota zeta.
  set (h := red (x2 * _ - X1)). set (i := red (Y1 - _)).
  destruct (fzero h) eqn:H0; [exact I|]. apply fzero_false in H0.
  assert (Hh : feq h (x2 * Z1 ^ 2 - X1)).
  { unfold h. rewrite !Z.square_spec. unred. ring. }
  assert (Hi : feq i (Y1 - y2 * Z1 ^ 3)).
  { unfold i. rewrite !Z.square_spec. unred. ring. }
  clearbody h i.
  apply (jac_add_ge_correct P (Aff x2 y2) X1 Y1 Z1 x2 y2 h i);
    [exact HJ | cbn [ge_pt]; repeat split | exact H0 | exact Hh | exact Hi |..].
  - rewrite !Z.square_spec. unred. ring.
  - set (X3 := red (Z.square i - _ - _)). clearbody X3. rewrite !Z.square_spec. unred. ring.
  - apply red_feq.
Qed.

(** ** The multiplication *)

(** The digit of 2^i in the non-adjacent form of [m]. *)
Definition naf_digit (m i : Z) : Z :=
  Z.b2z (Z.testbit (3 * m) (i + 1)) - Z.b2z (Z.testbit m (i + 1)).

(** From k G, for each of the digits d of 2^(i-1), ..., 2^0 of [m]: (2 k + d) G. The result
    is the last multiple and its coordinates. *)
Fixpoint run (i : nat) (m k : Z) (J : jac) : option (Z * jac) :=
  match i with
  | O => Some (k, J)
  | S i' =>
      let d := naf_digit m (Z.of_nat i') in
      let J2 := jdbl J in
      if d =? 0 then run i' m (2 * k) J2
      else if d =? 1 then
        match jadd gx521 gy521 J2 with
        | Some J3 => run i' m (2 * k + 1) J3
        | None => None
        end
      else if d =? -1 then
        match jadd gx521 (- gy521) J2 with
        | Some J3 => run i' m (2 * k - 1) J3
        | None => None
        end
      else None
  end.

Lemma run_sound : forall i m k J k' J', jac_is (pt_mul k G521) J ->
  run i m k J = Some (k', J') -> jac_is (pt_mul k' G521) J'.
Proof.
  induction i as [|i IH]; intros m k J k' J' HJ; cbn [run].
  - intros [= <- <-]. exact HJ.
  - cbv zeta.
    assert (H2 : jac_is (pt_mul (2 * k) G521) (jdbl J)).
    { rewrite pt_mul_double by exact G521_on_curve.
      apply jdbl_sound; [|exact HJ]. apply pt_mul_on_curve. exact G521_on_curve. }
    destruct (naf_digit m (Z.of_nat i) =? 0); [exact (IH _ _ _ _ _ H2)|].
    destruct (naf_digit m (Z.of_nat i) =? 1).
    + pose proof (jadd_sound _ gx521 gy521 _ H2) as H3.
      destruct (jadd gx521 gy521 (jdbl J)) as [J3|]; [|discriminate].
      apply IH. rewrite pt_mul_succ by exact G521_on_curve.
      rewrite pt_add_comm. exact H3.
    + destruct (naf_digit m (Z.of_nat i) =? -1); [|discriminate].
      pose proof (jadd_sound _ gx521 (- gy521) _ H2) as H3.
      destruct (jadd gx521 (- gy521) (jdbl J)) as [J3|]; [|discriminate].
      apply IH. rewrite pt_mul_pred by exact G521_on_curve.
      rewrite pt_add_comm. exact H3.
Qed.

(** The result is (n - 1) G, and this point has the x of G and another y: it is - G. *)
Definition is_neg_G (r : option (Z * jac)) : bool :=
  match r with
  | Some (k, (X, Y, Zc)) =>
      (k =? n521 - 1) && fzero (gx521 * Zc ^ 2 - X) && negb (fzero (Y - gy521 * Zc ^ 3))
  | None => false
  end.

Lemma is_neg_G_sound : forall r, is_neg_G r = true ->
  (forall k J, r = Some (k, J) -> jac_is (pt_mul k G521) J) ->
  pt_eq (pt_mul n521 G521) Inf.
Proof.
  intros [[k [[X Y] Zc]]|]; cbn [is_neg_G]; [|discriminate].
  intros H Hr. specialize (Hr _ _ eq_refl).
  apply andb_prop in H. destruct H as [H HI].
  apply andb_prop in H. destruct H as [Hk HH].
  apply Z.eqb_eq in Hk. apply fzero_true in HH.
  apply negb_true_iff, fzero_false in HI. subst k.
  replace n521 with (n521 - 1 + 1) by lia.
  rewrite pt_mul_succ by exact G521_on_curve. rewrite pt_add_comm.
  rewrite (jac_add_ge_opposite (pt_mul (n521 - 1) G521) G521 X Y Zc gx521 gy521
             (gx521 * Zc ^ 2 - X) (Y - gy521 * Zc ^ 3)); try reflexivity; try assumption.
  cbn [G521 ge_pt]. repeat split.
Qed.

Lemma start_ok : jac_is (pt_mul 1 G521) (gx521, gy521, 1).
Proof.
  rewrite pt_mul_1. apply (ge_pt_gej_pt G521 gx521 gy521 false).
  cbn [G521 ge_pt]. repeat split.
Qed.

(** Rocq computes the multiplication here (8 seconds). *)
Lemma test : is_neg_G (run 521 (n521 - 1) 1 (gx521, gy521, 1)) = true.
Proof. vm_cast_no_check (eq_refl true). Qed.

End G521_calc.

Theorem G521_order : pt_eq (pt_mul n521 G521) Inf.
Proof.
  apply (G521_calc.is_neg_G_sound _ G521_calc.test). intros k J.
  apply G521_calc.run_sound. exact G521_calc.start_ok.
Qed.
