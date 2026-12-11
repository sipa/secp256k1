(** Convex hulls of finite sets of points of the rational plane, as far as the proof of
    [hdivsteps_converge] needs them (see cv_check.v and cv_converge.v).

    Membership in the hull is an inductive predicate (a vertex, or a convex combination of two
    points of the hull); nothing is said about the order of the vertices or about convexity of a
    polygon. The only test is the "triangle witness": a point p is in the triangle (q0, q1, q2)
    when the three cross products a = (q1 - p) x (q2 - p), b = (q2 - p) x (q0 - p),
    c = (q0 - p) x (q1 - p) are >= 0 and a + b + c > 0; then (a + b + c) p = a q0 + b q1 + c q2. *)
From Stdlib Require Import ZArith QArith Qpower Qfield List Lia Lqa Bool.
Import ListNotations.
Local Open Scope Q_scope.

(** * The hull *)

Inductive in_hull (V : list (Q * Q)) : Q -> Q -> Prop :=
| ih_v : forall x y x' y', In (x, y) V -> x' == x -> y' == y -> in_hull V x' y'
| ih_c : forall t x1 y1 x2 y2 x y,
    in_hull V x1 y1 -> in_hull V x2 y2 -> 0 <= t -> t <= 1 ->
    x == t * x1 + (1 - t) * x2 -> y == t * y1 + (1 - t) * y2 -> in_hull V x y.

Lemma in_hull_eq V x y x' y' :
  in_hull V x y -> x' == x -> y' == y -> in_hull V x' y'.
Proof.
  intros H Hx Hy. destruct H as [x y x0 y0 HI Hx0 Hy0 | t x1 y1 x2 y2 x y H1 H2 Ht0 Ht1 Hx0 Hy0].
  - apply ih_v with (x := x) (y := y); [exact HI | rewrite Hx; exact Hx0 | rewrite Hy; exact Hy0].
  - apply ih_c with (t := t) (x1 := x1) (y1 := y1) (x2 := x2) (y2 := y2); auto.
    + rewrite Hx; exact Hx0.
    + rewrite Hy; exact Hy0.
Qed.

Lemma Qdiv_eq s x n : 0 < s -> s * x == n -> x == n / s.
Proof. intros Hs H. rewrite <- H. field. lra. Qed.

(** A point with a triangle witness is in the hull. *)
Lemma in_hull_tri V x0 y0 x1 y1 x2 y2 a b c x y :
  In (x0, y0) V -> In (x1, y1) V -> In (x2, y2) V ->
  0 <= a -> 0 <= b -> 0 <= c -> 0 < a + b + c ->
  (a + b + c) * x == a * x0 + b * x1 + c * x2 ->
  (a + b + c) * y == a * y0 + b * y1 + c * y2 ->
  in_hull V x y.
Proof.
  intros I0 I1 I2 Ha Hb Hc Hs Hx Hy.
  apply Qdiv_eq in Hx; [|exact Hs]. apply Qdiv_eq in Hy; [|exact Hs].
  destruct (Qlt_le_dec 0 (a + b)) as [Hab | Hab].
  - apply ih_c with (t := (a + b) / (a + b + c))
      (x1 := (a * x0 + b * x1) / (a + b)) (y1 := (a * y0 + b * y1) / (a + b))
      (x2 := x2) (y2 := y2).
    + apply ih_c with (t := a / (a + b)) (x1 := x0) (y1 := y0) (x2 := x1) (y2 := y1).
      * apply ih_v with (x := x0) (y := y0); [exact I0 | reflexivity | reflexivity].
      * apply ih_v with (x := x1) (y := y1); [exact I1 | reflexivity | reflexivity].
      * apply Qle_shift_div_l; lra.
      * apply Qle_shift_div_r; lra.
      * field. lra.
      * field. lra.
    + apply ih_v with (x := x2) (y := y2); [exact I2 | reflexivity | reflexivity].
    + apply Qle_shift_div_l; lra.
    + apply Qle_shift_div_r; lra.
    + rewrite Hx. field. split; lra.
    + rewrite Hy. field. split; lra.
  - assert (Ea : a == 0) by lra. assert (Eb : b == 0) by lra.
    eapply ih_v; [exact I2 | |].
    + rewrite Hx, Ea, Eb. field. lra.
    + rewrite Hy, Ea, Eb. field. lra.
Qed.

(** The hull is convex along the axes: this is what rounding a point outwards to a grid needs. *)
Lemma in_hull_between_y V x y ylo yhi :
  in_hull V x ylo -> in_hull V x yhi -> ylo <= y -> y <= yhi -> in_hull V x y.
Proof.
  intros Hlo Hhi H1 H2. destruct (Qlt_le_dec ylo yhi) as [Hlt | Hge].
  - apply ih_c with (t := (yhi - y) / (yhi - ylo)) (x1 := x) (y1 := ylo) (x2 := x) (y2 := yhi);
      auto.
    + apply Qle_shift_div_l; lra.
    + apply Qle_shift_div_r; lra.
    + ring.
    + field. lra.
  - eapply in_hull_eq; [exact Hlo | reflexivity | lra].
Qed.

Lemma in_hull_between_x V x y xlo xhi :
  in_hull V xlo y -> in_hull V xhi y -> xlo <= x -> x <= xhi -> in_hull V x y.
Proof.
  intros Hlo Hhi H1 H2. destruct (Qlt_le_dec xlo xhi) as [Hlt | Hge].
  - apply ih_c with (t := (xhi - x) / (xhi - xlo)) (x1 := xlo) (y1 := y) (x2 := xhi) (y2 := y);
      auto.
    + apply Qle_shift_div_l; lra.
    + apply Qle_shift_div_r; lra.
    + field. lra.
    + ring.
  - eapply in_hull_eq; [exact Hlo | lra | reflexivity].
Qed.

Lemma in_hull_box V x y xlo xhi ylo yhi :
  in_hull V xlo ylo -> in_hull V xlo yhi -> in_hull V xhi ylo -> in_hull V xhi yhi ->
  xlo <= x -> x <= xhi -> ylo <= y -> y <= yhi -> in_hull V x y.
Proof.
  intros A B C D X1 X2 Y1 Y2. apply in_hull_between_x with (xlo := xlo) (xhi := xhi); auto.
  - apply in_hull_between_y with (ylo := ylo) (yhi := yhi); assumption.
  - apply in_hull_between_y with (ylo := ylo) (yhi := yhi); assumption.
Qed.

(** The image of the hull under a linear map is in every hull that contains the images of the
    vertices. *)
Lemma in_hull_lin V V' a b c d :
  (forall x y, In (x, y) V -> in_hull V' (a * x + b * y) (c * x + d * y)) ->
  forall x y, in_hull V x y -> in_hull V' (a * x + b * y) (c * x + d * y).
Proof.
  intros HV x y H. induction H as [x y x' y' HI Hx Hy | t x1 y1 x2 y2 x y _ IH1 _ IH2 Ht0 Ht1 Hx Hy].
  - eapply in_hull_eq; [apply HV; exact HI | rewrite Hx, Hy; reflexivity ..].
  - eapply ih_c with (t := t); [exact IH1 | exact IH2 | exact Ht0 | exact Ht1 | |].
    + rewrite Hx, Hy. ring.
    + rewrite Hx, Hy. ring.
Qed.

(** A bound on the second coordinate of all vertices holds on the hull. *)
Lemma in_hull_bound_y V B :
  (forall x y, In (x, y) V -> - B <= y /\ y <= B) ->
  forall x y, in_hull V x y -> - B <= y /\ y <= B.
Proof.
  intros HV x y H. induction H as [x y x' y' HI Hx Hy | t x1 y1 x2 y2 x y _ IH1 _ IH2 Ht0 Ht1 Hx Hy].
  - rewrite Hy. eauto.
  - destruct IH1 as [A1 A2], IH2 as [B1 B2].
    assert (0 <= t * (B - y1)) by (apply Qmult_le_0_compat; lra).
    assert (0 <= t * (y1 + B)) by (apply Qmult_le_0_compat; lra).
    assert (0 <= (1 - t) * (B - y2)) by (apply Qmult_le_0_compat; lra).
    assert (0 <= (1 - t) * (y2 + B)) by (apply Qmult_le_0_compat; lra).
    rewrite Hy. split; lra.
Qed.

(** * Powers of two with integer exponents *)

Definition q2 (e : Z) : Q := 2 ^ e.

Lemma q2_pos e : 0 < q2 e.
Proof. apply Qpower_0_lt. reflexivity. Qed.

Lemma q2_add a b : q2 (a + b) == q2 a * q2 b.
Proof. apply Qpower_plus. discriminate. Qed.

Lemma q2_0 : q2 0 == 1.
Proof. reflexivity. Qed.

Lemma q2_opp a : q2 (- a) * q2 a == 1.
Proof. rewrite <- q2_add. replace (- a + a)%Z with 0%Z by lia. reflexivity. Qed.

Lemma q2_m1 : q2 (-1) == 1 # 2.
Proof. reflexivity. Qed.

Lemma q2_Z n : (0 <= n)%Z -> q2 n == inject_Z (2 ^ n).
Proof. intros. unfold q2. rewrite Zpower_Qpower by assumption. reflexivity. Qed.

(** Integer bounds after a scaling by a power of two. *)
Lemma q2_shift_le_l (A B D : Z) :
  (0 <= D)%Z -> (A * 2 ^ D <= B)%Z -> inject_Z A <= inject_Z B * q2 (- D).
Proof.
  intros HD H. rewrite Zle_Qle, inject_Z_mult, <- q2_Z in H by assumption.
  pose proof (q2_pos (- D)) as P. pose proof (q2_opp D) as E.
  assert (L : inject_Z A * q2 D * q2 (- D) <= inject_Z B * q2 (- D))
    by (apply Qmult_le_compat_r; lra).
  assert (E' : inject_Z A * q2 D * q2 (- D) == inject_Z A)
    by (rewrite <- Qmult_assoc, (Qmult_comm (q2 D)), E; ring).
  lra.
Qed.

Lemma q2_shift_le_r (A B D : Z) :
  (0 <= D)%Z -> (B <= A * 2 ^ D)%Z -> inject_Z B * q2 (- D) <= inject_Z A.
Proof.
  intros HD H. rewrite Zle_Qle, inject_Z_mult, <- q2_Z in H by assumption.
  pose proof (q2_pos (- D)) as P. pose proof (q2_opp D) as E.
  assert (L : inject_Z B * q2 (- D) <= inject_Z A * q2 D * q2 (- D))
    by (apply Qmult_le_compat_r; lra).
  assert (E' : inject_Z A * q2 D * q2 (- D) == inject_Z A)
    by (rewrite <- Qmult_assoc, (Qmult_comm (q2 D)), E; ring).
  lra.
Qed.

(** * The triangle test on integer points *)

Definition ipt := (Z * Z)%type.

Definition injp (p : ipt) : Q * Q := (inject_Z (fst p), inject_Z (snd p)).

Local Open Scope Z_scope.

(** (a - o) x (b - o) *)
Definition cross (o a b : ipt) : Z :=
  (fst a - fst o) * (snd b - snd o) - (snd a - snd o) * (fst b - fst o).

Definition tri_test (q0 q1 q2 p : ipt) : bool :=
  let a := cross p q1 q2 in
  if 0 <=? a then
    let b := cross p q2 q0 in
    if 0 <=? b then
      let c := cross p q0 q1 in
      if 0 <=? c then 0 <? a + b + c else false
    else false
  else false.

Lemma tri_test_sound (V : list ipt) q0 q1 q2 p :
  In q0 V -> In q1 V -> In q2 V -> tri_test q0 q1 q2 p = true ->
  in_hull (map injp V) (inject_Z (fst p)) (inject_Z (snd p)).
Proof.
  intros I0 I1 I2 H. unfold tri_test in H. cbv zeta in H.
  destruct q0 as [x0 y0], q1 as [x1 y1], q2 as [x2 y2], p as [x y].
  set (a := cross (x, y) (x1, y1) (x2, y2)) in *.
  set (b := cross (x, y) (x2, y2) (x0, y0)) in *.
  set (c := cross (x, y) (x0, y0) (x1, y1)) in *.
  destruct (0 <=? a) eqn:Ha; [|discriminate].
  destruct (0 <=? b) eqn:Hb; [|discriminate].
  destruct (0 <=? c) eqn:Hc; [|discriminate].
  apply Z.leb_le in Ha, Hb, Hc. apply Z.ltb_lt in H. rename H into Hs.
  assert (Ex : (a + b + c) * x = a * x0 + b * x1 + c * x2)
    by (unfold a, b, c, cross; cbn [fst snd]; ring).
  assert (Ey : (a + b + c) * y = a * y0 + b * y1 + c * y2)
    by (unfold a, b, c, cross; cbn [fst snd]; ring).
  clearbody a b c. cbn [fst snd].
  apply in_hull_tri with (x0 := inject_Z x0) (y0 := inject_Z y0) (x1 := inject_Z x1)
    (y1 := inject_Z y1) (x2 := inject_Z x2) (y2 := inject_Z y2)
    (a := inject_Z a) (b := inject_Z b) (c := inject_Z c).
  - change (inject_Z x0, inject_Z y0) with (injp (x0, y0)). apply in_map; assumption.
  - change (inject_Z x1, inject_Z y1) with (injp (x1, y1)). apply in_map; assumption.
  - change (inject_Z x2, inject_Z y2) with (injp (x2, y2)). apply in_map; assumption.
  - change 0%Q with (inject_Z 0). rewrite <- Zle_Qle. assumption.
  - change 0%Q with (inject_Z 0). rewrite <- Zle_Qle. assumption.
  - change 0%Q with (inject_Z 0). rewrite <- Zle_Qle. assumption.
  - rewrite <- !inject_Z_plus. change 0%Q with (inject_Z 0). rewrite <- Zlt_Qlt. assumption.
  - rewrite <- !inject_Z_plus, <- !inject_Z_mult, <- !inject_Z_plus. rewrite Ex. reflexivity.
  - rewrite <- !inject_Z_plus, <- !inject_Z_mult, <- !inject_Z_plus. rewrite Ey. reflexivity.
Qed.

(** [forallb] that stops at the first failure when it is evaluated by value. *)
Fixpoint forallb' {A : Type} (f : A -> bool) (l : list A) : bool :=
  match l with
  | [] => true
  | a :: l' => if f a then forallb' f l' else false
  end.

Lemma forallb'_forall {A : Type} (f : A -> bool) (l : list A) :
  forallb' f l = true -> forall x, In x l -> f x = true.
Proof.
  induction l as [|a l IH]; cbn [forallb']; intros H x Hx.
  - destruct Hx.
  - destruct (f a) eqn:Fa; [|discriminate]. destruct Hx as [<- | Hx]; [exact Fa | auto].
Qed.
