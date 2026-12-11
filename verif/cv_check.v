(** A checker for an over-approximation of the states that [hdivsteps] can reach, and its
    soundness. This is the method of the convex hulls of the analysis of safegcd (see
    cv_converge.v for what is proved with it).

    Parities are ignored: from a state (zeta, f, g), seen as the point (f, g) of the plane with
    the label zeta, a step is one of three linear maps (a "kind" (swapf, sigma)):
      HALF (false,  0): (f, g) -> (f, g / 2)         zeta' = zeta - 1       (g even)
      ADD  (false,  1): (f, g) -> (f, (g + f) / 2)   zeta' = zeta - 1       (g odd, zeta >= 0)
      SWAP (true,  -1): (f, g) -> (g, (g - f) / 2)   zeta' = - zeta - 2     (g odd, zeta < 0)
    A state of the checker is a list of (zeta, polygon); a polygon (ef, eg, V) stands for the
    convex hull of the points (x * 2^ef, y * 2^eg), (x, y) in V. There are two exponents because
    the polygons are rounded outwards to a grid that is as coarse as the size of each coordinate
    allows (f and g can differ by hundreds of bits), so that x and y stay small integers.
    Invariant [Inv]: f is odd, and g = 0 or (f, g) is in the polygon of an entry with the label
    zeta.

    [next] computes the next state. It is not verified (hulls by the monotone chain algorithm).
    [check_step] verifies that the image of every vertex of every polygon, rounded outwards to
    the grid of the polygon of the next state that has to contain it (at most four corners of a
    grid cell), is in that polygon, each corner by a triangle witness ([tri_test]); its
    soundness is [step_sound]. A polygon whose vertices all have |g| < 1 needs no image: an
    integer g with |g| < 1 is 0, and stays 0. The membership in a hull is over the rationals
    (cv_hull.v); the computation is on integers.

    Everything is evaluated by [vm_compute], which calls by value: conditions that should not
    be evaluated are under [if], not under [&&] or [||]. *)
From Stdlib Require Import ZArith QArith Qpower List Lia Lqa Bool FMapPositive Mergesort Orders.
From fv521 Require Import divstep cv_hull.
Import ListNotations.
Local Open Scope Z_scope.

(** * Polygons *)

Definition poly : Type := Z * Z * list ipt.

Definition in_poly (P : poly) (f g : Z) : Prop :=
  let '(ef, eg, V) := P in
  in_hull (map injp V) (inject_Z f * q2 (- ef))%Q (inject_Z g * q2 (- eg))%Q.

Definition kind : Type := bool * Z.
Definition kHALF : kind := (false, 0).
Definition kADD : kind := (false, 1).
Definition kSWAP : kind := (true, -1).

Definition krel (k : kind) (f g f' g' : Z) : Prop :=
  f' = (if fst k then g else f) /\ 2 * g' = g + snd k * f.

(** * Bounds for m * 2^e in units of 2^E *)

(** [al m e E] = (lo, hi) with lo <= m * 2^(e - E) <= hi: the floor and the ceiling, except
    that a shift to the right by more than KB bits of a number below 2^KB is not computed. *)
Definition KB : Z := 64.
Definition PKB : Z := Eval vm_compute in 2 ^ KB.

Definition al (m e E : Z) : Z * Z :=
  if E <=? e then let v := m * 2 ^ (e - E) in (v, v)
  else
    let D := E - e in
    if (KB <? D) && (Z.abs m <? PKB)
    then ((if m <? 0 then -1 else 0), (if 0 <? m then 1 else 0))
    else (Z.shiftr m D, - Z.shiftr (- m) D).

Lemma al_spec m e E lo hi :
  al m e E = (lo, hi) ->
  (inject_Z lo <= inject_Z m * q2 (e - E) /\ inject_Z m * q2 (e - E) <= inject_Z hi)%Q.
Proof.
  unfold al. destruct (E <=? e) eqn:H1.
  - apply Z.leb_le in H1. cbv zeta. intros H; inversion H; subst; clear H.
    rewrite inject_Z_mult, <- q2_Z by lia. split; apply Qle_refl.
  - apply Z.leb_gt in H1. cbv zeta. replace (e - E) with (- (E - e)) by lia.
    set (D := E - e). assert (HD : 0 < D) by (unfold D; lia).
    assert (HP : 0 < 2 ^ D) by (apply Z.pow_pos_nonneg; lia).
    destruct ((KB <? D) && (Z.abs m <? PKB)) eqn:H2.
    + apply andb_prop in H2. destruct H2 as [H2 H3]. apply Z.ltb_lt in H2, H3.
      assert (HK : PKB <= 2 ^ D).
      { change PKB with (2 ^ KB). apply Z.pow_le_mono_r; lia. }
      intros H; inversion H; subst; clear H.
      split; [apply q2_shift_le_l | apply q2_shift_le_r]; try lia.
      * destruct (m <? 0) eqn:Hm; [apply Z.ltb_lt in Hm | apply Z.ltb_ge in Hm]; lia.
      * destruct (0 <? m) eqn:Hm; [apply Z.ltb_lt in Hm | apply Z.ltb_ge in Hm]; lia.
    + intros H; inversion H; subst; clear H. rewrite !Z.shiftr_div_pow2 by lia.
      split; [apply q2_shift_le_l | apply q2_shift_le_r]; try lia.
      * pose proof (Z.mul_div_le m (2 ^ D) HP). lia.
      * pose proof (Z.mul_div_le (- m) (2 ^ D) HP). lia.
Qed.

(** Bounds for m1 * 2^e1 + m2 * 2^e2 in units of 2^E: the bounds of the exact sum when the
    exponents differ by at most KB, and the sums of the bounds otherwise. *)
Definition al2 (m1 e1 m2 e2 E : Z) : Z * Z :=
  if m2 =? 0 then al m1 e1 E
  else if m1 =? 0 then al m2 e2 E
  else
    let e := Z.min e1 e2 in
    if (e1 - e <=? KB) && (e2 - e <=? KB)
    then al (m1 * 2 ^ (e1 - e) + m2 * 2 ^ (e2 - e)) e E
    else
      let '(l1, h1) := al m1 e1 E in
      let '(l2, h2) := al m2 e2 E in
      (l1 + l2, h1 + h2).

Lemma q2_add3 a b c : a + b = c -> (q2 a * q2 b == q2 c)%Q.
Proof. intros <-. symmetry. apply q2_add. Qed.

Lemma al2_spec m1 e1 m2 e2 E lo hi :
  al2 m1 e1 m2 e2 E = (lo, hi) ->
  (inject_Z lo <= inject_Z m1 * q2 (e1 - E) + inject_Z m2 * q2 (e2 - E) /\
   inject_Z m1 * q2 (e1 - E) + inject_Z m2 * q2 (e2 - E) <= inject_Z hi)%Q.
Proof.
  unfold al2. destruct (m2 =? 0) eqn:H2.
  { apply Z.eqb_eq in H2. subst m2. intros H. apply al_spec in H.
    change (inject_Z 0) with 0%Q. lra. }
  destruct (m1 =? 0) eqn:H1.
  { apply Z.eqb_eq in H1. subst m1. intros H. apply al_spec in H.
    change (inject_Z 0) with 0%Q. lra. }
  cbv zeta. set (e := Z.min e1 e2).
  destruct ((e1 - e <=? KB) && (e2 - e <=? KB)) eqn:H3.
  - intros H. apply al_spec in H.
    assert (Heq : (inject_Z (m1 * 2 ^ (e1 - e) + m2 * 2 ^ (e2 - e)) * q2 (e - E) ==
                   inject_Z m1 * q2 (e1 - E) + inject_Z m2 * q2 (e2 - E))%Q).
    { rewrite inject_Z_plus, !inject_Z_mult, <- !q2_Z by (unfold e; lia).
      rewrite <- (q2_add3 (e1 - e) (e - E) (e1 - E)) by lia.
      rewrite <- (q2_add3 (e2 - e) (e - E) (e2 - E)) by lia. ring. }
    rewrite <- Heq. exact H.
  - destruct (al m1 e1 E) as [l1 h1] eqn:A1. destruct (al m2 e2 E) as [l2 h2] eqn:A2.
    apply al_spec in A1. apply al_spec in A2.
    intros H; inversion H; subst; clear H. rewrite !inject_Z_plus. lra.
Qed.

(** Bounds for the image of the vertex (x, y) of a polygon with the exponents (ef, eg), in the
    grid (Ef, Eg). *)
Definition bounds (k : kind) (ef eg Ef Eg x y : Z) : (Z * Z) * (Z * Z) :=
  ((if fst k then al y eg Ef else al x ef Ef),
   al2 y (eg - 1) (snd k * x) (ef - 1) Eg).

(** The map of kind k in grid coordinates: (u, v) -> (ca u + cb v, cc u + cd v). *)
Definition ca (k : kind) (ef Ef : Z) : Q := if fst k then 0%Q else q2 (ef - Ef).
Definition cb (k : kind) (eg Ef : Z) : Q := if fst k then q2 (eg - Ef) else 0%Q.
Definition cc (k : kind) (ef Eg : Z) : Q := (inject_Z (snd k) * q2 (ef - 1 - Eg))%Q.
Definition cd (eg Eg : Z) : Q := q2 (eg - 1 - Eg).

Lemma bounds_spec k ef eg Ef Eg x y xl xh yl yh :
  bounds k ef eg Ef Eg x y = ((xl, xh), (yl, yh)) ->
  (inject_Z xl <= ca k ef Ef * inject_Z x + cb k eg Ef * inject_Z y /\
   ca k ef Ef * inject_Z x + cb k eg Ef * inject_Z y <= inject_Z xh /\
   inject_Z yl <= cc k ef Eg * inject_Z x + cd eg Eg * inject_Z y /\
   cc k ef Eg * inject_Z x + cd eg Eg * inject_Z y <= inject_Z yh)%Q.
Proof.
  unfold bounds, ca, cb, cc, cd. destruct k as [sw sg]. cbn [fst snd].
  intros H. inversion H as [[Hf Hg]]. clear H.
  apply al2_spec in Hg. rewrite inject_Z_mult in Hg.
  destruct sw; apply al_spec in Hf; repeat split; lra.
Qed.

Lemma krel_coords k ef eg Ef Eg f g f' g' :
  krel k f g f' g' ->
  (inject_Z f' * q2 (- Ef) ==
     ca k ef Ef * (inject_Z f * q2 (- ef)) + cb k eg Ef * (inject_Z g * q2 (- eg)) /\
   inject_Z g' * q2 (- Eg) ==
     cc k ef Eg * (inject_Z f * q2 (- ef)) + cd eg Eg * (inject_Z g * q2 (- eg)))%Q.
Proof.
  unfold krel, ca, cb, cc, cd. destruct k as [sw sg]. cbn [fst snd]. intros [Hf Hg].
  split.
  - destruct sw; subst f'.
    + rewrite <- (q2_add3 (eg - Ef) (- eg) (- Ef)) by lia. ring.
    + rewrite <- (q2_add3 (ef - Ef) (- ef) (- Ef)) by lia. ring.
  - assert (Hg' : (inject_Z g' == (inject_Z g + inject_Z sg * inject_Z f) * q2 (-1))%Q).
    { rewrite <- inject_Z_mult, <- inject_Z_plus, <- Hg, inject_Z_mult, q2_m1.
      change (inject_Z 2) with 2%Q. field. }
    rewrite Hg'.
    pose proof (q2_add3 (ef - 1 - Eg) (- ef) (-1 - Eg) ltac:(lia)) as H1.
    pose proof (q2_add3 (eg - 1 - Eg) (- eg) (-1 - Eg) ltac:(lia)) as H2.
    pose proof (q2_add3 (-1) (- Eg) (-1 - Eg) ltac:(lia)) as H3.
    transitivity ((inject_Z g + inject_Z sg * inject_Z f) * (q2 (-1) * q2 (- Eg)))%Q; [ring|].
    rewrite H3.
    transitivity (inject_Z sg * inject_Z f * (q2 (ef - 1 - Eg) * q2 (- ef)) +
                  inject_Z g * (q2 (eg - 1 - Eg) * q2 (- eg)))%Q; [rewrite H1, H2; ring | ring].
Qed.

(** * Membership in the hull of a list of integer points, by a triangle of a fan *)

(** The triangles are those of the fan of the first vertex q0: (q0, qi, qj) for consecutive
    vertices qi, qj. The search for the triangle is not verified (the triangle that it finds is
    tested by [tri_test]): it keeps a position in the fan (a zipper) and walks forwards or
    backwards from there, with one cross product (q - q0) x (p - q0) per vertex; the points
    that are tested one after the other are close to each other. *)
Definition fanel : Type := ipt * ipt.                    (* a vertex q, and q - q0 *)
Definition zipper : Type := list fanel * list fanel.     (* before the position (reversed), from it *)

Definition mkfan (V : list ipt) : list fanel :=
  match V with
  | q0 :: rest => map (fun q => (q, (fst q - fst q0, snd q - snd q0))) rest
  | [] => []
  end.

Lemma mkfan_in V e : In e (mkfan V) -> In (fst e) V.
Proof.
  destruct V as [|q0 rest]; cbn [mkfan]; [intros []|].
  intros H. apply in_map_iff in H. destruct H as [q [<- Hq]]. right. exact Hq.
Qed.

Definition dcross (d : ipt) (px py : Z) : Z := fst d * py - snd d * px.

(** p is on the left of the ray to ei: forwards to the first ej with p on its right. *)
Fixpoint fwd (q0 p : ipt) (px py : Z) (ei : fanel) (pre suf : list fanel) : bool * zipper :=
  match suf with
  | [] =>
      (match pre with
       | eh :: _ => tri_test q0 (fst eh) (fst ei) p
       | [] => false
       end, (pre, [ei]))
  | ej :: suf' =>
      if dcross (snd ej) px py <=? 0 then (tri_test q0 (fst ei) (fst ej) p, (pre, ei :: suf))
      else fwd q0 p px py ej (ei :: pre) suf'
  end.

(** p is on the right of the ray to ej: backwards to the first ei with p on its left. *)
Fixpoint bwd (q0 p : ipt) (px py : Z) (ej : fanel) (suf pre : list fanel) : bool * zipper :=
  match pre with
  | [] => (false, ([], ej :: suf))
  | ei :: pre' =>
      if 0 <=? dcross (snd ei) px py
      then (tri_test q0 (fst ei) (fst ej) p, (pre', ei :: ej :: suf))
      else bwd q0 p px py ei (ej :: suf) pre'
  end.

Definition locate (q0 : ipt) (z : zipper) (p : ipt) : bool * zipper :=
  let '(pre, cur) := z in
  match cur with
  | [] => (false, z)
  | ei :: suf =>
      let px := fst p - fst q0 in
      let py := snd p - snd q0 in
      if 0 <=? dcross (snd ei) px py then fwd q0 p px py ei pre suf
      else bwd q0 p px py ei suf pre
  end.

Definition zok (V : list ipt) (z : zipper) : Prop :=
  (forall e, In e (fst z) -> In (fst e) V) /\ (forall e, In e (snd z) -> In (fst e) V).

Definition hullZ (V : list ipt) (p : ipt) : Prop :=
  in_hull (map injp V) (inject_Z (fst p)) (inject_Z (snd p)).

Lemma fwd_sound V q0 p px py : In q0 V -> forall suf ei pre b z',
  In (fst ei) V -> (forall e, In e pre -> In (fst e) V) -> (forall e, In e suf -> In (fst e) V) ->
  fwd q0 p px py ei pre suf = (b, z') -> zok V z' /\ (b = true -> hullZ V p).
Proof.
  intros I0. induction suf as [|ej suf IH]; intros ei pre b z' Ii Hpre Hsuf H; cbn [fwd] in H.
  - inversion H; subst; clear H. split.
    + split; cbn [fst snd]; [exact Hpre|]. intros e [<- | []]. exact Ii.
    + intros T. destruct pre as [|eh pre']; [discriminate|].
      eapply tri_test_sound; [exact I0 | apply Hpre; left; reflexivity | exact Ii | exact T].
  - assert (Ij : In (fst ej) V) by (apply Hsuf; left; reflexivity).
    destruct (dcross (snd ej) px py <=? 0).
    + inversion H; subst; clear H. split.
      * split; cbn [fst snd]; [exact Hpre|].
        intros e [<- | He]; [exact Ii | apply Hsuf; exact He].
      * intros T. eapply tri_test_sound; [exact I0 | exact Ii | exact Ij | exact T].
    + eapply IH; [exact Ij | | | exact H].
      * intros e [<- | He]; [exact Ii | apply Hpre; exact He].
      * intros e He. apply Hsuf. right. exact He.
Qed.

Lemma bwd_sound V q0 p px py : In q0 V -> forall pre ej suf b z',
  In (fst ej) V -> (forall e, In e suf -> In (fst e) V) -> (forall e, In e pre -> In (fst e) V) ->
  bwd q0 p px py ej suf pre = (b, z') -> zok V z' /\ (b = true -> hullZ V p).
Proof.
  intros I0. induction pre as [|ei pre IH]; intros ej suf b z' Ij Hsuf Hpre H; cbn [bwd] in H.
  - inversion H; subst; clear H. split; [|discriminate].
    split; cbn [fst snd]; [intros e []|].
    intros e [<- | He]; [exact Ij | apply Hsuf; exact He].
  - assert (Ii : In (fst ei) V) by (apply Hpre; left; reflexivity).
    destruct (0 <=? dcross (snd ei) px py).
    + inversion H; subst; clear H. split.
      * split; cbn [fst snd]; [intros e He; apply Hpre; right; exact He|].
        intros e [<- | [<- | He]]; [exact Ii | exact Ij | apply Hsuf; exact He].
      * intros T. eapply tri_test_sound; [exact I0 | exact Ii | exact Ij | exact T].
    + eapply IH; [exact Ii | | | exact H].
      * intros e [<- | He]; [exact Ij | apply Hsuf; exact He].
      * intros e He. apply Hpre. right. exact He.
Qed.

Lemma locate_sound V q0 z p b z' :
  In q0 V -> zok V z -> locate q0 z p = (b, z') -> zok V z' /\ (b = true -> hullZ V p).
Proof.
  intros I0 Hz. destruct z as [pre cur]. destruct Hz as [Hpre Hcur]. cbn [fst snd] in Hpre, Hcur.
  unfold locate. destruct cur as [|ei suf].
  - intros H. inversion H; subst. split; [split; assumption | discriminate].
  - cbv zeta. assert (Ii : In (fst ei) V) by (apply Hcur; left; reflexivity).
    assert (Hsuf : forall e, In e suf -> In (fst e) V) by (intros e He; apply Hcur; right; exact He).
    destruct (0 <=? dcross (snd ei) (fst p - fst q0) (snd p - snd q0)).
    + apply fwd_sound; assumption.
    + apply bwd_sound; assumption.
Qed.

(** The corners of the box [xl, xh] x [yl, yh]. *)
Definition corners_ok (q0 : ipt) (z : zipper) (fb gb : Z * Z) : bool * zipper :=
  let '(xl, xh) := fb in
  let '(yl, yh) := gb in
  let '(b1, z1) := locate q0 z (xl, yl) in
  if b1 then
    let '(b2, z2) := if yl =? yh then (true, z1) else locate q0 z1 (xl, yh) in
    if b2 then
      if xl =? xh then (true, z2)
      else
        let '(b3, z3) := locate q0 z2 (xh, yh) in
        if b3 then (if yl =? yh then (true, z3) else locate q0 z3 (xh, yl)) else (false, z3)
    else (false, z2)
  else (false, z1).

Definition box_in (V : list ipt) (xl xh yl yh : Z) : Prop :=
  hullZ V (xl, yl) /\ hullZ V (xl, yh) /\ hullZ V (xh, yl) /\ hullZ V (xh, yh).

Lemma corners_ok_sound V q0 z xl xh yl yh b z' :
  In q0 V -> zok V z -> corners_ok q0 z (xl, xh) (yl, yh) = (b, z') ->
  zok V z' /\ (b = true -> box_in V xl xh yl yh).
Proof.
  intros I0 Hz. unfold corners_ok, box_in.
  destruct (locate q0 z (xl, yl)) as [b1 z1] eqn:L1.
  destruct (locate_sound V q0 z _ b1 z1 I0 Hz L1) as [Hz1 S1].
  destruct b1.
  2:{ intros H; inversion H; subst. split; [exact Hz1 | discriminate]. }
  specialize (S1 eq_refl).
  assert (A2 : exists b2 z2,
             (if yl =? yh then (true, z1) else locate q0 z1 (xl, yh)) = (b2, z2) /\
             zok V z2 /\ (b2 = true -> hullZ V (xl, yh))).
  { destruct (yl =? yh) eqn:E.
    - apply Z.eqb_eq in E. subst yh. exists true, z1.
      split; [reflexivity | split; [exact Hz1 | intros _; exact S1]].
    - destruct (locate q0 z1 (xl, yh)) as [b2 z2] eqn:L2. exists b2, z2.
      destruct (locate_sound V q0 z1 _ b2 z2 I0 Hz1 L2) as [Hz2 S2].
      split; [reflexivity | split; assumption]. }
  destruct A2 as (b2 & z2 & E2 & Hz2 & S2). rewrite E2.
  destruct b2.
  2:{ intros H; inversion H; subst. split; [exact Hz2 | discriminate]. }
  specialize (S2 eq_refl).
  destruct (xl =? xh) eqn:Ex.
  { apply Z.eqb_eq in Ex. subst xh. intros H; inversion H; subst.
    split; [exact Hz2|]. intros _. repeat split; assumption. }
  destruct (locate q0 z2 (xh, yh)) as [b3 z3] eqn:L3.
  destruct (locate_sound V q0 z2 _ b3 z3 I0 Hz2 L3) as [Hz3 S3].
  destruct b3.
  2:{ intros H; inversion H; subst. split; [exact Hz3 | discriminate]. }
  specialize (S3 eq_refl).
  destruct (yl =? yh) eqn:E.
  - apply Z.eqb_eq in E. subst yh. intros H; inversion H; subst.
    split; [exact Hz3|]. intros _. repeat split; assumption.
  - intros L4. destruct (locate_sound V q0 z3 _ b z' I0 Hz3 L4) as [Hz4 S4].
    split; [exact Hz4|]. intros Hb. specialize (S4 Hb). repeat split; assumption.
Qed.

(** * A polygon contains the image of another one *)

Fixpoint cont_loop (k : kind) (ef eg Ef Eg : Z) (q0 : ipt) (z : zipper) (V : list ipt) : bool :=
  match V with
  | [] => true
  | v :: V1 =>
      let '(fb, gb) := bounds k ef eg Ef Eg (fst v) (snd v) in
      let '(b, z') := corners_ok q0 z fb gb in
      if b then cont_loop k ef eg Ef Eg q0 z' V1 else false
  end.

Definition contains (k : kind) (P P' : poly) : bool :=
  let '(ef, eg, V) := P in
  let '(Ef, Eg, V') := P' in
  match V' with
  | q0 :: _ => cont_loop k ef eg Ef Eg q0 ([], mkfan V') V
  | [] => false
  end.

Lemma cont_loop_sound k ef eg Ef Eg V' q0 : In q0 V' -> forall V z,
  zok V' z -> cont_loop k ef eg Ef Eg q0 z V = true ->
  forall x y, In (x, y) V -> forall xl xh yl yh,
  bounds k ef eg Ef Eg x y = ((xl, xh), (yl, yh)) -> box_in V' xl xh yl yh.
Proof.
  intros I0. induction V as [|v V1 IH]; intros z Hz H x y HI; [destruct HI|].
  cbn [cont_loop] in H.
  destruct (bounds k ef eg Ef Eg (fst v) (snd v)) as [[xl0 xh0] [yl0 yh0]] eqn:B.
  destruct (corners_ok q0 z (xl0, xh0) (yl0, yh0)) as [b z'] eqn:C.
  destruct (corners_ok_sound V' q0 z _ _ _ _ b z' I0 Hz C) as [Hz' S].
  destruct b; [|discriminate].
  destruct HI as [-> | HI].
  - cbn [fst snd] in B. intros xl xh yl yh B'. rewrite B in B'. inversion B'; subst.
    apply S. reflexivity.
  - eapply IH; eassumption.
Qed.

Lemma contains_sound k P P' f g f' g' :
  contains k P P' = true -> krel k f g f' g' -> in_poly P f g -> in_poly P' f' g'.
Proof.
  destruct P as [[ef eg] V], P' as [[Ef Eg] V']. unfold contains, in_poly.
  intros HC HK HP.
  assert (HQ : exists q0, In q0 V' /\ cont_loop k ef eg Ef Eg q0 ([], mkfan V') V = true).
  { destruct V' as [|q0 V1]; [discriminate|]. exists q0. split; [left; reflexivity | exact HC]. }
  destruct HQ as (q0 & I0 & HL). clear HC.
  assert (Hz : zok V' ([], mkfan V')).
  { split; cbn [fst snd]; [intros e [] | intros e; apply mkfan_in]. }
  pose proof (cont_loop_sound k ef eg Ef Eg V' q0 I0 V _ Hz HL) as HC.
  destruct (krel_coords k ef eg Ef Eg f g f' g' HK) as [E1 E2].
  eapply in_hull_eq; [| exact E1 | exact E2].
  apply in_hull_lin with (V := map injp V); [| exact HP].
  intros X Y HI. apply in_map_iff in HI. destruct HI as [[x y] [HE HI]].
  unfold injp in HE. cbn [fst snd] in HE. inversion HE; subst X Y; clear HE.
  destruct (bounds k ef eg Ef Eg x y) as [[xl xh] [yl yh]] eqn:B.
  destruct (HC x y HI xl xh yl yh B) as (C1 & C2 & C3 & C4). unfold hullZ in *. cbn [fst snd] in *.
  apply bounds_spec in B. destruct B as (B1 & B2 & B3 & B4).
  apply in_hull_box with (xlo := inject_Z xl) (xhi := inject_Z xh) (ylo := inject_Z yl)
    (yhi := inject_Z yh); assumption.
Qed.

(** The image under HALF of a polygon is the same list of vertices with eg - 1. *)
Fixpoint pts_eqb (l1 l2 : list ipt) : bool :=
  match l1, l2 with
  | [], [] => true
  | (x1, y1) :: t1, (x2, y2) :: t2 => (x1 =? x2) && (y1 =? y2) && pts_eqb t1 t2
  | _, _ => false
  end.

Lemma pts_eqb_eq l1 : forall l2, pts_eqb l1 l2 = true -> l1 = l2.
Proof.
  induction l1 as [|[x1 y1] t1 IH]; intros [|[x2 y2] t2] H; cbn in H; try discriminate.
  - reflexivity.
  - apply andb_prop in H. destruct H as [H H3]. apply andb_prop in H. destruct H as [H1 H2].
    apply Z.eqb_eq in H1, H2. subst. f_equal. apply IH. exact H3.
Qed.

Definition poly_eqb (P P' : poly) : bool :=
  let '(ef, eg, V) := P in
  let '(Ef, Eg, V') := P' in
  (ef =? Ef) && (eg =? Eg) && pts_eqb V V'.

Lemma poly_eqb_eq P P' : poly_eqb P P' = true -> P = P'.
Proof.
  destruct P as [[ef eg] V], P' as [[Ef Eg] V']. unfold poly_eqb. intros H.
  apply andb_prop in H. destruct H as [H H3]. apply andb_prop in H. destruct H as [H1 H2].
  apply Z.eqb_eq in H1, H2. apply pts_eqb_eq in H3. subst. reflexivity.
Qed.

Definition half_of (P : poly) : poly := let '(ef, eg, V) := P in (ef, eg - 1, V).

Lemma half_of_sound P f g g' : 2 * g' = g -> in_poly P f g -> in_poly (half_of P) f g'.
Proof.
  destruct P as [[ef eg] V]. unfold half_of, in_poly. intros Hg H.
  eapply in_hull_eq; [exact H | reflexivity |].
  subst g. rewrite inject_Z_mult. change (inject_Z 2) with 2%Q.
  rewrite <- (q2_add3 1 (- eg) (- (eg - 1))) by lia. change (q2 1) with 2%Q. ring.
Qed.

Definition is_half (k : kind) : bool := if fst k then false else snd k =? 0.

Definition cont (k : kind) (P P' : poly) : bool :=
  if (if is_half k then poly_eqb (half_of P) P' else false) then true else contains k P P'.

Lemma cont_sound k P P' f g f' g' :
  cont k P P' = true -> krel k f g f' g' -> in_poly P f g -> in_poly P' f' g'.
Proof.
  unfold cont. intros H HK HP.
  destruct (if is_half k then poly_eqb (half_of P) P' else false) eqn:E.
  - destruct (is_half k) eqn:Hk; [|discriminate]. unfold is_half in Hk.
    destruct k as [sw sg]. cbn [fst snd] in *. destruct sw; [discriminate|].
    apply Z.eqb_eq in Hk. subst sg. apply poly_eqb_eq in E. subst P'.
    unfold krel in HK. cbn [fst snd] in HK. destruct HK as [HK1 HK2]. subst f'.
    apply half_of_sound with (g := g); [lia | exact HP].
  - eapply contains_sound; eassumption.
Qed.

(** * Polygons in which g = 0 *)

Definition small (n y : Z) : bool := if y =? 0 then true else Z.log2 (Z.abs y) <? n.

Definition droppable (P : poly) : bool :=
  let '(ef, eg, V) := P in
  if eg <? 0 then forallb' (fun v => small (- eg) (snd v)) V else false.

Lemma small_spec n y : 0 < n -> small n y = true -> - (2 ^ n - 1) <= y <= 2 ^ n - 1.
Proof.
  unfold small. intros Hn H. assert (0 < 2 ^ n) by (apply Z.pow_pos_nonneg; lia).
  destruct (y =? 0) eqn:Hy0.
  - apply Z.eqb_eq in Hy0. lia.
  - apply Z.eqb_neq in Hy0. apply Z.ltb_lt in H.
    assert (Ha : 0 < Z.abs y) by lia.
    pose proof (Z.log2_spec (Z.abs y) Ha) as [_ L].
    assert (2 ^ Z.succ (Z.log2 (Z.abs y)) <= 2 ^ n) by (apply Z.pow_le_mono_r; lia).
    lia.
Qed.

Lemma droppable_sound P f g : droppable P = true -> in_poly P f g -> g = 0.
Proof.
  destruct P as [[ef eg] V]. unfold droppable, in_poly. intros H HP.
  destruct (eg <? 0) eqn:He; [|discriminate]. apply Z.ltb_lt in He. rename H into HV.
  pose proof (forallb'_forall _ _ HV) as HV'. clear HV. rename HV' into HV.
  set (n := - eg) in *. assert (Hn : 0 < n) by (unfold n; lia).
  assert (HB : forall x y, In (x, y) (map injp V) ->
            (- inject_Z (2 ^ n - 1) <= y /\ y <= inject_Z (2 ^ n - 1))%Q).
  { intros X Y HI. apply in_map_iff in HI. destruct HI as [[x y] [HE HI]].
    unfold injp in HE. cbn [fst snd] in HE. inversion HE; subst X Y; clear HE.
    specialize (HV _ HI). cbn [snd] in HV. apply small_spec in HV; [|exact Hn].
    rewrite <- inject_Z_opp, <- !Zle_Qle. lia. }
  destruct (in_hull_bound_y _ _ HB _ _ HP) as [B1 B2].
  rewrite q2_Z in B1, B2 by lia.
  rewrite <- inject_Z_mult in B1, B2. rewrite <- inject_Z_opp in B1.
  rewrite <- Zle_Qle in B1, B2.
  assert (0 < 2 ^ n) by (apply Z.pow_pos_nonneg; lia). nia.
Qed.

(** * States *)

Definition state : Type := list (Z * poly).

(** The polygons of a state are looked up by zeta in a map. ([key] is injective for
    zeta > -4096; the proofs do not need that.) *)
Definition key (z : Z) : positive := Z.to_pos (z + 4096).

Definition mk_map (st : state) : PositiveMap.t (Z * poly) :=
  fold_left (fun m e => PositiveMap.add (key (fst e)) e m) st (PositiveMap.empty _).

Lemma mk_map_in st k e : PositiveMap.find k (mk_map st) = Some e -> In e st.
Proof.
  unfold mk_map.
  assert (G : forall (l : state) m,
             PositiveMap.find k (fold_left (fun m e => PositiveMap.add (key (fst e)) e m) l m)
             = Some e -> In e l \/ PositiveMap.find k m = Some e).
  { induction l as [|a l IH]; intros m H; cbn [fold_left] in H.
    - right. exact H.
    - apply IH in H. destruct H as [H | H].
      + left. right. exact H.
      + destruct (Pos.eq_dec k (key (fst a))) as [-> | Hne].
        * rewrite PositiveMap.gss in H. inversion H. left. left. reflexivity.
        * rewrite PositiveMap.gso in H by exact Hne. right. exact H. }
  intros H. apply G in H. destruct H as [H | H]; [exact H|].
  rewrite PositiveMap.gempty in H. discriminate.
Qed.

Definition lookup (m : PositiveMap.t (Z * poly)) (z : Z) : option poly :=
  match PositiveMap.find (key z) m with
  | Some (z', P) => if z' =? z then Some P else None
  | None => None
  end.

Lemma lookup_in st z P : lookup (mk_map st) z = Some P -> In (z, P) st.
Proof.
  unfold lookup. destruct (PositiveMap.find (key z) (mk_map st)) as [[z' P']|] eqn:F;
    [|discriminate].
  destruct (z' =? z) eqn:E; [|discriminate]. apply Z.eqb_eq in E. subst z'.
  intros H. inversion H. subst P'. eapply mk_map_in. exact F.
Qed.

Definition target_ok (m : PositiveMap.t (Z * poly)) (k : kind) (P : poly) (z' : Z) : bool :=
  match lookup m z' with
  | Some P' => cont k P P'
  | None => false
  end.

Definition entry_ok (m : PositiveMap.t (Z * poly)) (e : Z * poly) : bool :=
  let '(z, P) := e in
  if droppable P then true
  else if z <? 0
       then (if target_ok m kSWAP P (- z - 2) then target_ok m kHALF P (z - 1) else false)
       else (if target_ok m kADD P (z - 1) then target_ok m kHALF P (z - 1) else false).

Definition check_step (st st' : state) : bool :=
  let m := mk_map st' in forallb (entry_ok m) st.

(** The invariant of the iteration. *)
Definition Inv (st : state) (s : dstate) : Prop :=
  let '(zeta, f, g) := s in
  Z.odd f = true /\ (g = 0 \/ exists P, In (zeta, P) st /\ in_poly P f g).

Lemma target_ok_sound st' k P z' f g f' g' :
  target_ok (mk_map st') k P z' = true -> krel k f g f' g' -> in_poly P f g ->
  exists P', In (z', P') st' /\ in_poly P' f' g'.
Proof.
  unfold target_ok. destruct (lookup (mk_map st') z') as [P'|] eqn:L; [|discriminate].
  intros H HK HP. exists P'. split.
  - apply lookup_in. exact L.
  - eapply cont_sound; eassumption.
Qed.

Lemma odd_sub_half f g : Z.odd f = true -> Z.odd g = true -> 2 * ((g - f) / 2) = g - f.
Proof.
  intros Hf Hg. apply Z.odd_spec in Hf, Hg. destruct Hf as [a ->], Hg as [b ->].
  replace (2 * b + 1 - (2 * a + 1)) with ((b - a) * 2) by ring.
  rewrite Z.div_mul by lia. ring.
Qed.

Lemma odd_add_half f g :
  Z.odd f = true -> Z.odd g = true -> 2 * ((g + g mod 2 * f) / 2) = g + f.
Proof.
  intros Hf Hg. apply Z.odd_spec in Hf, Hg. destruct Hf as [a ->], Hg as [b ->].
  replace ((2 * b + 1) mod 2) with 1.
  2:{ replace (2 * b + 1) with (1 + b * 2) by ring. rewrite Z.mod_add by lia. reflexivity. }
  replace (2 * b + 1 + 1 * (2 * a + 1)) with ((a + b + 1) * 2) by ring.
  rewrite Z.div_mul by lia. ring.
Qed.

Lemma even_half f g : Z.odd g = false -> 2 * ((g + g mod 2 * f) / 2) = g.
Proof.
  intros Hg. rewrite <- Z.negb_even in Hg. apply negb_false_iff in Hg.
  apply Z.even_spec in Hg. destruct Hg as [b ->].
  replace ((2 * b) mod 2) with 0.
  2:{ replace (2 * b) with (b * 2) by ring. rewrite Z.mod_mul by lia. reflexivity. }
  replace (2 * b + 0 * f) with (b * 2) by ring. rewrite Z.div_mul by lia. ring.
Qed.

Lemma step_sound st st' s : check_step st st' = true -> Inv st s -> Inv st' (hdivstep s).
Proof.
  destruct s as [[zeta f] g]. unfold check_step, Inv. cbv zeta. intros HC [Hf HI].
  rewrite forallb_forall in HC.
  assert (Z0 : forall z, Inv st' (hdivstep (z, f, 0))).
  { intros z. unfold hdivstep, Inv. cbn [Z.odd]. rewrite andb_false_r.
    split; [exact Hf | left; reflexivity]. }
  destruct HI as [-> | [P [HIn HP]]]; [apply Z0|].
  specialize (HC _ HIn). unfold entry_ok in HC.
  destruct (droppable P) eqn:HD.
  { rewrite (droppable_sound _ _ _ HD HP). apply Z0. }
  unfold hdivstep. destruct (zeta <? 0) eqn:Hz; cbn [andb].
  - destruct (target_ok (mk_map st') kSWAP P (- zeta - 2)) eqn:HS; [|discriminate].
    rename HC into HH.
    destruct (Z.odd g) eqn:Hg.
    + split; [exact Hg | right].
      eapply target_ok_sound; [exact HS | | exact HP].
      split; cbn [fst snd kSWAP]; [reflexivity |].
      rewrite (odd_sub_half f g Hf Hg). ring.
    + split; [exact Hf | right].
      eapply target_ok_sound; [exact HH | | exact HP].
      split; cbn [fst snd kHALF]; [reflexivity |].
      rewrite (even_half f g Hg). ring.
  - destruct (target_ok (mk_map st') kADD P (zeta - 1)) eqn:HA; [|discriminate].
    rename HC into HH.
    destruct (Z.odd g) eqn:Hg.
    + split; [exact Hf | right].
      eapply target_ok_sound; [exact HA | | exact HP].
      split; cbn [fst snd kADD]; [reflexivity |].
      rewrite (odd_add_half f g Hf Hg). ring.
    + split; [exact Hf | right].
      eapply target_ok_sound; [exact HH | | exact HP].
      split; cbn [fst snd kHALF]; [reflexivity |].
      rewrite (even_half f g Hg). ring.
Qed.

(** * The next state (unverified) *)

(** Points in lexicographic order, for the monotone chain algorithm. *)

Module PtOrder <: TotalLeBool.
  Definition t : Type := ipt.
  Definition leb (a b : t) : bool :=
    match fst a ?= fst b with
    | Lt => true
    | Gt => false
    | Eq => snd a <=? snd b
    end.
  Theorem leb_total : forall a b, leb a b = true \/ leb b a = true.
  Proof.
    intros [x1 y1] [x2 y2]. unfold leb. cbn [fst snd].
    rewrite (Z.compare_antisym x1 x2). destruct (x1 ?= x2); cbn [CompOpp].
    - destruct (y1 <=? y2) eqn:C; [left; reflexivity|]. right. apply Z.leb_le.
      apply Z.leb_gt in C. lia.
    - left. reflexivity.
    - right. reflexivity.
  Qed.
End PtOrder.
Module PtSort := Sort PtOrder.

Definition pt_eqb (a b : ipt) : bool := if fst a =? fst b then snd a =? snd b else false.

Fixpoint dedup (l : list ipt) : list ipt :=
  match l with
  | a :: t =>
      match t with
      | b :: _ => if pt_eqb a b then dedup t else a :: dedup t
      | [] => l
      end
  | [] => l
  end.

Fixpoint pop (st : list ipt) (p : ipt) : list ipt :=
  match st with
  | s1 :: rest =>
      match rest with
      | s2 :: _ => if cross s2 s1 p <=? 0 then pop rest p else st
      | [] => st
      end
  | [] => st
  end.

Definition chain (pts : list ipt) : list ipt :=
  fold_left (fun st p => p :: pop st p) pts [].

(** The convex hull in counter-clockwise order, from the smallest point. *)
Definition hull (pts : list ipt) : list ipt :=
  let s := dedup (PtSort.sort pts) in
  rev_append (tl (chain s)) [] ++ rev_append (tl (chain (rev_append s []))) [].

Definition corners (fb gb : Z * Z) : list ipt :=
  let '(xl, xh) := fb in
  let '(yl, yh) := gb in
  (xl, yl) :: (if yl =? yh then [] else [(xl, yh)]) ++
  (if xl =? xh then [] else (xh, yl) :: (if yl =? yh then [] else [(xh, yh)])).

Definition blen (m : Z) : Z := Z.log2 m + 1.

Definition maxabs (V : list ipt) : Z * Z :=
  fold_left (fun a v => (Z.max (fst a) (Z.abs (fst v)), Z.max (snd a) (Z.abs (snd v)))) V (0, 0).

Definition tops (k : kind) (P : poly) : Z * Z :=
  let '(ef, eg, V) := P in
  let '(mx, my) := maxabs V in
  let bx := blen mx in
  let b_y := blen my in
  ((if fst k then eg + b_y else ef + bx),
   (if snd k =? 0 then eg - 1 + b_y else Z.max (eg - 1 + b_y) (ef - 1 + bx) + 1)).

(** The hull of the images, in the grid in which the coordinates have at most kk bits ([tops]
    bounds the positions of their highest bits). *)
Definition merge (kk : Z) (imgs : list (kind * poly)) : poly :=
  match imgs with
  | [] => (0, 0, [])
  | i0 :: rest =>
      let '(tf, tg) :=
        fold_left (fun a i => let '(c, d) := tops (fst i) (snd i) in
                              (Z.max (fst a) c, Z.max (snd a) d))
                  rest (tops (fst i0) (snd i0)) in
      let Ef := tf - kk in
      let Eg := tg - kk in
      let pts :=
        flat_map (fun i =>
          let '(k, (ef, eg, V)) := i in
          flat_map (fun v => let '(fb, gb) := bounds k ef eg Ef Eg (fst v) (snd v) in
                             corners fb gb) V) imgs in
      (Ef, Eg, hull pts)
  end.

(** The next state: for every zeta' that some polygon of st with a point with g <> 0 leads to,
    the polygon of zeta' - for zeta' <= -2 there is one image, a HALF image, and it is kept as
    it is; for zeta' >= -1 it is the hull of the ADD and HALF images of the polygon of
    zeta' + 1 and of the SWAP image of the polygon of - zeta' - 2. *)
Definition next (kk : Z) (st : state) : state :=
  let src := filter (fun e => negb (droppable (snd e))) st in
  let m := mk_map src in
  let cands :=
    flat_map (fun e => let z := fst e in if z <? 0 then [z - 1; - z - 2] else [z - 1]) src in
  let '(_, tgs) :=
    fold_left (fun a z' =>
                 let '(seen, acc) := a in
                 if PositiveMap.mem (key z') seen then a
                 else (PositiveMap.add (key z') tt seen, z' :: acc))
              cands (PositiveMap.empty unit, []) in
  fold_left (fun acc z' =>
               if z' <=? -2 then
                 match lookup m (z' + 1) with
                 | Some P => (z', half_of P) :: acc
                 | None => acc
                 end
               else
                 let imgs :=
                   (match lookup m (z' + 1) with
                    | Some P => [(kADD, P); (kHALF, P)]
                    | None => []
                    end) ++
                   (match lookup m (- z' - 2) with
                    | Some P => [(kSWAP, P)]
                    | None => []
                    end) in
                 (z', merge kk imgs) :: acc)
            tgs [].

(** * Iteration *)

Fixpoint run (kk : Z) (n : nat) (st : state) : option state :=
  match n with
  | O => Some st
  | S n' => let st' := next kk st in if check_step st st' then run kk n' st' else None
  end.

Lemma run_sound kk n : forall st st' s,
  run kk n st = Some st' -> Inv st s -> Inv st' (hdivsteps n s).
Proof.
  induction n as [|n IH]; intros st st' s H HI.
  - cbn in H. inversion H. subst. exact HI.
  - cbn [run] in H. cbv zeta in H. destruct (check_step st (next kk st)) eqn:C; [|discriminate].
    unfold hdivsteps. rewrite Nat.iter_succ_r. apply (IH _ _ _ H).
    eapply step_sound; eassumption.
Qed.

Definition all_droppable (st : state) : bool := forallb (fun e => droppable (snd e)) st.

Lemma all_droppable_sound st s : all_droppable st = true -> Inv st s -> dst_g s = 0.
Proof.
  destruct s as [[zeta f] g]. unfold all_droppable, Inv, dst_g. cbn [snd].
  intros H [_ [-> | [P [HIn HP]]]]; [reflexivity|].
  rewrite forallb_forall in H. specialize (H _ HIn). cbn [snd] in H.
  eapply droppable_sound; eassumption.
Qed.

(** Every polygon of st is a polygon of st'. *)
Definition state_le (st st' : state) : bool :=
  let m := mk_map st' in
  forallb (fun e => match lookup m (fst e) with
                    | Some P' => poly_eqb (snd e) P'
                    | None => false
                    end) st.

Lemma state_le_sound st st' s : state_le st st' = true -> Inv st s -> Inv st' s.
Proof.
  destruct s as [[zeta f] g]. unfold state_le, Inv. cbv zeta. intros H [Hf HI].
  split; [exact Hf|]. destruct HI as [-> | [P [HIn HP]]]; [left; reflexivity | right].
  rewrite forallb_forall in H. specialize (H _ HIn). cbn [fst snd] in H.
  destruct (lookup (mk_map st') zeta) as [P'|] eqn:L; [|discriminate].
  apply poly_eqb_eq in H. subst P'. exists P. split; [apply lookup_in; exact L | exact HP].
Qed.

(** A part of the iteration: n steps from the state L lead to a state below L'. *)
Definition chunk_ok (kk : Z) (n : nat) (L L' : state) : bool :=
  match run kk n L with
  | Some st' => state_le st' L'
  | None => false
  end.

Lemma chunk_ok_sound kk n L L' s :
  chunk_ok kk n L L' = true -> Inv L s -> Inv L' (hdivsteps n s).
Proof.
  unfold chunk_ok. destruct (run kk n L) as [st'|] eqn:R; [|discriminate].
  intros H HI. eapply state_le_sound; [exact H|]. eapply run_sound; eassumption.
Qed.

(** * The initial state: the triangle 0 <= g <= f <= 2^b *)

Definition st_init (b : Z) : state := [(-1, (b, b, [(0, 0); (1, 0); (1, 1)]))].

Lemma Inv_init b f g :
  0 <= b -> Z.odd f = true -> 0 <= g < f -> f < 2 ^ b -> Inv (st_init b) (-1, f, g).
Proof.
  intros Hb Hf Hg Hfb. unfold Inv, st_init. split; [exact Hf | right].
  exists (b, b, [(0, 0); (1, 0); (1, 1)]). split; [left; reflexivity|].
  unfold in_poly. set (u := (inject_Z f * q2 (- b))%Q). set (v := (inject_Z g * q2 (- b))%Q).
  pose proof (q2_pos (- b)) as Hq.
  assert (Hv0 : (0 <= v)%Q).
  { unfold v. apply Qmult_le_0_compat; [|lra]. change 0%Q with (inject_Z 0).
    rewrite <- Zle_Qle. lia. }
  assert (Hvu : (v <= u)%Q).
  { unfold u, v. apply Qmult_le_compat_r; [|lra]. rewrite <- Zle_Qle. lia. }
  assert (Hu1 : (u <= 1)%Q).
  { unfold u. change 1%Q with (inject_Z 1). apply q2_shift_le_r; lia. }
  apply in_hull_tri with (x0 := inject_Z 0) (y0 := inject_Z 0) (x1 := inject_Z 1)
    (y1 := inject_Z 0) (x2 := inject_Z 1) (y2 := inject_Z 1)
    (a := (1 - u)%Q) (b := (u - v)%Q) (c := v).
  - left. reflexivity.
  - right. left. reflexivity.
  - right. right. left. reflexivity.
  - lra.
  - lra.
  - lra.
  - lra.
  - change (inject_Z 0) with 0%Q. change (inject_Z 1) with 1%Q. ring.
  - change (inject_Z 0) with 0%Q. change (inject_Z 1) with 1%Q. ring.
Qed.

Theorem converge_from_run kk b n st' :
  0 <= b -> run kk n (st_init b) = Some st' -> all_droppable st' = true ->
  forall f g, Z.odd f = true -> 0 <= g < f -> f < 2 ^ b ->
  dst_g (hdivsteps n (-1, f, g)) = 0.
Proof.
  intros Hb HR HD f g Hf Hg Hfb. eapply all_droppable_sound; [exact HD|].
  eapply run_sound; [exact HR|]. apply Inv_init; assumption.
Qed.

Lemma chunk_step kk n m L L' s :
  chunk_ok kk n L L' = true -> Inv L (hdivsteps m s) -> Inv L' (hdivsteps (n + m) s).
Proof.
  intros H HI. unfold hdivsteps. rewrite Nat.iter_add. eapply chunk_ok_sound; eassumption.
Qed.

(** * The whole iteration as one computation *)

Definition conv_ok (kk : Z) (n : nat) (b : Z) : bool :=
  match run kk n (st_init b) with
  | Some st => all_droppable st
  | None => false
  end.

Theorem conv_ok_sound kk n b :
  0 <= b -> conv_ok kk n b = true ->
  forall f g, Z.odd f = true -> 0 <= g < f -> f < 2 ^ b ->
  dst_g (hdivsteps n (-1, f, g)) = 0.
Proof.
  unfold conv_ok. intros Hb H. destruct (run kk n (st_init b)) as [st|] eqn:R; [|discriminate].
  exact (converge_from_run kk b n st Hb R H).
Qed.

(** A test: 38 steps for 16 bits, with a grid of 8 bits. (37 steps do not pass, also not with
    exact hulls.) *)
Lemma conv_ok_16 : conv_ok 8 38 16 = true.
Proof. vm_cast_no_check (eq_refl true). Qed.

Example hdivsteps_converge_16 :
  forall f g, Z.odd f = true -> 0 <= g < f -> f < 2 ^ 16 ->
  dst_g (hdivsteps 38 (-1, f, g)) = 0.
Proof. exact (conv_ok_sound 8 38 16 ltac:(lia) conv_ok_16). Qed.
