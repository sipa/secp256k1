(** The curve has no point of order 2: a point (x, y) of the curve has y <> 0.

    If y = 0 then x is a root r of f = x^3 - 3 x + b modulo p. As r^p = r, it is also a root
    of g - x, where g = x^p mod f is computed here by squaring and multiplying modulo f. But f
    and g - x have no common root: u f + v (g - x) = 1 for the polynomials u, v below. *)
From Stdlib Require Import ZArith Lia Ring Field Setoid Morphisms.
Require Import fv521.Fe fv521.fe_field fv521.curve.
Local Open Scope Z_scope.

(** Polynomials of degree below 3, and their product modulo f. *)
Definition poly : Set := (Z * Z * Z)%type.

Definition pev (a : poly) (r : Z) : Z :=
  let '(a0, a1, a2) := a in a0 + a1 * r + a2 * r ^ 2.

Definition pmul (a c : poly) : poly :=
  let '(a0, a1, a2) := a in
  let '(c0, c1, c2) := c in
  let d0 := a0 * c0 in
  let d1 := a0 * c1 + a1 * c0 in
  let d2 := a0 * c2 + a1 * c1 + a2 * c0 in
  let d3 := a1 * c2 + a2 * c1 in
  let d4 := a2 * c2 in
  ((d0 - b521 * d3) mod p521, (d1 + 3 * d3 - b521 * d4) mod p521, (d2 + 3 * d4) mod p521).

Lemma pmul_correct : forall a c r,
  feq (r ^ 3) (3 * r - b521) -> feq (pev (pmul a c) r) (pev a r * pev c r).
Proof.
  intros [[a0 a1] a2] [[c0 c1] c2] r Hr. unfold pmul, pev.
  assert (E : feq (r ^ 3 - (3 * r - b521)) 0) by (rewrite Hr; ring).
  rewrite !feq_mod.
  transitivity ((a0 + a1 * r + a2 * r ^ 2) * (c0 + c1 * r + c2 * r ^ 2)
                - (a1 * c2 + a2 * c1 + a2 * c2 * r) * (r ^ 3 - (3 * r - b521))).
  - ring.
  - rewrite E. ring.
Qed.

Fixpoint ppow (a : poly) (n : positive) : poly :=
  match n with
  | xH => a
  | xO n' => let t := ppow a n' in pmul t t
  | xI n' => let t := ppow a n' in pmul (pmul t t) a
  end.

Lemma ppow_correct : forall a n r,
  feq (r ^ 3) (3 * r - b521) -> feq (pev (ppow a n) r) (pev a r ^ Zpos n).
Proof.
  intros a n r Hr. induction n as [n IH | n IH |]; cbn [ppow].
  - rewrite !pmul_correct by assumption. rewrite IH.
    rewrite Pos2Z.inj_xI. replace (2 * Z.pos n + 1) with (Z.pos n + Z.pos n + 1) by lia.
    rewrite !Z.pow_add_r by lia. rewrite Z.pow_1_r. reflexivity.
  - rewrite !pmul_correct by assumption. rewrite IH.
    rewrite Pos2Z.inj_xO. replace (2 * Z.pos n) with (Z.pos n + Z.pos n) by lia.
    rewrite Z.pow_add_r by lia. reflexivity.
  - rewrite Z.pow_1_r. reflexivity.
Qed.

(** x^p modulo f. *)
Definition xp_mod_f : poly :=
  (4860891086045056853561103990765776437896461732719963324290057395732751086103788161954116339572232800690457337429123819664279834135875092463554593205804047047,
   5623913033336113422386236864006719062755991763864609197545100619433248161746017032673051834216465799515469811516542321474225029959858163827729884161696537584,
   1001953287042776430710398404157808389686486783711671042552203031726396048646933945084221650544610877143419486981178519186421076931920775674509717542655505052).

Lemma xp_mod_f_eq : ppow (0, 1, 0) (Z.to_pos p521) = xp_mod_f.
Proof. vm_compute. reflexivity. Qed.

Lemma fermat : forall r, feq (r ^ p521) r.
Proof.
  intros r. destruct (feq_dec r 0) as [H | H].
  - rewrite H. reflexivity.
  - replace p521 with (p521 - 2 + 1 + 1) at 1 by lia.
    rewrite !Z.pow_add_r, !Z.pow_1_r by (unfold p521; lia).
    pose proof (finv_l r H) as Hi. unfold finv in Hi. rewrite feq_mod in Hi.
    rewrite Hi. ring.
Qed.

Theorem cubic_no_root : forall r, ~ feq (r ^ 3 - 3 * r + b521) 0.
Proof.
  intros r Hf.
  assert (Hr : feq (r ^ 3) (3 * r - b521)).
  { transitivity (r ^ 3 - 3 * r + b521 + (3 * r - b521)); [ring|]. rewrite Hf. ring. }
  pose proof (ppow_correct (0, 1, 0) (Z.to_pos p521) r Hr) as Hg.
  rewrite xp_mod_f_eq in Hg.
  replace (Z.pos (Z.to_pos p521)) with p521 in Hg by reflexivity.
  assert (E : feq (pev (0, 1, 0) r) r) by (unfold pev; ring).
  rewrite E in Hg. rewrite fermat in Hg. unfold xp_mod_f, pev in Hg.
  assert (Hh : feq (4860891086045056853561103990765776437896461732719963324290057395732751086103788161954116339572232800690457337429123819664279834135875092463554593205804047047 + (5623913033336113422386236864006719062755991763864609197545100619433248161746017032673051834216465799515469811516542321474225029959858163827729884161696537584 - 1) * r + 1001953287042776430710398404157808389686486783711671042552203031726396048646933945084221650544610877143419486981178519186421076931920775674509717542655505052 * r ^ 2) 0).
  { transitivity (4860891086045056853561103990765776437896461732719963324290057395732751086103788161954116339572232800690457337429123819664279834135875092463554593205804047047 + 5623913033336113422386236864006719062755991763864609197545100619433248161746017032673051834216465799515469811516542321474225029959858163827729884161696537584 * r + 1001953287042776430710398404157808389686486783711671042552203031726396048646933945084221650544610877143419486981178519186421076931920775674509717542655505052 * r ^ 2 - r); [ring|]. rewrite Hg. ring. }
  apply feq_1_neq_0. symmetry.
  transitivity
    ((4217347365266914139557443960212267452818938426834944779036201887205476139519633692529201977572576696298383780904887696008132175920949239907070655655305564393 + 3792397057851446492329021792088708927416161011315554599024045281896889645332597344606863178928498046894403056022861285059806575182932135587373953183502137441 * r) * (r ^ 3 - 3 * r + b521) +
     (5556850081864827842302249485475501585472702946772625307642304195702912034363837867267334216347521692509406916620096684956176894315447091116492501000392161958 + 2592645775458497527836362227091103884154287512470494672274301275565663408730650270660448980645397363205839490313252565391972848223674401530161387302727484004 * r + 3919380404691066388712376322317341026252002696138380915147944189379687824774581460974855590730258562532022938584569429027963361353339635641909491533809725330 * r ^ 2) *
     (4860891086045056853561103990765776437896461732719963324290057395732751086103788161954116339572232800690457337429123819664279834135875092463554593205804047047 + (5623913033336113422386236864006719062755991763864609197545100619433248161746017032673051834216465799515469811516542321474225029959858163827729884161696537584 - 1) * r + 1001953287042776430710398404157808389686486783711671042552203031726396048646933945084221650544610877143419486981178519186421076931920775674509717542655505052 * r ^ 2)).
  - rewrite Hf, Hh. ring.
  - unfold b521. ring.
Qed.

(** A point of the curve has y <> 0. *)
Theorem on_curve_odd : forall P, on_curve P -> pt_odd P.
Proof.
  intros [|x y]; cbn [on_curve pt_odd]; [tauto|].
  intros H Hy. apply (cubic_no_root x). rewrite <- H. rewrite Hy. ring.
Qed.
