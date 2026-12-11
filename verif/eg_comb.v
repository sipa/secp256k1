(** The signed-digit multi-comb of secp521r1_ecmult_gen_gej (src/secp521r1/ecmult_gen_impl.h)
    on the points of the curve: the point H = G/2 whose multiples the tables hold, which
    multiple of G each entry of the tables is, the context (the blinding value b with
    scalar_offset = (2^528 - 1)/2 - b and ge_offset = b G), the steps of the loops as
    statements about points and about their coordinates, and the result:
    comb(gn + scalar_offset, G/2) + b G = gn G ([eg_comb_correct], [eg_result]). eg_model.v has
    the integers that the points are multiples by. Nothing here depends on C or on
    Verifiable C. *)
From Stdlib Require Import ZArith Lia Znumtheory Ring Setoid Morphisms.
Require Import fv521.Fe fv521.fe_field fv521.curve fv521.cg_group fv521.Sc fv521.Ecm.
Require Import fv521.curve_order fv521.curve_order2 fv521.eg_model.
Local Open Scope Z_scope.

(** * Half of the generator *)

(** The inverse of 2 modulo n: what secp521r1_scalar_half multiplies with. *)
Definition eg_half : Z := (n521 + 1) / 2.

Lemma eg_half_double : 2 * eg_half = n521 + 1.
Proof. reflexivity. Qed.

Lemma sc_half_eg_half : forall x, sc_half x = (x * eg_half) mod n521.
Proof. reflexivity. Qed.

(** H = G/2: the point that secp521r1_ecmult_gen_compute_table starts from. *)
Definition eg_H : point := pt_mul eg_half G521.

Lemma eg_H_on_curve : on_curve eg_H.
Proof. apply pt_mul_on_curve, G521_on_curve. Qed.

(** A multiple of H as a multiple of G. *)
Lemma eg_H_mul : forall k, pt_eq (pt_mul k eg_H) (pt_mul (k * eg_half) G521).
Proof. intros. unfold eg_H. symmetry. apply pt_mul_mul, G521_on_curve. Qed.

Lemma eg_H_double : pt_eq (pt_mul 2 eg_H) G521.
Proof.
  rewrite eg_H_mul, eg_half_double. rewrite <- (pt_mul_1 G521) at 2.
  apply pt_mul_eq_iff; [exact G521_on_curve | exact G521_not_Inf|].
  exists 1. lia.
Qed.

(** k H is infinity only for the multiples k of n. *)
Lemma eg_H_mul_Inf : forall k, pt_eq (pt_mul k eg_H) Inf <-> (n521 | k).
Proof.
  intros k. rewrite eg_H_mul, G521_mul_Inf. pose proof eg_half_double as Hh. split.
  - intros [q Hq]. exists (2 * q - k). set (h := eg_half) in *. set (n := n521) in *.
    clearbody h n. assert (k * (2 * h) = 2 * (q * n)) by lia.
    assert (k * (2 * h) = k * n + k) by (rewrite Hh; lia). lia.
  - intros [q ->]. exists (q * eg_half). lia.
Qed.

(** * The tables *)

(** What the entry [idx] of the table of the block [blk] has to be
    (secp521r1_ecmult_gen_prec_table[blk][idx], for blk < 11 and idx < 32): the sum of
    +-2^i H over the positions i of the teeth of the block, with + for the teeth whose bit
    is set in idx. *)
Definition eg_table_pt (blk idx : Z) : point := pt_mul (eg_entry blk idx) eg_H.

Lemma eg_table_pt_on_curve : forall blk idx, on_curve (eg_table_pt blk idx).
Proof. intros. apply pt_mul_on_curve, eg_H_on_curve. Qed.

(** The entry as a multiple of G. *)
Lemma eg_table_pt_G : forall blk idx,
  pt_eq (eg_table_pt blk idx) (pt_mul (eg_entry blk idx * eg_half) G521).
Proof. intros. apply eg_H_mul. Qed.

Lemma eg_entry_small : 2 ^ 520 + 2 ^ 513 <= n521.
Proof. intro H. discriminate H. Qed.

(** The entries are not the point at infinity, which secp521r1_ge_storage cannot hold: a
    table with the contents that [eg_table_pt] asks for exists. *)
Lemma eg_table_pt_not_Inf : forall blk idx, 0 <= blk < 11 -> ~ pt_eq (eg_table_pt blk idx) Inf.
Proof.
  intros blk idx Hblk. unfold eg_table_pt. rewrite eg_H_mul_Inf. intros Hd.
  pose proof (eg_entry_range blk idx Hblk) as R. pose proof eg_entry_small.
  assert (Hne : eg_entry blk idx <> 0) by lia.
  pose proof (Z.absle_divide _ _ Hd Hne) as B. pose proof n521_pos. lia.
Qed.

(** * The context *)

(** (2^528 - 1)/2 modulo n: the result of secp521r1_ecmult_gen_scalar_diff. *)
Definition eg_diff : Z := ((2 ^ 528 - 1) * eg_half) mod n521.

Lemma eg_diff_range : 0 <= eg_diff < n521.
Proof. apply Z.mod_pos_bound, n521_pos. Qed.

(** The function computes it as 2^527 - 1/2, with 527 doublings of 1. *)
Lemma eg_diff_eq : (2 ^ 527 mod n521 + (- sc_half 1) mod n521) mod n521 = eg_diff.
Proof. vm_compute. reflexivity. Qed.

(** The invariant of a context with the blinding value [b]: [so] is the member
    scalar_offset, and [off] the point of the member ge_offset, which is not infinity. *)
Definition eg_ctx (b so : Z) (off : point) : Prop :=
  so = (eg_diff - b) mod n521 /\ pt_eq off (pt_mul b G521) /\ ~ pt_eq off Inf.

Lemma eg_ctx_range : forall b so off, eg_ctx b so off -> 0 <= so < n521.
Proof. intros b so off (-> & _). apply Z.mod_pos_bound, n521_pos. Qed.

Lemma eg_ctx_on_curve : forall b so off, eg_ctx b so off -> on_curve off.
Proof. intros b so off (_ & -> & _). apply pt_mul_on_curve, G521_on_curve. Qed.

(** The point of ge_offset can be given by other coordinates that are congruent. *)
Lemma eg_ctx_pt_eq : forall b so off off', eg_ctx b so off -> pt_eq off' off -> eg_ctx b so off'.
Proof.
  intros b so off off' (Hso & Hoff & Hinf) He. split; [exact Hso|]. split.
  - rewrite He. exact Hoff.
  - rewrite He. exact Hinf.
Qed.

(** The context after secp521r1_ecmult_gen_blind without a seed: b = -1, with
    scalar_offset = 1 + diff and ge_offset = -G. *)
Lemma eg_ctx_reset : eg_ctx (-1) ((1 + eg_diff) mod n521) (pt_neg G521).
Proof.
  split; [f_equal; lia|]. split; [|intro H; exact H].
  change (pt_mul (-1) G521) with (pt_mul (Z.opp 1) G521).
  rewrite pt_mul_opp, pt_mul_1. reflexivity.
Qed.

(** The context after secp521r1_ecmult_gen_blind with a seed: b is a scalar that is not 0,
    with scalar_offset = -b + diff and ge_offset = b G, which the function computes with the
    old context. *)
Lemma eg_ctx_blind : forall b off, 0 < b < n521 -> pt_eq off (pt_mul b G521) ->
  eg_ctx b (((- b) mod n521 + eg_diff) mod n521) off.
Proof.
  intros b off Hb Hoff. split; [|split; [exact Hoff|]].
  - rewrite Zplus_mod_idemp_l. f_equal. lia.
  - rewrite Hoff, G521_mul_Inf. intros Hd.
    pose proof (Z.absle_divide _ _ Hd ltac:(lia)). lia.
Qed.

(** * The steps of the loops *)

(** The first lookup (first = 1): the result is the point that was looked up. *)
Lemma eg_pt_first : forall d A,
  pt_eq A (pt_mul (eg_entry 0 (eg_gather d 0 7 6)) eg_H) -> pt_eq A (pt_mul (eg_acc d 7 1) eg_H).
Proof.
  intros d A HA. change 1 with (0 + 1). rewrite eg_acc_block by lia.
  rewrite eg_acc_start. exact HA.
Qed.

(** The other lookups: secp521r1_gej_add_ge(r, r, &add). *)
Lemma eg_pt_add : forall d off blk R A, 0 <= blk ->
  pt_eq R (pt_mul (eg_acc d off blk) eg_H) ->
  pt_eq A (pt_mul (eg_entry blk (eg_gather d blk off 6)) eg_H) ->
  pt_eq (pt_add R A) (pt_mul (eg_acc d off (blk + 1)) eg_H).
Proof.
  intros d off blk R A Hblk -> ->. rewrite eg_acc_block by assumption.
  symmetry. apply pt_mul_add, eg_H_on_curve.
Qed.

(** The end of a round other than the last: secp521r1_gej_double(r, r). *)
Lemma eg_pt_double : forall d off R, 0 < off <= 7 ->
  pt_eq R (pt_mul (eg_acc d off 11) eg_H) ->
  pt_eq (pt_double R) (pt_mul (eg_acc d (off - 1) 0) eg_H).
Proof.
  intros d off R Hoff ->. rewrite eg_acc_double by assumption.
  symmetry. apply pt_mul_double, eg_H_on_curve.
Qed.

(** * The result *)

(** comb(d, G/2) + b G = gn G for d = gn + scalar_offset. *)
Theorem eg_comb_correct : forall gn b so d,
  so = (eg_diff - b) mod n521 -> d = (gn + so) mod n521 ->
  pt_eq (pt_add (pt_mul (eg_acc d 0 11) eg_H) (pt_mul b G521)) (pt_mul gn G521).
Proof.
  intros gn b so d Hso Hd.
  assert (Rd : 0 <= d < n521) by (subst d; apply Z.mod_pos_bound, n521_pos).
  assert (Rn : n521 < 2 ^ 528) by reflexivity.
  rewrite eg_acc_final by lia.
  rewrite eg_H_mul. rewrite <- pt_mul_add by exact G521_on_curve.
  apply pt_mul_eq_iff; [exact G521_on_curve | exact G521_not_Inf|].
  pose proof eg_half_double as Hh.
  pose proof (Z.div_mod ((2 ^ 528 - 1) * eg_half) n521 ltac:(pose proof n521_pos; lia)) as E3.
  fold eg_diff in E3.
  pose proof (Z.div_mod (eg_diff - b) n521 ltac:(pose proof n521_pos; lia)) as E2.
  rewrite <- Hso in E2.
  pose proof (Z.div_mod (gn + so) n521 ltac:(pose proof n521_pos; lia)) as E1.
  rewrite <- Hd in E1.
  set (q3 := (2 ^ 528 - 1) * eg_half / n521) in *. set (q2 := (eg_diff - b) / n521) in *.
  set (q1 := (gn + so) / n521) in *.
  set (M := 2 ^ 528 - 1) in *. set (h := eg_half) in *. set (n := n521) in *.
  set (D := eg_diff) in *. clearbody q1 q2 q3 M h n D.
  exists (d - q3 - q1 - q2).
  assert (d * (2 * h) = d * n + d) by (rewrite Hh; lia). lia.
Qed.

(** The last addition, secp521r1_gej_add_ge(r, r, &ecmult_gen_ctx->ge_offset): [R] is the
    point after the loops, and the sum is gn G. *)
Corollary eg_result : forall gn b so off d R,
  eg_ctx b so off -> d = (gn + so) mod n521 ->
  pt_eq R (pt_mul (eg_acc d 0 11) eg_H) ->
  pt_eq (pt_add R off) (pt_mul gn G521).
Proof.
  intros gn b so off d R (Hso & Hoff & _) Hd ->. rewrite Hoff.
  exact (eg_comb_correct gn b so d Hso Hd).
Qed.

(** gn G is infinity only for gn = 0, for a scalar gn. *)
Lemma eg_mul_G_Inf : forall gn, 0 <= gn < n521 -> (pt_eq (pt_mul gn G521) Inf <-> gn = 0).
Proof.
  intros gn Hgn. rewrite G521_mul_Inf. split.
  - intros Hd. destruct (Z.eq_dec gn 0) as [E | E]; [exact E|].
    pose proof (Z.absle_divide _ _ Hd E). lia.
  - intros ->. apply Z.divide_0_r.
Qed.

(** The flag infinity of affine coordinates of gn G, for a scalar gn. *)
Lemma eg_mul_G_inf_flag : forall gn x y inf, 0 <= gn < n521 ->
  ge_pt (pt_mul gn G521) x y inf -> inf = (gn =? 0).
Proof.
  intros gn x y inf Hgn H. pose proof (eg_mul_G_Inf gn Hgn) as HI.
  destruct (pt_mul gn G521) as [|px py]; cbn [ge_pt pt_eq] in *.
  - subst inf. symmetry. apply Z.eqb_eq. apply HI. exact I.
  - destruct H as (-> & _). symmetry. apply Z.eqb_neq. intro E. apply HI in E. exact E.
Qed.

(** * The loops on the coordinates of the C code *)

(** Coordinates of a point are coordinates of every point that is equal to it. *)
Lemma eg_gej_pt_eq : forall P Q X Y Zc inf,
  pt_eq P Q -> gej_pt P X Y Zc inf -> gej_pt Q X Y Zc inf.
Proof.
  intros [|px py] [|qx qy] X Y Zc inf; cbn [pt_eq gej_pt]; try tauto.
  intros (Hx & Hy) (Hi & Hz & HX & HY). repeat split; auto.
  - rewrite <- Hx. exact HX.
  - rewrite <- Hy. exact HY.
Qed.

Lemma eg_ge_pt_eq : forall P Q x y inf, pt_eq P Q -> ge_pt P x y inf -> ge_pt Q x y inf.
Proof.
  intros [|px py] [|qx qy] x y inf; cbn [pt_eq ge_pt]; try tauto.
  intros (Hx & Hy) (Hi & HX & HY). repeat split; auto.
  - rewrite <- Hx. exact HX.
  - rewrite <- Hy. exact HY.
Qed.

(** The lookup: [x], [y] are the coordinates of the entry [abs] of the table of the block,
    and [y2] is what secp521r1_fe_negate and secp521r1_fe_cmov with the flag [sign] leave in
    add.y. *)
Lemma eg_ge_lookup : forall d blk off (sign : bool) abs x y y2,
  pt_eq (Aff x y) (eg_table_pt blk abs) ->
  eg_entry blk (eg_gather d blk off 6) = (if sign then - eg_entry blk abs else eg_entry blk abs) ->
  feq y2 (if sign then - y else y) ->
  ge_pt (pt_mul (eg_entry blk (eg_gather d blk off 6)) eg_H) x y2 false.
Proof.
  intros d blk off sign abs x y y2 HT HE H2. unfold eg_table_pt in HT. rewrite HE.
  destruct sign.
  - eapply eg_ge_pt_eq; [rewrite pt_mul_opp, <- HT; reflexivity|].
    cbn [pt_neg ge_pt]. split; [reflexivity|]. split; [reflexivity | exact H2].
  - eapply eg_ge_pt_eq; [rewrite <- HT; reflexivity|].
    cbn [ge_pt]. split; [reflexivity|]. split; [reflexivity | exact H2].
Qed.

(** The first lookup: secp521r1_gej_set_ge (the coordinate z is 1) and
    secp521r1_gej_rescale with proj_blind, [pb]. *)
Lemma eg_gej_first : forall d x y pb x2 y2 z2,
  ge_pt (pt_mul (eg_entry 0 (eg_gather d 0 7 6)) eg_H) x y false ->
  ~ feq pb 0 ->
  feq x2 (x * pb ^ 2) -> feq y2 (y * pb ^ 3) -> feq z2 (1 * pb) ->
  gej_pt (pt_mul (eg_acc d 7 1) eg_H) x2 y2 z2 false.
Proof.
  intros d x y pb x2 y2 z2 HP Hpb Hx Hy Hz.
  eapply eg_gej_pt_eq; [apply eg_pt_first; reflexivity|].
  destruct (pt_mul (eg_entry 0 (eg_gather d 0 7 6)) eg_H) as [|px py]; cbn [ge_pt gej_pt] in *;
    [discriminate|].
  destruct HP as (_ & Hpx & Hpy). repeat split.
  - rewrite Hz. intro H. apply Hpb. rewrite <- H. ring.
  - rewrite Hx, Hz, Hpx. ring.
  - rewrite Hy, Hz, Hpy. ring.
Qed.

(** The other lookups: [HA] is what secp521r1_gej_add_ge ensures. *)
Lemma eg_gej_add : forall d off blk x1 y1 z1 inf1 x2 y2 x3 y3 z3 inf3,
  0 <= blk ->
  gej_pt (pt_mul (eg_acc d off blk) eg_H) x1 y1 z1 inf1 ->
  ge_pt (pt_mul (eg_entry blk (eg_gather d blk off 6)) eg_H) x2 y2 false ->
  (forall P Q, gej_pt P x1 y1 z1 inf1 -> ge_pt Q x2 y2 false -> on_curve P -> on_curve Q ->
     gej_pt (pt_add P Q) x3 y3 z3 inf3) ->
  gej_pt (pt_mul (eg_acc d off (blk + 1)) eg_H) x3 y3 z3 inf3.
Proof.
  intros d off blk x1 y1 z1 inf1 x2 y2 x3 y3 z3 inf3 Hblk H1 H2 HA.
  eapply eg_gej_pt_eq; [eapply eg_pt_add; [exact Hblk | reflexivity | reflexivity]|].
  apply HA; auto using pt_mul_on_curve, eg_H_on_curve.
Qed.

(** The end of a round other than the last: [HD] is what secp521r1_gej_double ensures. *)
Lemma eg_gej_double : forall d off x y z inf x3 y3 z3,
  0 < off <= 7 ->
  gej_pt (pt_mul (eg_acc d off 11) eg_H) x y z inf ->
  (forall P, gej_pt P x y z inf -> pt_odd P -> gej_pt (pt_double P) x3 y3 z3 inf) ->
  gej_pt (pt_mul (eg_acc d (off - 1) 0) eg_H) x3 y3 z3 inf.
Proof.
  intros d off x y z inf x3 y3 z3 Hoff H1 HD.
  eapply eg_gej_pt_eq; [eapply eg_pt_double; [exact Hoff | reflexivity]|].
  apply HD; [exact H1|]. apply on_curve_odd, pt_mul_on_curve, eg_H_on_curve.
Qed.

(** The addition of ge_offset, with the coordinates [ox], [oy], after the loops: the result
    is gn G. [HA] is what secp521r1_gej_add_ge ensures. *)
Lemma eg_gej_final : forall gn b so ox oy d x1 y1 z1 inf1 x3 y3 z3 inf3,
  eg_ctx b so (Aff ox oy) -> d = (so + gn) mod n521 ->
  gej_pt (pt_mul (eg_acc d 0 11) eg_H) x1 y1 z1 inf1 ->
  (forall P Q, gej_pt P x1 y1 z1 inf1 -> ge_pt Q ox oy false ->
     on_curve P -> on_curve Q -> gej_pt (pt_add P Q) x3 y3 z3 inf3) ->
  gej_pt (pt_mul gn G521) x3 y3 z3 inf3.
Proof.
  intros gn b so ox oy d x1 y1 z1 inf1 x3 y3 z3 inf3 Hctx Hd H1 HA.
  eapply eg_gej_pt_eq.
  { eapply eg_result; [exact Hctx | rewrite Z.add_comm; exact Hd | reflexivity]. }
  apply HA; [exact H1 | cbn [ge_pt]; split; [reflexivity|split; reflexivity]
            | apply pt_mul_on_curve, eg_H_on_curve|].
  exact (eg_ctx_on_curve _ _ _ Hctx).
Qed.
