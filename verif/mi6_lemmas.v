(** The arithmetic of secp256k1_modinv64_521_normalize_62 (src/modinv64_impl.h): what its loops do
    to the limbs and to the integer that they stand for, and the 64-bit signed operations of the
    function. Of Verifiable C only the library of lists ([Znth], [upd_Znth]) is used. *)
From Stdlib Require Import ZArith List Lia Bool.
Require Import compcert.lib.Integers.
Require Import VST.zlist.sublist.
Import ListNotations.
Local Open Scope Z_scope.

(** The value of a list of limbs in radix 2^62 (the same as [s62_val] of spec_modinv_inner.v). *)
Definition sval (l : list Z) : Z := fold_right (fun a acc => a + 2^62 * acc) 0 l.

Lemma sval_cons : forall a l, sval (a :: l) = a + 2^62 * sval l.
Proof. reflexivity. Qed.

Lemma sval_upd_Znth : forall l i x, 0 <= i < Zlength l ->
  sval (upd_Znth i l x) = sval l + 2^(62 * i) * (x - Znth i l).
Proof.
  induction l as [|a l IH]; intros i x Hi.
  - rewrite Zlength_nil in Hi. lia.
  - rewrite Zlength_cons in Hi. destruct (Z.eq_dec i 0) as [->|Hne].
    + rewrite upd_Znth0, Znth_0_cons, !sval_cons. change (2^(62 * 0)) with 1. lia.
    + rewrite upd_Znth_cons by lia. rewrite Znth_pos_cons by lia. rewrite !sval_cons.
      rewrite IH by lia. replace (62 * i) with (62 + 62 * (i - 1)) by lia.
      rewrite Z.pow_add_r by lia. ring.
Qed.

Ltac list9 l H :=
  do 9 (destruct l as [|? l]; [exfalso; rewrite ?Zlength_cons, ?Zlength_nil in H; lia|]);
  destruct l; [|exfalso; rewrite !Zlength_cons in H; pose proof (Zlength_nonneg l); lia].

Lemma sval9 : forall l, Zlength l = 9 ->
  sval l = Znth 0 l + 2^62 * Znth 1 l + 2^124 * Znth 2 l + 2^186 * Znth 3 l + 2^248 * Znth 4 l
           + 2^310 * Znth 5 l + 2^372 * Znth 6 l + 2^434 * Znth 7 l + 2^496 * Znth 8 l.
Proof.
  intros l H. list9 l H.
  repeat match goal with
  | |- context [@Znth ?A ?d ?i (?x :: ?t)] =>
      let v := eval cbv in (@Znth A d i (x :: t)) in change (@Znth A d i (x :: t)) with v
  end.
  unfold sval, fold_right. ring.
Qed.

(** Instantiates a statement [H] about the limbs 0 to 7 for each of them. *)
Ltac pw8 H :=
  pose proof (H 0 ltac:(lia)); pose proof (H 1 ltac:(lia)); pose proof (H 2 ltac:(lia));
  pose proof (H 3 ltac:(lia)); pose proof (H 4 ltac:(lia)); pose proof (H 5 ltac:(lia));
  pose proof (H 6 ltac:(lia)); pose proof (H 7 ltac:(lia)).

(** ** The limbs and the value *)

(** With the low limbs in [0, 2^62), the top limb has the sign of the value and is small if the
    value is. *)
Lemma sval_top : forall l, Zlength l = 9 ->
  (forall j, 0 <= j < 8 -> 0 <= Znth j l < 2^62) ->
  2^496 * Znth 8 l <= sval l < 2^496 * (Znth 8 l + 1).
Proof.
  intros l Hlen Hlow. rewrite (sval9 l Hlen). pw8 Hlow. lia.
Qed.

Lemma sval_neg_top : forall l, Zlength l = 9 ->
  (forall j, 0 <= j < 8 -> 0 <= Znth j l < 2^62) ->
  (Znth 8 l <? 0) = (sval l <? 0).
Proof.
  intros l Hlen Hlow. pose proof (sval_top l Hlen Hlow).
  destruct (Znth 8 l <? 0) eqn:E; symmetry;
    [apply Z.ltb_lt in E; apply Z.ltb_lt | apply Z.ltb_ge in E; apply Z.ltb_ge]; lia.
Qed.

(** ** The loops that change each limb by itself *)

Definition cadd (c : bool) (x m : Z) : Z := x + (if c then m else 0).
Definition cneg (c : bool) (x : Z) : Z := if c then - x else x.

(** After [i] iterations of a loop that replaces limb [j] by [f j]. *)
Definition map_inv (f : Z -> Z) (l0 : list Z) (i : Z) (l : list Z) : Prop :=
  Zlength l = Zlength l0 /\
  (forall j, 0 <= j < i -> Znth j l = f j) /\
  (forall j, i <= j < Zlength l0 -> Znth j l = Znth j l0).

Lemma map_inv_init : forall f l0, map_inv f l0 0 l0.
Proof. intros. split; [reflexivity|]. split; intros; [lia | reflexivity]. Qed.

Lemma map_inv_step : forall f l0 i l, map_inv f l0 i l -> 0 <= i < Zlength l0 ->
  map_inv f l0 (i + 1) (upd_Znth i l (f i)).
Proof.
  intros f l0 i l (Hlen & Hdone & Hrest) Hi. split; [|split].
  - rewrite upd_Znth_Zlength by lia. assumption.
  - intros j Hj. destruct (Z.eq_dec j i) as [->|Hne].
    + apply upd_Znth_same. lia.
    + rewrite upd_Znth_diff by lia. apply Hdone. lia.
  - intros j Hj. rewrite upd_Znth_diff by lia. apply Hrest. lia.
Qed.

(** ** The loops that propagate the carries *)

(** Limbs from which the carries can be propagated without overflow. *)
Definition limbs63 (l : list Z) : Prop :=
  forall j, 0 <= j < Zlength l -> - (2^63 - 2) <= Znth j l <= 2^63 - 2.

(** After [i] iterations of r->v[i + 1] += r->v[i] >> 62; r->v[i] &= M62. *)
Definition carry_inv (l0 : list Z) (i : Z) (l : list Z) : Prop :=
  Zlength l = Zlength l0 /\ sval l = sval l0 /\
  (forall j, 0 <= j < i -> 0 <= Znth j l < 2^62) /\
  - 2^63 <= Znth i l < 2^63 /\
  (forall j, i < j < Zlength l0 -> Znth j l = Znth j l0).

Lemma carry_inv_init : forall l0, limbs63 l0 -> 0 < Zlength l0 -> carry_inv l0 0 l0.
Proof.
  intros l0 H0 Hlen. split; [reflexivity|]. split; [reflexivity|]. split; [intros; lia|].
  split; [|reflexivity]. specialize (H0 0 ltac:(lia)). lia.
Qed.

Lemma carry_inv_step : forall l0 i l,
  limbs63 l0 -> carry_inv l0 i l -> 0 <= i -> i + 1 < Zlength l0 ->
  - 2^63 <= Znth i l < 2^63 /\ - 2^63 <= Znth (i + 1) l < 2^63 /\
  - 2^63 <= Znth i l / 2^62 < 2^63 /\
  - 2^63 <= Znth (i + 1) l + Znth i l / 2^62 < 2^63 /\
  carry_inv l0 (i + 1)
    (upd_Znth i (upd_Znth (i + 1) l (Znth (i + 1) l + Znth i l / 2^62)) (Znth i l mod 2^62)).
Proof.
  intros l0 i l H0 (Hlen & Hval & Hlow & Hi & Hrest) Hi0 Hi1.
  pose proof (H0 (i + 1) ltac:(lia)) as Hb. rewrite <- (Hrest (i + 1)) in Hb by lia.
  pose proof (Z.div_mod (Znth i l) (2^62) ltac:(lia)) as Hdm.
  pose proof (Z.mod_pos_bound (Znth i l) (2^62) ltac:(lia)) as Hm.
  set (a := Znth i l) in *. set (c := a / 2^62) in *. set (b := Znth (i + 1) l) in *.
  assert (Hc : - 2 <= c <= 1) by lia.
  split; [lia|]. split; [lia|]. split; [lia|]. split; [lia|].
  assert (Hlen1 : Zlength (upd_Znth (i + 1) l (b + c)) = Zlength l)
    by (apply upd_Znth_Zlength; lia).
  split; [|split; [|split; [|split]]].
  - rewrite upd_Znth_Zlength by lia. lia.
  - rewrite sval_upd_Znth by lia. rewrite upd_Znth_diff by lia. rewrite sval_upd_Znth by lia.
    fold a b. rewrite <- Hval. replace (62 * (i + 1)) with (62 * i + 62) by lia.
    rewrite Z.pow_add_r by lia. replace (a mod 2^62 - a) with (- 2^62 * c) by lia. ring.
  - intros j Hj. destruct (Z.eq_dec j i) as [->|Hne].
    + rewrite upd_Znth_same by lia. assumption.
    + rewrite !upd_Znth_diff by lia. apply Hlow. lia.
  - rewrite upd_Znth_diff by lia. rewrite upd_Znth_same by lia. lia.
  - intros j Hj. rewrite !upd_Znth_diff by lia. apply Hrest. lia.
Qed.

(** ** The four loops of the function *)

(** Limbs to which a limb of the modulus can be added without overflow. *)
Definition limbs62 (l : list Z) : Prop :=
  forall j, 0 <= j < 9 -> - 2^62 < Znth j l < 2^62.

Lemma limbs62_Forall : forall l, Zlength l = 9 ->
  Forall (fun a => - 2^62 < a < 2^62) l -> limbs62 l.
Proof. intros l Hlen H j Hj. rewrite Forall_forall_Znth in H. apply H. lia. Qed.

Lemma limbs62_low_top : forall l,
  (forall j, 0 <= j < 8 -> 0 <= Znth j l < 2^62) -> - 2^62 < Znth 8 l < 2^62 -> limbs62 l.
Proof.
  intros l H Htop j Hj. destruct (Z.eq_dec j 8) as [->|Hne]; [exact Htop|].
  specialize (H j ltac:(lia)). lia.
Qed.

(** The limbs of the input: all but the last in [0, 2^62). *)
Lemma limbs_input : forall l, Zlength l = 9 ->
  Forall (fun a => 0 <= a < 2^62) (sublist 0 8 l) ->
  forall j, 0 <= j < 8 -> 0 <= Znth j l < 2^62.
Proof.
  intros l Hlen Hlow j Hj.
  replace (Znth j l) with (Znth j (sublist 0 8 l))
    by (rewrite Znth_sublist by lia; f_equal; lia).
  rewrite Forall_forall_Znth in Hlow. apply Hlow. rewrite Zlength_sublist; lia.
Qed.

(** The addition of a limb of the modulus and the negation do not overflow. *)
Lemma addneg_limb : forall (ca cn : bool) x m, - 2^62 < x < 2^62 -> - 2^62 < m < 2^62 ->
  - (2^63 - 2) <= cadd ca x m <= 2^63 - 2 /\
  - (2^63 - 2) <= cneg cn (cadd ca x m) <= 2^63 - 2.
Proof. intros ca cn x m Hx Hm. unfold cneg, cadd. destruct ca, cn; lia. Qed.

(** After a loop that adds the modulus if [ca] and then negates if [cn]. *)
Lemma addneg_done : forall (ca cn : bool) lm l0 l,
  Zlength l0 = 9 -> Zlength lm = 9 -> limbs62 l0 -> limbs62 lm ->
  map_inv (fun j => cneg cn (cadd ca (Znth j l0) (Znth j lm))) l0 9 l ->
  Zlength l = 9 /\ limbs63 l /\ sval l = cneg cn (sval l0 + (if ca then sval lm else 0)).
Proof.
  intros ca cn lm l0 l Hl0 Hlm H0 Hm (Hlen & Hdone & _).
  rewrite Hl0 in Hlen. split; [exact Hlen|]. split.
  - intros j Hj. rewrite Hlen in Hj. rewrite Hdone by lia.
    apply addneg_limb; [apply H0 | apply Hm]; lia.
  - rewrite (sval9 l Hlen), (sval9 l0 Hl0), (sval9 lm Hlm).
    rewrite !Hdone by lia. unfold cneg, cadd. destruct ca, cn; ring.
Qed.

(** After a loop that propagates the carries. *)
Lemma carry_done : forall l0 l, Zlength l0 = 9 -> carry_inv l0 8 l ->
  Zlength l = 9 /\ sval l = sval l0 /\ (forall j, 0 <= j < 8 -> 0 <= Znth j l < 2^62) /\
  2^496 * Znth 8 l <= sval l0 < 2^496 * (Znth 8 l + 1).
Proof.
  intros l0 l Hl0 (Hlen & Hval & Hlow & _ & _). rewrite Hl0 in Hlen.
  split; [exact Hlen|]. split; [exact Hval|]. split; [exact Hlow|].
  rewrite <- Hval. apply sval_top; assumption.
Qed.

(** *** The values *)

(** (-2M, M) -> (-M, M) *)
Lemma value1 : forall (cn : bool) R M, - 2 * M < R < M ->
  - M < cneg cn (R + (if R <? 0 then M else 0)) < M.
Proof.
  intros cn R M HR. unfold cneg.
  destruct (R <? 0) eqn:E; [apply Z.ltb_lt in E | apply Z.ltb_ge in E]; destruct cn; lia.
Qed.

(** (-M, M) -> [0, M) *)
Lemma value2 : forall R M, - M < R < M -> 0 <= R + (if R <? 0 then M else 0) < M.
Proof.
  intros R M HR. destruct (R <? 0) eqn:E; [apply Z.ltb_lt in E | apply Z.ltb_ge in E]; lia.
Qed.

(** Both steps: the result is the remainder modulo M of the value or of its negation. *)
Lemma value_final : forall (cn : bool) R M, - 2 * M < R < M ->
  let R' := cneg cn (R + (if R <? 0 then M else 0)) in
  R' + (if R' <? 0 then M else 0) = cneg cn R mod M.
Proof.
  intros cn R M HR R'.
  pose proof (value1 cn R M HR) as H1. fold R' in H1. pose proof (value2 R' M H1) as H2.
  assert (exists q, cneg cn R = M * q + (R' + (if R' <? 0 then M else 0))) as [q Hq].
  { subst R'. unfold cneg.
    destruct cn, (R <? 0);
      match goal with |- context [if ?b then M else 0] => destruct b end;
      first [exists 0; lia | exists 1; lia | exists (-1); lia | exists 2; lia | exists (-2); lia]. }
  apply (Zmod_unique _ _ q); [lia | exact Hq].
Qed.

(** *** The state after each loop *)

Section Normalize.

Variables (lr lm : list Z) (M : Z) (cn : bool).
Hypothesis Hlr : Zlength lr = 9.
Hypothesis Hlow : Forall (fun a => 0 <= a < 2^62) (sublist 0 8 lr).
Hypothesis Htop : - 2^62 < Znth 8 lr < 2^62.
Hypothesis Hlm : Zlength lm = 9.
Hypothesis Hlm62 : limbs62 lm.
Hypothesis HMv : sval lm = M.
Hypothesis HM : M < 2^521.
Hypothesis HR : - 2 * M < sval lr < M.

Lemma input_limbs62 : limbs62 lr.
Proof. apply limbs62_low_top; [apply limbs_input|]; assumption. Qed.

(** The value after the first loop, and after the second one. *)
Definition val1 : Z := cneg cn (sval lr + (if sval lr <? 0 then M else 0)).

(** The first loop: add the modulus if the value is negative (which the top limb says), then
    negate if [cn]. *)
Lemma loop1_done : forall l1,
  map_inv (fun j => cneg cn (cadd (Znth 8 lr <? 0) (Znth j lr) (Znth j lm))) lr 9 l1 ->
  Zlength l1 = 9 /\ limbs63 l1 /\ sval l1 = val1.
Proof.
  intros l1 H1.
  destruct (addneg_done _ _ lm lr l1 Hlr Hlm input_limbs62 Hlm62 H1) as (Hlen1 & Hb1 & Hv1).
  split; [exact Hlen1|]. split; [exact Hb1|].
  rewrite Hv1, HMv. unfold val1. rewrite (sval_neg_top lr Hlr (limbs_input lr Hlr Hlow)).
  reflexivity.
Qed.

(** The second loop: the carries. The top limb is small and has the sign of the value. *)
Lemma loop2_done : forall l1 l2, Zlength l1 = 9 -> sval l1 = val1 -> carry_inv l1 8 l2 ->
  Zlength l2 = 9 /\ limbs62 l2 /\ sval l2 = val1 /\ (Znth 8 l2 <? 0) = (val1 <? 0).
Proof.
  intros l1 l2 Hlen1 Hv1 H2.
  destruct (carry_done l1 l2 Hlen1 H2) as (Hlen2 & Hv2 & Hlow2 & Htop2).
  pose proof (value1 cn (sval lr) M HR) as Hr1. fold val1 in Hr1. rewrite Hv1 in Hv2, Htop2.
  split; [exact Hlen2|]. split; [|split; [exact Hv2|]].
  - apply limbs62_low_top; [exact Hlow2 | lia].
  - rewrite (sval_neg_top l2 Hlen2 Hlow2), Hv2. reflexivity.
Qed.

(** The third loop: add the modulus if the value is negative. *)
Lemma loop3_done : forall l2 l3, Zlength l2 = 9 -> limbs62 l2 -> sval l2 = val1 ->
  map_inv (fun j => cadd (val1 <? 0) (Znth j l2) (Znth j lm)) l2 9 l3 ->
  Zlength l3 = 9 /\ limbs63 l3 /\ sval l3 = cneg cn (sval lr) mod M.
Proof.
  intros l2 l3 Hlen2 Hb2 Hv2 H3.
  destruct (addneg_done (val1 <? 0) false lm l2 l3 Hlen2 Hlm Hb2 Hlm62 H3)
    as (Hlen3 & Hb3 & Hv3).
  split; [exact Hlen3|]. split; [exact Hb3|].
  rewrite Hv3, Hv2, HMv. apply (value_final cn (sval lr) M HR).
Qed.

(** The fourth loop: the carries. All limbs are in [0, 2^62). *)
Lemma loop4_done : forall l3 l4, Zlength l3 = 9 -> sval l3 = cneg cn (sval lr) mod M ->
  0 < M -> carry_inv l3 8 l4 ->
  Zlength l4 = 9 /\ Forall (fun a => 0 <= a < 2^62) l4 /\ sval l4 = cneg cn (sval lr) mod M.
Proof.
  intros l3 l4 Hlen3 Hv3 HM0 H4.
  destruct (carry_done l3 l4 Hlen3 H4) as (Hlen4 & Hv4 & Hlow4 & Htop4).
  pose proof (Z.mod_pos_bound (cneg cn (sval lr)) M HM0) as Hr. rewrite <- Hv3 in Hr.
  split; [exact Hlen4|]. split; [|rewrite Hv4; exact Hv3].
  apply Forall_forall_Znth. intros j Hj. rewrite Hlen4 in Hj.
  destruct (Z.eq_dec j 8) as [->|Hne]; [lia | apply Hlow4; lia].
Qed.

End Normalize.

(** ** 64-bit signed operations *)

Lemma signed_repr64 : forall x, - 2^63 <= x < 2^63 -> Int64.signed (Int64.repr x) = x.
Proof.
  intros x H. apply Int64.signed_repr.
  change Int64.min_signed with (- 2^63). change Int64.max_signed with (2^63 - 1). lia.
Qed.

(** [x >> 63] *)
Lemma shr63_repr : forall x, - 2^63 <= x < 2^63 ->
  Int64.shr (Int64.repr x) (Int64.repr 63) = Int64.repr (if x <? 0 then -1 else 0).
Proof.
  intros x H. unfold Int64.shr. rewrite signed_repr64 by assumption.
  change (Int64.unsigned (Int64.repr 63)) with 63. rewrite Z.shiftr_div_pow2 by lia. f_equal.
  destruct (x <? 0) eqn:E; [apply Z.ltb_lt in E | apply Z.ltb_ge in E].
  - symmetry. apply (Z.div_unique x (2^63) (-1) (x + 2^63)); lia.
  - apply Z.div_small. lia.
Qed.

(** [x >> 62] *)
Lemma shr62_repr : forall x, - 2^63 <= x < 2^63 ->
  Int64.shr (Int64.repr x) (Int64.repr 62) = Int64.repr (x / 2^62).
Proof.
  intros x H. unfold Int64.shr. rewrite signed_repr64 by assumption.
  change (Int64.unsigned (Int64.repr 62)) with 62. rewrite Z.shiftr_div_pow2 by lia. reflexivity.
Qed.

(** [m & c] for a condition [c] that is 0 or -1 *)
Lemma land_cond : forall m (c : bool), Z.land m (if c then -1 else 0) = if c then m else 0.
Proof. intros m c. destruct c; [apply Z.land_m1_r | apply Z.land_0_r]. Qed.

(** [x & M62] *)
Lemma land_M62 : forall x, Z.land x (2^62 - 1) = x mod 2^62.
Proof. intro x. change (2^62 - 1) with (Z.ones 62). apply Z.land_ones. lia. Qed.

(** [x ^ c] for a condition [c] that is 0 or -1 *)
Lemma xor_cond_repr : forall x (c : bool),
  Int64.xor (Int64.repr x) (Int64.repr (if c then -1 else 0))
  = Int64.repr (if c then - x - 1 else x).
Proof.
  intros x c.
  assert (E : Int64.xor (Int64.repr x) (Int64.repr (if c then -1 else 0))
              = Int64.repr (Z.lxor x (if c then -1 else 0))).
  { apply Int64.same_bits_eq. intros i Hi. rewrite Int64.bits_xor by assumption.
    rewrite !Int64.testbit_repr by assumption. rewrite Z.lxor_spec. reflexivity. }
  rewrite E. f_equal. destruct c.
  - rewrite Z.lxor_m1_r. unfold Z.lnot. lia.
  - apply Z.lxor_0_r.
Qed.

(** [(x ^ c) - c]: the negation of [x] if [c] is -1 *)
Lemma cneg_sub : forall (c : bool) x,
  (if c then - x - 1 else x) - (if c then -1 else 0) = cneg c x.
Proof. intros c x. unfold cneg. destruct c; lia. Qed.

Lemma cneg_xor_range : forall (c : bool) x, - 2^63 < x < 2^63 ->
  - 2^63 <= (if c then - x - 1 else x) < 2^63.
Proof. intros c x H. destruct c; lia. Qed.

Lemma cond_range : forall c : bool, - 2^63 <= (if c then -1 else 0) < 2^63.
Proof. intro c. destruct c; lia. Qed.

Lemma cond_limb_range : forall (c : bool) m, - 2^62 < m < 2^62 ->
  - 2^63 <= (if c then m else 0) < 2^63.
Proof. intros c m H. destruct c; lia. Qed.

Lemma signed_range : forall x, - 2^63 <= x < 2^63 -> Int64.min_signed <= x <= Int64.max_signed.
Proof.
  intros x H. change Int64.min_signed with (- 2^63). change Int64.max_signed with (2^63 - 1). lia.
Qed.

(** M62 *)
Lemma M62_repr : Int64.shru (Int64.repr (-1)) (Int64.repr 2) = Int64.repr (2^62 - 1).
Proof. reflexivity. Qed.
