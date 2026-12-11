(** Multiples of points of secp521r1, and the digits that the multiplication code (ecmult)
    works with. Nothing here is about memory: the specifications of spec_ecmult.v use these
    definitions. *)
From Stdlib Require Import ZArith Lia Bool List Setoid Morphisms.
Require Import fv521.Fe fv521.fe_field fv521.curve fv521.cg_group fv521.Sc.
Import ListNotations.
Local Open Scope Z_scope.

(** ** The multiple k P of a point, for an integer k *)

Fixpoint pt_mul_nat (n : nat) (P : point) : point :=
  match n with
  | O => Inf
  | S n' => pt_add P (pt_mul_nat n' P)
  end.

(** [pt_mul] is defined so that Rocq never unfolds it: for a number like n the definition
    below would count to that number. [pt_mul_eq] is its definition as an equation. *)
Definition pt_mul_def (k : Z) (P : point) : point :=
  if k <? 0 then pt_neg (pt_mul_nat (Z.to_nat (- k)) P) else pt_mul_nat (Z.to_nat k) P.

Definition pt_mul_sealed : {f : Z -> point -> point | f = pt_mul_def}.
Proof. exists pt_mul_def. reflexivity. Qed.

Definition pt_mul : Z -> point -> point := proj1_sig pt_mul_sealed.

Lemma pt_mul_eq : forall k P,
  pt_mul k P =
  if k <? 0 then pt_neg (pt_mul_nat (Z.to_nat (- k)) P) else pt_mul_nat (Z.to_nat k) P.
Proof. intros. unfold pt_mul. rewrite (proj2_sig pt_mul_sealed). reflexivity. Qed.

#[export] Instance pt_mul_nat_Proper : Proper (eq ==> pt_eq ==> pt_eq) pt_mul_nat.
Proof.
  intros n n' <- P Q H. induction n; cbn [pt_mul_nat]; [reflexivity|].
  rewrite IHn, H. reflexivity.
Qed.

#[export] Instance pt_mul_Proper : Proper (eq ==> pt_eq ==> pt_eq) pt_mul.
Proof.
  intros k k' <- P Q H. rewrite !pt_mul_eq. destruct (k <? 0); rewrite H; reflexivity.
Qed.

Lemma pt_mul_nat_on_curve : forall n P, on_curve P -> on_curve (pt_mul_nat n P).
Proof. induction n; cbn [pt_mul_nat]; intros; [exact I | auto using pt_add_on_curve]. Qed.

Theorem pt_mul_on_curve : forall k P, on_curve P -> on_curve (pt_mul k P).
Proof.
  intros. rewrite pt_mul_eq.
  destruct (k <? 0); auto using pt_neg_on_curve, pt_mul_nat_on_curve.
Qed.

Lemma pt_mul_0 : forall P, pt_mul 0 P = Inf.
Proof. intros. rewrite pt_mul_eq. reflexivity. Qed.

Theorem pt_mul_1 : forall P, pt_eq (pt_mul 1 P) P.
Proof.
  intros. rewrite pt_mul_eq. change (pt_eq (pt_add P Inf) P). apply pt_add_Inf_r.
Qed.

Lemma pt_mul_nat_Inf : forall n, pt_mul_nat n Inf = Inf.
Proof. induction n; cbn [pt_mul_nat pt_add]; auto. Qed.

Lemma pt_mul_Inf : forall k, pt_mul k Inf = Inf.
Proof.
  intros. rewrite pt_mul_eq. rewrite !pt_mul_nat_Inf. destruct (k <? 0); reflexivity.
Qed.

(** (k + 1) P = P + k P, and (k - 1) P = - P + k P. *)
Theorem pt_mul_succ : forall k P, on_curve P ->
  pt_eq (pt_mul (k + 1) P) (pt_add P (pt_mul k P)).
Proof.
  intros k P HP. rewrite !pt_mul_eq.
  destruct (Z.ltb_spec k 0) as [Hk | Hk].
  - set (m := Z.to_nat (- (k + 1))).
    assert (Hm : Z.to_nat (- k) = S m) by (unfold m; lia).
    rewrite Hm. cbn [pt_mul_nat].
    assert (E : pt_eq (if k + 1 <? 0 then pt_neg (pt_mul_nat m P)
                       else pt_mul_nat (Z.to_nat (k + 1)) P)
                      (pt_neg (pt_mul_nat m P))).
    { destruct (Z.ltb_spec (k + 1) 0); [reflexivity|].
      assert (k + 1 = 0) as -> by lia. unfold m. assert (k = -1) as -> by lia. reflexivity. }
    rewrite E. rewrite pt_neg_add.
    rewrite pt_add_assoc
      by auto using pt_neg_on_curve, pt_mul_nat_on_curve.
    rewrite pt_add_neg_r. cbn [pt_add]. reflexivity.
  - destruct (Z.ltb_spec (k + 1) 0); [lia|].
    replace (Z.to_nat (k + 1)) with (S (Z.to_nat k)) by lia. reflexivity.
Qed.

Theorem pt_mul_pred : forall k P, on_curve P ->
  pt_eq (pt_mul (k - 1) P) (pt_add (pt_neg P) (pt_mul k P)).
Proof.
  intros k P HP.
  assert (H := pt_mul_succ (k - 1) P HP). replace (k - 1 + 1) with k in H by lia.
  rewrite H. rewrite pt_add_assoc by auto using pt_neg_on_curve, pt_mul_on_curve.
  rewrite pt_add_neg_l. cbn [pt_add]. reflexivity.
Qed.

(** (a + b) P = a P + b P. *)
Theorem pt_mul_add : forall a b P, on_curve P ->
  pt_eq (pt_mul (a + b) P) (pt_add (pt_mul a P) (pt_mul b P)).
Proof.
  intros a b P HP. induction a using Z.peano_ind.
  - rewrite Z.add_0_l. rewrite pt_mul_0. reflexivity.
  - replace (Z.succ a + b) with (a + b + 1) by lia.
    replace (Z.succ a) with (a + 1) by lia.
    rewrite !pt_mul_succ by assumption. rewrite IHa.
    apply pt_add_assoc; auto using pt_mul_on_curve.
  - replace (Z.pred a + b) with (a + b - 1) by lia.
    replace (Z.pred a) with (a - 1) by lia.
    rewrite !pt_mul_pred by assumption. rewrite IHa.
    apply pt_add_assoc; auto using pt_mul_on_curve, pt_neg_on_curve.
Qed.

(** (- k) P = - (k P). *)
Theorem pt_mul_opp : forall k P, pt_eq (pt_mul (- k) P) (pt_neg (pt_mul k P)).
Proof.
  intros k P. rewrite !pt_mul_eq.
  destruct (Z.ltb_spec k 0) as [Hk | Hk]; destruct (Z.ltb_spec (- k) 0) as [Hk' | Hk'];
    try lia.
  - rewrite pt_neg_neg. reflexivity.
  - rewrite Z.opp_involutive. reflexivity.
  - assert (k = 0) as -> by lia. reflexivity.
Qed.

Theorem pt_mul_sub : forall a b P, on_curve P ->
  pt_eq (pt_mul (a - b) P) (pt_add (pt_mul a P) (pt_neg (pt_mul b P))).
Proof.
  intros. unfold Z.sub. rewrite pt_mul_add by assumption. rewrite pt_mul_opp. reflexivity.
Qed.

(** (a b) P = a (b P). *)
Theorem pt_mul_mul : forall a b P, on_curve P ->
  pt_eq (pt_mul (a * b) P) (pt_mul a (pt_mul b P)).
Proof.
  intros a b P HP. assert (HQ : on_curve (pt_mul b P)) by auto using pt_mul_on_curve.
  induction a using Z.peano_ind.
  - rewrite Z.mul_0_l, !pt_mul_0. reflexivity.
  - replace (Z.succ a * b) with (a * b + b) by lia.
    replace (Z.succ a) with (a + 1) by lia.
    rewrite pt_mul_add by assumption. rewrite IHa.
    rewrite pt_mul_succ by assumption. apply pt_add_comm.
  - replace (Z.pred a * b) with (a * b + - b) by lia.
    replace (Z.pred a) with (a - 1) by lia.
    rewrite pt_mul_add by assumption. rewrite IHa. rewrite pt_mul_opp.
    rewrite pt_mul_pred by assumption. apply pt_add_comm.
Qed.

Theorem pt_mul_2 : forall P, pt_eq (pt_mul 2 P) (pt_double P).
Proof.
  intros. rewrite pt_mul_eq. change (pt_eq (pt_add P (pt_add P Inf)) (pt_double P)).
  rewrite pt_add_Inf_r. apply pt_add_same.
Qed.

(** k (- P) = - (k P). *)
Lemma pt_mul_nat_neg_pt : forall n P,
  pt_eq (pt_mul_nat n (pt_neg P)) (pt_neg (pt_mul_nat n P)).
Proof.
  induction n; intros; cbn [pt_mul_nat]; [reflexivity|].
  rewrite IHn. symmetry. apply pt_neg_add.
Qed.

Theorem pt_mul_neg_pt : forall k P, pt_eq (pt_mul k (pt_neg P)) (pt_neg (pt_mul k P)).
Proof.
  intros. rewrite !pt_mul_eq. destruct (k <? 0); rewrite pt_mul_nat_neg_pt; reflexivity.
Qed.

Lemma pt_add_swap : forall A B C D, on_curve A -> on_curve B -> on_curve C -> on_curve D ->
  pt_eq (pt_add (pt_add A B) (pt_add C D)) (pt_add (pt_add A C) (pt_add B D)).
Proof.
  intros A B C D HA HB HC HD.
  rewrite <- (pt_add_assoc A B (pt_add C D)) by auto using pt_add_on_curve.
  rewrite (pt_add_assoc B C D) by assumption.
  rewrite (pt_add_comm B C).
  rewrite <- (pt_add_assoc C B D) by assumption.
  rewrite (pt_add_assoc A C (pt_add B D)) by auto using pt_add_on_curve.
  reflexivity.
Qed.

(** k (P + Q) = k P + k Q. *)
Lemma pt_mul_nat_add_pt : forall n P Q, on_curve P -> on_curve Q ->
  pt_eq (pt_mul_nat n (pt_add P Q)) (pt_add (pt_mul_nat n P) (pt_mul_nat n Q)).
Proof.
  induction n; intros P Q HP HQ; cbn [pt_mul_nat]; [reflexivity|].
  rewrite IHn by assumption. apply pt_add_swap; auto using pt_mul_nat_on_curve.
Qed.

Theorem pt_mul_add_pt : forall k P Q, on_curve P -> on_curve Q ->
  pt_eq (pt_mul k (pt_add P Q)) (pt_add (pt_mul k P) (pt_mul k Q)).
Proof.
  intros k P Q HP HQ. rewrite !pt_mul_eq.
  destruct (k <? 0); rewrite pt_mul_nat_add_pt by assumption; [apply pt_neg_add | reflexivity].
Qed.

(** 2^k P is P doubled k times. *)
Theorem pt_mul_double : forall k P, on_curve P ->
  pt_eq (pt_mul (2 * k) P) (pt_double (pt_mul k P)).
Proof.
  intros. rewrite pt_mul_mul by assumption. apply pt_mul_2.
Qed.

(** ** The sum of multiples of several points *)

Definition msm (l : list (Z * point)) : point :=
  fold_right (fun xp acc => pt_add (pt_mul (fst xp) (snd xp)) acc) Inf l.

Lemma msm_on_curve : forall l, Forall (fun xp => on_curve (snd xp)) l -> on_curve (msm l).
Proof.
  induction 1; cbn [msm fold_right]; [exact I|].
  apply pt_add_on_curve; [apply pt_mul_on_curve; assumption | assumption].
Qed.

Lemma msm_app : forall l1 l2, Forall (fun xp => on_curve (snd xp)) l1 ->
  Forall (fun xp => on_curve (snd xp)) l2 ->
  pt_eq (msm (l1 ++ l2)) (pt_add (msm l1) (msm l2)).
Proof.
  induction 1 as [|xp l1 Hxp H1 IH]; intros H2.
  - reflexivity.
  - cbn [app]. change (msm (xp :: l1 ++ l2))
      with (pt_add (pt_mul (fst xp) (snd xp)) (msm (l1 ++ l2))).
    change (msm (xp :: l1)) with (pt_add (pt_mul (fst xp) (snd xp)) (msm l1)).
    rewrite IH by assumption.
    apply pt_add_assoc; auto using pt_mul_on_curve, msm_on_curve.
Qed.

(** ** The scalars, as ecmult takes them *)


(** The terms of a sum over the indices off, ..., off + n - 1, with scalars and points that
    are functions of the index. *)
Definition idx_terms (sc_of : Z -> Z) (pt_of : Z -> point) (off n : Z) : list (Z * point) :=
  map (fun i => (sc_of (off + Z.of_nat i), pt_of (off + Z.of_nat i))) (seq 0 (Z.to_nat n)).

Lemma map_seq_shift : forall {A} (f : nat -> A) s m,
  map f (seq s m) = map (fun i => f (s + i)%nat) (seq 0 m).
Proof.
  intros A f s m. revert f s. induction m as [|m IH]; intros f s; [reflexivity|].
  cbn [seq map]. rewrite Nat.add_0_r. f_equal.
  rewrite (IH f (S s)), (IH (fun i => f (s + i)%nat) 1%nat).
  apply map_ext. intros i. f_equal. lia.
Qed.

Lemma idx_terms_app : forall sc_of pt_of off n1 n2, 0 <= n1 -> 0 <= n2 ->
  idx_terms sc_of pt_of off (n1 + n2) =
  idx_terms sc_of pt_of off n1 ++ idx_terms sc_of pt_of (off + n1) n2.
Proof.
  intros. unfold idx_terms. rewrite Z2Nat.inj_add by assumption.
  rewrite seq_app, map_app. f_equal. cbn [Nat.add]. rewrite map_seq_shift.
  apply map_ext. intros i. rewrite Nat2Z.inj_add, Z2Nat.id by assumption.
  f_equal; f_equal; lia.
Qed.

Lemma idx_terms_length : forall sc_of pt_of off n,
  length (idx_terms sc_of pt_of off n) = Z.to_nat n.
Proof. intros. unfold idx_terms. rewrite length_map, length_seq. reflexivity. Qed.

Lemma idx_terms_0 : forall sc_of pt_of off, idx_terms sc_of pt_of off 0 = [].
Proof. reflexivity. Qed.

Lemma idx_terms_1 : forall sc_of pt_of off,
  idx_terms sc_of pt_of off 1 = [(sc_of off, pt_of off)].
Proof.
  intros. unfold idx_terms. change (Z.to_nat 1) with 1%nat. cbn [seq map Z.of_nat].
  rewrite Z.add_0_r. reflexivity.
Qed.

(** The points P with n P = infinity. All points of the curve are such points
    (curve_order.v). *)
Definition n_torsion (P : point) : Prop := pt_eq (pt_mul n521 P) Inf.

(** secp521r1_ecmult_wnaf takes a scalar x of 520 bits as it is, and one of 521 bits as the
    opposite of n - x. This is the integer whose digits it produces. *)
Definition wnaf_scalar (x : Z) : Z := if x <? 2 ^ 520 then x else x - n521.

Lemma wnaf_scalar_mul : forall x P, on_curve P -> n_torsion P ->
  pt_eq (pt_mul (wnaf_scalar x) P) (pt_mul x P).
Proof.
  intros x P HP HT. unfold wnaf_scalar. destruct (x <? 2 ^ 520); [reflexivity|].
  rewrite pt_mul_sub by exact HP. unfold n_torsion in HT. rewrite HT.
  cbn [pt_neg]. apply pt_add_Inf_r.
Qed.

Lemma wnaf_scalar_range : forall x, 0 <= x < n521 -> - 2 ^ 520 < wnaf_scalar x < 2 ^ 520.
Proof.
  intros x Hx. unfold wnaf_scalar. pose proof n521_range.
  destruct (Z.ltb_spec x (2 ^ 520)); lia.
Qed.

(** The number that a list of digits of [w] bits stands for: the sum of d_i 2^(w i). *)
Fixpoint digits_val (w : Z) (ds : list Z) : Z :=
  match ds with
  | [] => 0
  | d :: ds' => d + 2 ^ w * digits_val w ds'
  end.

(** A digit of a wNAF representation with the window [w]: 0, or odd with less than [w] - 1
    bits. *)
Definition wnaf_digit (w d : Z) : Prop :=
  d = 0 \/ (Z.odd d = true /\ - 2 ^ (w - 1) < d < 2 ^ (w - 1)).

(** The index after the last digit that is not 0, and 0 if there is none: what
    secp521r1_ecmult_wnaf returns. *)
Fixpoint wnaf_bits (ds : list Z) : Z :=
  match ds with
  | [] => 0
  | d :: ds' => let b := wnaf_bits ds' in if (b =? 0) && (d =? 0) then 0 else b + 1
  end.

Lemma wnaf_bits_range : forall ds, 0 <= wnaf_bits ds <= Z.of_nat (length ds).
Proof.
  induction ds as [|d ds IH]; cbn [wnaf_bits length]; [lia|].
  destruct ((wnaf_bits ds =? 0) && (d =? 0)); lia.
Qed.

Lemma wnaf_bits_zero : forall ds i, (Z.to_nat (wnaf_bits ds) <= i)%nat -> nth i ds 0 = 0.
Proof.
  induction ds as [|d ds IH]; intros i Hi; [destruct i; reflexivity|].
  cbn [wnaf_bits] in Hi. pose proof (wnaf_bits_range ds).
  destruct (Z.eqb_spec (wnaf_bits ds) 0) as [Hb | Hb]; destruct (Z.eqb_spec d 0) as [Hd | Hd];
    cbn [andb] in Hi.
  - destruct i; [exact Hd|]. apply IH. lia.
  - destruct i; [lia|]. apply IH. lia.
  - destruct i; [lia|]. apply IH. lia.
  - destruct i; [lia|]. apply IH. lia.
Qed.

Lemma wnaf_bits_top : forall ds, 0 < wnaf_bits ds ->
  nth (Z.to_nat (wnaf_bits ds - 1)) ds 0 <> 0.
Proof.
  induction ds as [|d ds IH]; cbn [wnaf_bits]; [lia|]. pose proof (wnaf_bits_range ds).
  destruct (Z.eqb_spec (wnaf_bits ds) 0) as [Hb | Hb]; destruct (Z.eqb_spec d 0) as [Hd | Hd];
    cbn [andb]; intros H0; try lia.
  - rewrite Hb. exact Hd.
  - replace (Z.to_nat (wnaf_bits ds + 1 - 1)) with (S (Z.to_nat (wnaf_bits ds - 1))) by lia.
    apply IH. lia.
  - replace (Z.to_nat (wnaf_bits ds + 1 - 1)) with (S (Z.to_nat (wnaf_bits ds - 1))) by lia.
    apply IH. lia.
Qed.

(** ** The generator, and the tables of its multiples *)

Definition gx521 : Z :=
  0x00c6858e06b70404e9cd9e3ecb662395b4429c648139053fb521f828af606b4d3dbaa14b5e77efe75928fe1dc127a2ffa8de3348b3c1856a429bf97e7e31c2e5bd66.
Definition gy521 : Z :=
  0x011839296a789a3bc0045c8a5fb42c7d1bd998f54449579b446817afbd17273e662c97ee72995ef42640c550b9013fad0761353c7086a272c24088be94769fd16650.

(** The base point G of secp521r1 (SEC 2, FIPS 186; SECP521R1_G in group_impl.h). *)
Definition G521 : point := Aff gx521 gy521.

Lemma G521_on_curve : on_curve G521.
Proof. unfold G521, on_curve, feq. vm_compute. reflexivity. Qed.

(** What the entry [i] of the tables secp521r1_pre_g and secp521r1_pre_g_261 has to be:
    (2 i + 1) G and (2 i + 1) 2^261 G. *)
Definition pre_g_pt (i : Z) : point := pt_mul (2 * i + 1) G521.
Definition pre_g_261_pt (i : Z) : point := pt_mul ((2 * i + 1) * 2 ^ 261) G521.

Lemma pre_g_pt_on_curve : forall i, on_curve (pre_g_pt i).
Proof. intros. apply pt_mul_on_curve, G521_on_curve. Qed.

Lemma pre_g_261_pt_on_curve : forall i, on_curve (pre_g_261_pt i).
Proof. intros. apply pt_mul_on_curve, G521_on_curve. Qed.
