(** secp521r1_fe_set_b66_mod, secp521r1_fe_set_b66_limit and secp521r1_fe_get_b66 on bytes and
    limbs. *)
From Stdlib Require Import ZArith List Lia Bool.
Require Import VST.zlist.sublist.
Require Import fv521.Word fv521.Fe fv521.word_lemmas fv521.conv_storage_lemmas.
Import ListNotations.
Local Open Scope Z_scope.

(** ** The value of a list of bytes *)

Lemma be_val_fold : forall l acc,
  fold_left (fun acc b => acc * 256 + b) l acc = acc * 256 ^ Zlength l + be_val l.
Proof.
  unfold be_val. induction l as [|b l IH]; intro acc; cbn [fold_left].
  - rewrite Zlength_nil. lia.
  - rewrite Zlength_cons, Z.pow_succ_r by apply Zlength_nonneg.
    rewrite (IH (acc * 256 + b)), (IH (0 * 256 + b)). ring.
Qed.

Lemma be_val_cons : forall b l, be_val (b :: l) = b * 256 ^ Zlength l + be_val l.
Proof. intros. unfold be_val at 1. cbn [fold_left]. rewrite be_val_fold. ring. Qed.

Lemma be_val_app : forall l1 l2, be_val (l1 ++ l2) = be_val l1 * 256 ^ Zlength l2 + be_val l2.
Proof. intros. unfold be_val at 1. rewrite fold_left_app. fold (be_val l1). apply be_val_fold. Qed.

Lemma be_val_range : forall l, Forall (fun b => 0 <= b < 256) l -> 0 <= be_val l < 256 ^ Zlength l.
Proof.
  induction 1 as [|b l Hb Hl IH].
  - rewrite Zlength_nil. unfold be_val; simpl. lia.
  - rewrite be_val_cons, Zlength_cons, Z.pow_succ_r by apply Zlength_nonneg.
    assert (0 < 256 ^ Zlength l) by (apply Z.pow_pos_nonneg; [lia | apply Zlength_nonneg]). nia.
Qed.

(** A list of 66 elements. *)
Lemma list66_eta : forall bs : list Z, Zlength bs = 66 ->
  bs = [Znth 0 bs; Znth 1 bs; Znth 2 bs; Znth 3 bs; Znth 4 bs; Znth 5 bs;
        Znth 6 bs; Znth 7 bs; Znth 8 bs; Znth 9 bs; Znth 10 bs; Znth 11 bs;
        Znth 12 bs; Znth 13 bs; Znth 14 bs; Znth 15 bs; Znth 16 bs; Znth 17 bs;
        Znth 18 bs; Znth 19 bs; Znth 20 bs; Znth 21 bs; Znth 22 bs; Znth 23 bs;
        Znth 24 bs; Znth 25 bs; Znth 26 bs; Znth 27 bs; Znth 28 bs; Znth 29 bs;
        Znth 30 bs; Znth 31 bs; Znth 32 bs; Znth 33 bs; Znth 34 bs; Znth 35 bs;
        Znth 36 bs; Znth 37 bs; Znth 38 bs; Znth 39 bs; Znth 40 bs; Znth 41 bs;
        Znth 42 bs; Znth 43 bs; Znth 44 bs; Znth 45 bs; Znth 46 bs; Znth 47 bs;
        Znth 48 bs; Znth 49 bs; Znth 50 bs; Znth 51 bs; Znth 52 bs; Znth 53 bs;
        Znth 54 bs; Znth 55 bs; Znth 56 bs; Znth 57 bs; Znth 58 bs; Znth 59 bs;
        Znth 60 bs; Znth 61 bs; Znth 62 bs; Znth 63 bs; Znth 64 bs; Znth 65 bs].
Proof.
  intros bs H.
  do 66 (destruct bs as [|? bs]; [exfalso; rewrite ?Zlength_cons, Zlength_nil in H; lia|]).
  destruct bs; [reflexivity|].
  exfalso. rewrite !Zlength_cons in H. pose proof (Zlength_nonneg bs). lia.
Qed.

(** ** secp521r1_fe_impl_set_b66_mod *)

(** [x | (y << k)] when [x] has at most [k] bits. *)
Lemma lor_shl_add : forall x y k, 0 <= k -> 0 <= x < 2^k -> 0 <= y ->
  Z.lor x (Z.shiftl y k) = x + y * 2^k.
Proof. intros. rewrite shiftl_mul by assumption. apply lor_add_disjoint; assumption. Qed.

(** The two parts of a byte that lies across two limbs. *)
Lemma split_byte : forall b k, 0 <= k -> exists q r,
  Z.shiftr b k = q /\ b mod 2^k = r /\ b = q * 2^k + r /\ 0 <= r < 2^k.
Proof.
  intros b k Hk. exists (b / 2^k), (b mod 2^k).
  assert (0 < 2^k) by (apply Z.pow_pos_nonneg; lia).
  split; [apply shiftr_div; assumption|]. split; [reflexivity|].
  split; [rewrite Z.mul_comm; apply Z.div_mod; lia | apply Z.mod_pos_bound; assumption].
Qed.

Lemma land_3 : forall x, Z.land x 3 = x mod 2^2.
Proof. intro. apply (land_ones x 2). lia. Qed.
Lemma land_15 : forall x, Z.land x 15 = x mod 2^4.
Proof. intro. apply (land_ones x 4). lia. Qed.
Lemma land_63 : forall x, Z.land x 63 = x mod 2^6.
Proof. intro. apply (land_ones x 6). lia. Qed.

(** Splits byte [i] of [bs] at bit [k]: replaces its two parts in the goal by variables. *)
Ltac split_byte_at bs i k :=
  let q := fresh "q" in let r := fresh "r" in
  let Eq := fresh "Eq" in let Er := fresh "Er" in let Eb := fresh "Eb" in let Hr := fresh "Hr" in
  destruct (split_byte (Znth i bs) k ltac:(lia)) as (q & r & Eq & Er & Eb & Hr);
  rewrite ?Eq, ?Er; clear Eq Er.

(** Turns the innermost [x | (y << k)] of the goal into a sum, as long as there is one. *)
Ltac lor_to_add :=
  repeat match goal with
  | |- context [Z.lor ?x (Z.shiftl ?y ?k)] =>
      lazymatch x with
      | context [Z.lor] => fail
      | _ => rewrite (lor_shl_add x y k) by lia
      end
  end.

(** Range facts for the bytes [0] to [n - 1] of [bs]. *)
Ltac pose_bytes Hb n :=
  lazymatch n with
  | O => idtac
  | S ?n' => let i := eval compute in (Z.of_nat n') in
             pose proof (Hb i ltac:(lia)); pose_bytes Hb n'
  end.

(** The limbs that secp521r1_fe_impl_set_b66_mod computes from the bytes, as the symbolic
    execution leaves them, have the value of the bytes. *)
Lemma set_b66_limbs_raw : forall bs, Zlength bs = 66 -> Forall (fun b => 0 <= b < 256) bs ->
  exists l0 l1 l2 l3 l4 l5 l6 l7 l8,
    l0 =
      (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Znth 65 bs)
        (Z.shiftl (Znth 64 bs) 8))
        (Z.shiftl (Znth 63 bs) 16))
        (Z.shiftl (Znth 62 bs) 24))
        (Z.shiftl (Znth 61 bs) 32))
        (Z.shiftl (Znth 60 bs) 40))
        (Z.shiftl (Znth 59 bs) 48))
        (Z.shiftl (Z.land (Znth 58 bs) 3) 56)) /\
    l1 =
      (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.land (Z.shiftr (Znth 58 bs) 2) 63)
        (Z.shiftl (Znth 57 bs) 6))
        (Z.shiftl (Znth 56 bs) 14))
        (Z.shiftl (Znth 55 bs) 22))
        (Z.shiftl (Znth 54 bs) 30))
        (Z.shiftl (Znth 53 bs) 38))
        (Z.shiftl (Znth 52 bs) 46))
        (Z.shiftl (Z.land (Znth 51 bs) 15) 54)) /\
    l2 =
      (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.land (Z.shiftr (Znth 51 bs) 4) 15)
        (Z.shiftl (Znth 50 bs) 4))
        (Z.shiftl (Znth 49 bs) 12))
        (Z.shiftl (Znth 48 bs) 20))
        (Z.shiftl (Znth 47 bs) 28))
        (Z.shiftl (Znth 46 bs) 36))
        (Z.shiftl (Znth 45 bs) 44))
        (Z.shiftl (Z.land (Znth 44 bs) 63) 52)) /\
    l3 =
      (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.land (Z.shiftr (Znth 44 bs) 6) 3)
        (Z.shiftl (Znth 43 bs) 2))
        (Z.shiftl (Znth 42 bs) 10))
        (Z.shiftl (Znth 41 bs) 18))
        (Z.shiftl (Znth 40 bs) 26))
        (Z.shiftl (Znth 39 bs) 34))
        (Z.shiftl (Znth 38 bs) 42))
        (Z.shiftl (Znth 37 bs) 50)) /\
    l4 =
      (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Znth 36 bs)
        (Z.shiftl (Znth 35 bs) 8))
        (Z.shiftl (Znth 34 bs) 16))
        (Z.shiftl (Znth 33 bs) 24))
        (Z.shiftl (Znth 32 bs) 32))
        (Z.shiftl (Znth 31 bs) 40))
        (Z.shiftl (Znth 30 bs) 48))
        (Z.shiftl (Z.land (Znth 29 bs) 3) 56)) /\
    l5 =
      (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.land (Z.shiftr (Znth 29 bs) 2) 63)
        (Z.shiftl (Znth 28 bs) 6))
        (Z.shiftl (Znth 27 bs) 14))
        (Z.shiftl (Znth 26 bs) 22))
        (Z.shiftl (Znth 25 bs) 30))
        (Z.shiftl (Znth 24 bs) 38))
        (Z.shiftl (Znth 23 bs) 46))
        (Z.shiftl (Z.land (Znth 22 bs) 15) 54)) /\
    l6 =
      (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.land (Z.shiftr (Znth 22 bs) 4) 15)
        (Z.shiftl (Znth 21 bs) 4))
        (Z.shiftl (Znth 20 bs) 12))
        (Z.shiftl (Znth 19 bs) 20))
        (Z.shiftl (Znth 18 bs) 28))
        (Z.shiftl (Znth 17 bs) 36))
        (Z.shiftl (Znth 16 bs) 44))
        (Z.shiftl (Z.land (Znth 15 bs) 63) 52)) /\
    l7 =
      (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.land (Z.shiftr (Znth 15 bs) 6) 3)
        (Z.shiftl (Znth 14 bs) 2))
        (Z.shiftl (Znth 13 bs) 10))
        (Z.shiftl (Znth 12 bs) 18))
        (Z.shiftl (Znth 11 bs) 26))
        (Z.shiftl (Znth 10 bs) 34))
        (Z.shiftl (Znth 9 bs) 42))
        (Z.shiftl (Znth 8 bs) 50)) /\
    l8 =
      (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Znth 7 bs)
        (Z.shiftl (Znth 6 bs) 8))
        (Z.shiftl (Znth 5 bs) 16))
        (Z.shiftl (Znth 4 bs) 24))
        (Z.shiftl (Znth 3 bs) 32))
        (Z.shiftl (Znth 2 bs) 40))
        (Z.shiftl (Znth 1 bs) 48))
        (Z.shiftl (Znth 0 bs) 56)) /\
    (0 <= l0 < 2^58 /\ 0 <= l1 < 2^58 /\ 0 <= l2 < 2^58 /\ 0 <= l3 < 2^58 /\ 0 <= l4 < 2^58 /\
     0 <= l5 < 2^58 /\ 0 <= l6 < 2^58 /\ 0 <= l7 < 2^58 /\ 0 <= l8 < 2^64) /\
    feval [l0; l1; l2; l3; l4; l5; l6; l7; l8] = be_val bs.
Proof.
  intros bs L Hbs.
  do 9 eexists. do 9 (split; [reflexivity|]).
  assert (Hb : forall i, 0 <= i < 66 -> 0 <= Znth i bs < 256)
    by (intros i Hi; exact (Forall_Znth _ bs i ltac:(lia) Hbs)).
  pose_bytes Hb 66%nat. clear Hb.
  rewrite ?land_3, ?land_15, ?land_63.
  split_byte_at bs 58 2. split_byte_at bs 51 4. split_byte_at bs 44 6.
  split_byte_at bs 29 2. split_byte_at bs 22 4. split_byte_at bs 15 6.
  rewrite !Z.mod_small by lia.
  lor_to_add.
  split; [lia|].
  remember (be_val bs) as v eqn:Ev. rewrite (list66_eta bs L) in Ev. subst v.
  unfold feval, be_val; cbn [fold_left].
  lia.
Qed.

(** Folding the bits of limb 8 from bit 57 on into limb 0. *)
Lemma set_b66_fold : forall l0 l1 l2 l3 l4 l5 l6 l7 l8,
  0 <= l0 < 2^58 -> 0 <= l1 < 2^58 -> 0 <= l2 < 2^58 -> 0 <= l3 < 2^58 -> 0 <= l4 < 2^58 ->
  0 <= l5 < 2^58 -> 0 <= l6 < 2^58 -> 0 <= l7 < 2^58 -> 0 <= l8 < 2^64 ->
  let r0 := u64_add l0 (Z.shiftr l8 57) in
  let r8 := Z.land l8 144115188075855871 in
  fe_mag 1 [r0; l1; l2; l3; l4; l5; l6; l7; r8] /\
  feq (feval [r0; l1; l2; l3; l4; l5; l6; l7; r8]) (feval [l0; l1; l2; l3; l4; l5; l6; l7; l8]).
Proof.
  intros. subst r0 r8. rewrite land_M57, shiftr_div by lia.
  pose proof (div_pow2_range l8 57 64 ltac:(lia) ltac:(lia)).
  rewrite u64_add_small by lia.
  divmod_pow2 l8 57.
  split.
  - split; [lia|]. do 9 eexists. split; [reflexivity|]. unfold limb_bound, limb8_bound. lia.
  - apply (feq_intro _ _ (- q)). unfold feval, p521. lia.
Qed.

(** The limbs that secp521r1_fe_impl_set_b66_mod computes, as the symbolic execution leaves
    them: before the top bits are folded ([l0] to [l8]), and after ([r0] and [r8] in place of
    [l0] and [l8]). *)
Lemma set_b66_limbs : forall bs, Zlength bs = 66 -> Forall (fun b => 0 <= b < 256) bs ->
  exists l0 l1 l2 l3 l4 l5 l6 l7 l8 r0 r8,
    l0 =
      (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Znth 65 bs)
        (Z.shiftl (Znth 64 bs) 8))
        (Z.shiftl (Znth 63 bs) 16))
        (Z.shiftl (Znth 62 bs) 24))
        (Z.shiftl (Znth 61 bs) 32))
        (Z.shiftl (Znth 60 bs) 40))
        (Z.shiftl (Znth 59 bs) 48))
        (Z.shiftl (Z.land (Znth 58 bs) 3) 56)) /\
    l1 =
      (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.land (Z.shiftr (Znth 58 bs) 2) 63)
        (Z.shiftl (Znth 57 bs) 6))
        (Z.shiftl (Znth 56 bs) 14))
        (Z.shiftl (Znth 55 bs) 22))
        (Z.shiftl (Znth 54 bs) 30))
        (Z.shiftl (Znth 53 bs) 38))
        (Z.shiftl (Znth 52 bs) 46))
        (Z.shiftl (Z.land (Znth 51 bs) 15) 54)) /\
    l2 =
      (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.land (Z.shiftr (Znth 51 bs) 4) 15)
        (Z.shiftl (Znth 50 bs) 4))
        (Z.shiftl (Znth 49 bs) 12))
        (Z.shiftl (Znth 48 bs) 20))
        (Z.shiftl (Znth 47 bs) 28))
        (Z.shiftl (Znth 46 bs) 36))
        (Z.shiftl (Znth 45 bs) 44))
        (Z.shiftl (Z.land (Znth 44 bs) 63) 52)) /\
    l3 =
      (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.land (Z.shiftr (Znth 44 bs) 6) 3)
        (Z.shiftl (Znth 43 bs) 2))
        (Z.shiftl (Znth 42 bs) 10))
        (Z.shiftl (Znth 41 bs) 18))
        (Z.shiftl (Znth 40 bs) 26))
        (Z.shiftl (Znth 39 bs) 34))
        (Z.shiftl (Znth 38 bs) 42))
        (Z.shiftl (Znth 37 bs) 50)) /\
    l4 =
      (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Znth 36 bs)
        (Z.shiftl (Znth 35 bs) 8))
        (Z.shiftl (Znth 34 bs) 16))
        (Z.shiftl (Znth 33 bs) 24))
        (Z.shiftl (Znth 32 bs) 32))
        (Z.shiftl (Znth 31 bs) 40))
        (Z.shiftl (Znth 30 bs) 48))
        (Z.shiftl (Z.land (Znth 29 bs) 3) 56)) /\
    l5 =
      (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.land (Z.shiftr (Znth 29 bs) 2) 63)
        (Z.shiftl (Znth 28 bs) 6))
        (Z.shiftl (Znth 27 bs) 14))
        (Z.shiftl (Znth 26 bs) 22))
        (Z.shiftl (Znth 25 bs) 30))
        (Z.shiftl (Znth 24 bs) 38))
        (Z.shiftl (Znth 23 bs) 46))
        (Z.shiftl (Z.land (Znth 22 bs) 15) 54)) /\
    l6 =
      (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.land (Z.shiftr (Znth 22 bs) 4) 15)
        (Z.shiftl (Znth 21 bs) 4))
        (Z.shiftl (Znth 20 bs) 12))
        (Z.shiftl (Znth 19 bs) 20))
        (Z.shiftl (Znth 18 bs) 28))
        (Z.shiftl (Znth 17 bs) 36))
        (Z.shiftl (Znth 16 bs) 44))
        (Z.shiftl (Z.land (Znth 15 bs) 63) 52)) /\
    l7 =
      (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.land (Z.shiftr (Znth 15 bs) 6) 3)
        (Z.shiftl (Znth 14 bs) 2))
        (Z.shiftl (Znth 13 bs) 10))
        (Z.shiftl (Znth 12 bs) 18))
        (Z.shiftl (Znth 11 bs) 26))
        (Z.shiftl (Znth 10 bs) 34))
        (Z.shiftl (Znth 9 bs) 42))
        (Z.shiftl (Znth 8 bs) 50)) /\
    l8 =
      (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Znth 7 bs)
        (Z.shiftl (Znth 6 bs) 8))
        (Z.shiftl (Znth 5 bs) 16))
        (Z.shiftl (Znth 4 bs) 24))
        (Z.shiftl (Znth 3 bs) 32))
        (Z.shiftl (Znth 2 bs) 40))
        (Z.shiftl (Znth 1 bs) 48))
        (Z.shiftl (Znth 0 bs) 56)) /\
    Forall (fun l => 0 <= l < 2^64) [l0; l1; l2; l3; l4; l5; l6; l7; l8] /\
    r0 = u64_add l0 (Z.shiftr l8 57) /\ r8 = Z.land l8 144115188075855871 /\
    fe_mag 1 [r0; l1; l2; l3; l4; l5; l6; l7; r8] /\
    feq (feval [r0; l1; l2; l3; l4; l5; l6; l7; r8]) (be_val bs).
Proof.
  intros bs L Hbs.
  destruct (set_b66_limbs_raw bs L Hbs)
    as (l0 & l1 & l2 & l3 & l4 & l5 & l6 & l7 & l8 & E0 & E1 & E2 & E3 & E4 & E5 & E6 & E7 & E8
        & Hl & Hv).
  exists l0, l1, l2, l3, l4, l5, l6, l7, l8. do 2 eexists.
  split; [exact E0|]. split; [exact E1|]. split; [exact E2|]. split; [exact E3|].
  split; [exact E4|]. split; [exact E5|]. split; [exact E6|]. split; [exact E7|].
  split; [exact E8|].
  split; [repeat (apply Forall_cons; [lia|]); apply Forall_nil|].
  split; [reflexivity|]. split; [reflexivity|].
  rewrite <- Hv. apply set_b66_fold; lia.
Qed.

(** ** secp521r1_fe_impl_set_b66_limit *)

Lemma land_255_r : forall x, Z.land x 255 = x mod 2^8.
Proof. intro. apply (land_ones x 8). lia. Qed.

Lemma land_byte : forall a b, 0 <= a <= 255 -> 0 <= Z.land a b <= 255.
Proof.
  intros a b Ha.
  assert (E : Z.land a b = (Z.land a b) mod 2^8).
  { rewrite <- land_255_r, (Z.land_comm a b), <- Z.land_assoc, land_255_r, Z.mod_small by lia.
    reflexivity. }
  rewrite E. pose proof (Z.mod_pos_bound (Z.land a b) (2^8) ltac:(lia)). lia.
Qed.

Lemma land_255 : forall a b, 0 <= a <= 255 -> 0 <= b <= 255 ->
  (Z.land a b = 255 <-> a = 255 /\ b = 255).
Proof.
  intros a b Ha Hb. split.
  - intro E.
    assert (Ea : Z.land (Z.land a b) a = Z.land a b)
      by (rewrite (Z.land_comm a b), <- Z.land_assoc, Z.land_diag; reflexivity).
    assert (Eb : Z.land (Z.land a b) b = Z.land a b)
      by (rewrite <- Z.land_assoc, Z.land_diag; reflexivity).
    rewrite E, Z.land_comm, land_255_r, Z.mod_small in Ea, Eb by lia. lia.
  - intros [-> ->]. reflexivity.
Qed.

(** The variable [all] of secp521r1_fe_impl_set_b66_limit is 0xff if and only if all bytes
    are. *)
Lemma fold_land_255 : forall l acc, 0 <= acc <= 255 -> Forall (fun b => 0 <= b < 256) l ->
  0 <= fold_left Z.land l acc <= 255 /\
  (fold_left Z.land l acc = 255 <-> acc = 255 /\ be_val l = 256 ^ Zlength l - 1).
Proof.
  induction l as [|b l IH]; intros acc Hacc Hl.
  - cbn [fold_left]. rewrite Zlength_nil. unfold be_val; cbn. split; [lia|]. intuition.
  - inversion Hl as [|? ? Hb Hl']; subst. cbn [fold_left].
    pose proof (land_byte acc b Hacc) as Hab.
    destruct (IH (Z.land acc b) Hab Hl') as [IH1 IH2].
    split; [exact IH1|]. rewrite IH2, land_255 by lia.
    rewrite be_val_cons, Zlength_cons, Z.pow_succ_r by apply Zlength_nonneg.
    pose proof (be_val_range l Hl').
    assert (0 < 256 ^ Zlength l) by (apply Z.pow_pos_nonneg; [lia | apply Zlength_nonneg]).
    split.
    + intros [[-> ->] ->]. split; [reflexivity | lia].
    + intros [-> E]. assert (b = 255) by nia. subst b. split; [split; reflexivity | lia].
Qed.

(** What secp521r1_fe_impl_set_b66_limit returns: whether the value of the bytes is below p. *)
Lemma b66_limit_flag : forall bs, Zlength bs = 66 -> Forall (fun b => 0 <= b < 256) bs ->
  let all := fold_left Z.land (sublist 1 66 bs) 255 in
  0 <= all <= 255 /\
  (be_val bs <? p521) = negb ((1 <? Znth 0 bs) || ((Znth 0 bs =? 1) && (all =? 255))).
Proof.
  intros bs L Hbs.
  destruct bs as [|b0 tl]; [rewrite Zlength_nil in L; lia|].
  rewrite Zlength_cons in L. inversion Hbs as [|? ? Hb0 Htl]; subst.
  rewrite Znth_0_cons, sublist_1_cons, sublist_same by lia.
  destruct (fold_land_255 tl 255 ltac:(lia) Htl) as [HA HE].
  split; [exact HA|].
  rewrite be_val_cons. pose proof (be_val_range tl Htl) as Hr.
  replace (Zlength tl) with 65 in * by lia.
  unfold p521.
  repeat match goal with
  | |- context [?x <? ?y] => destruct (Z.ltb_spec x y)
  | |- context [?x =? ?y] => destruct (Z.eqb_spec x y)
  end; cbn; first [reflexivity | exfalso; lia].
Qed.

(** ** secp521r1_fe_impl_get_b66 *)

(** The [n] low bytes of [x], most significant first. *)
Fixpoint be_bytes (n : nat) (x : Z) : list Z :=
  match n with
  | O => []
  | S n' => be_bytes n' (x / 256) ++ [x mod 256]
  end.

Lemma Zlength_be_bytes : forall n x, Zlength (be_bytes n x) = Z.of_nat n.
Proof.
  induction n as [|n IH]; intro x; cbn [be_bytes].
  - reflexivity.
  - rewrite Zlength_app, IH, Zlength_cons, Zlength_nil. lia.
Qed.

Lemma be_bytes_range : forall n x, Forall (fun b => 0 <= b < 256) (be_bytes n x).
Proof.
  induction n as [|n IH]; intro x; cbn [be_bytes].
  - apply Forall_nil.
  - apply Forall_app. split; [apply IH|].
    apply Forall_cons; [apply Z.mod_pos_bound; lia | apply Forall_nil].
Qed.

Lemma be_val_be_bytes : forall n x, be_val (be_bytes n x) = x mod 256 ^ Z.of_nat n.
Proof.
  induction n as [|n IH]; intro x; cbn [be_bytes].
  - unfold be_val; cbn. rewrite Z.mod_1_r. reflexivity.
  - rewrite be_val_app, IH. rewrite Nat2Z.inj_succ, Z.pow_succ_r by lia.
    assert (0 < 256 ^ Z.of_nat n) by (apply Z.pow_pos_nonneg; lia).
    rewrite (Z.rem_mul_r x 256 (256 ^ Z.of_nat n)) by lia.
    rewrite Zlength_cons, Zlength_nil. change (Z.succ 0) with 1. rewrite Z.pow_1_r.
    unfold be_val; cbn [fold_left]. lia.
Qed.

(** Byte [i], counted from the least significant one. *)
Lemma Znth_be_bytes : forall n x i, 0 <= i < Z.of_nat n ->
  Znth (Z.of_nat n - 1 - i) (be_bytes n x) = (x / 256 ^ i) mod 256.
Proof.
  induction n as [|n IH]; intros x i Hi; cbn [be_bytes]; [lia|].
  rewrite Nat2Z.inj_succ in *.
  destruct (Z.eq_dec i 0) as [->|Hi0].
  - rewrite Znth_app1 by (rewrite Zlength_be_bytes; lia). rewrite Z.div_1_r. reflexivity.
  - rewrite app_Znth1 by (rewrite Zlength_be_bytes; lia).
    replace (Z.succ (Z.of_nat n) - 1 - i) with (Z.of_nat n - 1 - (i - 1)) by lia.
    rewrite IH by lia.
    replace (256 ^ i) with (256 * 256 ^ (i - 1))
      by (rewrite <- Z.pow_succ_r by lia; f_equal; lia).
    assert (0 < 256 ^ (i - 1)) by (apply Z.pow_pos_nonneg; lia).
    rewrite Z.div_div by lia. reflexivity.
Qed.

(** The 8 bits from bit [K + s] on of a number in radix 2^58, when bit [K] is the first bit of
    the digit [A]: they are in [A], or in [A] and the next digit [B], the lower bits being [L]
    and the higher ones [U]. *)
Lemma window_core : forall L A B U K s,
  0 <= K -> 0 <= s < 58 -> 0 <= L < 2^K -> 0 <= A < 2^58 -> 0 <= B -> 0 <= U ->
  ((L + 2^K * (A + 2^58 * (B + 2^58 * U))) / 2^(K + s)) mod 2^8 =
  (if 50 <? s then Z.lor (Z.shiftr A s) (Z.shiftl B (58 - s)) else Z.shiftr A s) mod 2^8.
Proof.
  intros L A B U K s HK Hs HL HA HB HU.
  assert (0 < 2^K) by (apply Z.pow_pos_nonneg; lia).
  assert (0 < 2^s) by (apply Z.pow_pos_nonneg; lia).
  assert (0 < 2^(58 - s)) by (apply Z.pow_pos_nonneg; lia).
  assert (E58 : 2^58 = 2^(58 - s) * 2^s) by (rewrite <- Z.pow_add_r by lia; f_equal; lia).
  rewrite Z.pow_add_r, <- Z.div_div by lia.
  replace (L + 2^K * (A + 2^58 * (B + 2^58 * U))) with (L + (A + 2^58 * (B + 2^58 * U)) * 2^K)
    by ring.
  rewrite Z.div_add, (Z.div_small L) by lia. cbn [Z.add].
  replace (A + 2^58 * (B + 2^58 * U)) with (A + (B + 2^58 * U) * 2^(58 - s) * 2^s)
    by (rewrite E58; ring).
  rewrite Z.div_add by lia. rewrite shiftr_div by lia.
  pose proof (div_pow2_range A s 58 ltac:(lia) ltac:(lia)) as Hx.
  destruct (Z.ltb_spec 50 s) as [Hs'|Hs'].
  - rewrite lor_shl_add by lia.
    replace (A / 2^s + (B + 2^58 * U) * 2^(58 - s))
      with (A / 2^s + B * 2^(58 - s) + U * 2^(50 + (58 - s)) * 2^8).
    + apply Z.mod_add. lia.
    + replace (2^(50 + (58 - s))) with (2^50 * 2^(58 - s)) by (rewrite <- Z.pow_add_r by lia; reflexivity).
      ring.
  - replace ((B + 2^58 * U) * 2^(58 - s)) with ((B + 2^58 * U) * 2^(50 - s) * 2^8).
    + apply Z.mod_add. lia.
    + replace (2^(58 - s)) with (2^(50 - s) * 2^8)
        by (rewrite <- Z.pow_add_r by lia; f_equal; lia).
      ring.
Qed.

(** [window_core] for the number [N] of the goal [(N / 2^(_ + s)) mod _ = _]. *)
Ltac window_case K L A B U :=
  lazymatch goal with
  | |- (?N / 2^(?K' + ?s)) mod _ = _ =>
      change (K' + s) with (K + s);
      replace N with (L + 2^K * (A + 2^58 * (B + 2^58 * U))) by lia;
      rewrite (window_core L A B U K s) by lia;
      destruct (50 <? s); rewrite ?Z.shiftl_0_l, ?Z.lor_0_r; reflexivity
  end.

(** The byte that an iteration of the loop of secp521r1_fe_impl_get_b66 computes. *)
Lemma get_b66_byte : forall l i, fe_norm l -> 0 <= i < 66 ->
  let limb := 8 * i / 58 in
  let shift := (8 * i) mod 58 in
  0 <= limb <= 8 /\ 0 <= shift < 58 /\
  (feval l / 256 ^ i) mod 256 =
  (if (50 <? shift) && (limb <? 8)
   then Z.lor (Z.shiftr (Znth limb l) shift) (Z.shiftl (Znth (limb + 1) l) (58 - shift))
   else Z.shiftr (Znth limb l) shift) mod 256.
Proof.
  intros l i Hl Hi limb shift.
  destruct (fe_norm_limbs l Hl) as (a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & -> & H).
  pose proof (Z.div_mod (8 * i) 58 ltac:(lia)) as E.
  pose proof (Z.mod_pos_bound (8 * i) 58 ltac:(lia)) as Hs.
  fold limb shift in E, Hs.
  assert (Hlimb : 0 <= limb <= 8) by lia.
  split; [exact Hlimb|]. split; [exact Hs|].
  replace (256 ^ i) with (2 ^ (58 * limb + shift))
    by (rewrite <- E, Z.pow_mul_r by lia; reflexivity).
  clearbody limb shift. clear E Hi i.
  change 256 with (2^8).
  assert (C : limb = 0 \/ limb = 1 \/ limb = 2 \/ limb = 3 \/ limb = 4 \/ limb = 5 \/ limb = 6
              \/ limb = 7 \/ limb = 8) by lia.
  unfold feval.
  destruct C as [->|[->|[->|[->|[->|[->|[->|[->| ->]]]]]]]];
    match goal with
    | |- context [Znth ?j ?l] =>
        let a := eval cbv in (Znth j l) in
        let b := eval cbv in (Znth (j + 1) l) in
        change (Znth j l) with a; change (Znth (j + 1) l) with b
    end.
  - window_case 0 0 a0 a1
      (a2 + 2^58 * a3 + 2^116 * a4 + 2^174 * a5 + 2^232 * a6 + 2^290 * a7 + 2^348 * a8).
  - window_case 58 a0 a1 a2 (a3 + 2^58 * a4 + 2^116 * a5 + 2^174 * a6 + 2^232 * a7 + 2^290 * a8).
  - window_case 116 (a0 + 2^58 * a1) a2 a3
      (a4 + 2^58 * a5 + 2^116 * a6 + 2^174 * a7 + 2^232 * a8).
  - window_case 174 (a0 + 2^58 * a1 + 2^116 * a2) a3 a4
      (a5 + 2^58 * a6 + 2^116 * a7 + 2^174 * a8).
  - window_case 232 (a0 + 2^58 * a1 + 2^116 * a2 + 2^174 * a3) a4 a5
      (a6 + 2^58 * a7 + 2^116 * a8).
  - window_case 290 (a0 + 2^58 * a1 + 2^116 * a2 + 2^174 * a3 + 2^232 * a4) a5 a6
      (a7 + 2^58 * a8).
  - window_case 348 (a0 + 2^58 * a1 + 2^116 * a2 + 2^174 * a3 + 2^232 * a4 + 2^290 * a5) a6 a7 a8.
  - window_case 406
      (a0 + 2^58 * a1 + 2^116 * a2 + 2^174 * a3 + 2^232 * a4 + 2^290 * a5 + 2^348 * a6) a7 a8 0.
  - window_case 464
      (a0 + 2^58 * a1 + 2^116 * a2 + 2^174 * a3 + 2^232 * a4 + 2^290 * a5 + 2^348 * a6
       + 2^406 * a7) a8 0 0.
Qed.

(** The bytes that secp521r1_fe_impl_get_b66 writes for the limbs [l]. *)
Definition b66_bytes (l : list Z) : list Z := be_bytes 66 (feval l).

Lemma b66_bytes_spec : forall l, fe_norm l ->
  Zlength (b66_bytes l) = 66 /\ Forall (fun b => 0 <= b < 256) (b66_bytes l) /\
  be_val (b66_bytes l) = feval l.
Proof.
  intros l Hl. unfold b66_bytes.
  split; [apply Zlength_be_bytes|]. split; [apply be_bytes_range|].
  rewrite be_val_be_bytes. apply Z.mod_small.
  pose proof (fe_norm_range l Hl). unfold p521 in *.
  change (256 ^ Z.of_nat 66) with (2^528). lia.
Qed.

(** Byte [65 - i] is the one that iteration [i] computes. *)
Lemma b66_bytes_Znth : forall l i, fe_norm l -> 0 <= i < 66 ->
  Znth (65 - i) (b66_bytes l) =
  (if (50 <? (8 * i) mod 58) && (8 * i / 58 <? 8)
   then Z.lor (Z.shiftr (Znth (8 * i / 58) l) ((8 * i) mod 58))
              (Z.shiftl (Znth (8 * i / 58 + 1) l) (58 - (8 * i) mod 58))
   else Z.shiftr (Znth (8 * i / 58) l) ((8 * i) mod 58)) mod 256.
Proof.
  intros l i Hl Hi. unfold b66_bytes.
  change (65 - i) with (Z.of_nat 66 - 1 - i). rewrite Znth_be_bytes by (simpl; lia).
  apply (get_b66_byte l i Hl Hi).
Qed.
