(** secp521r1_scalar_set_b66 and secp521r1_scalar_get_b66 on bytes and limbs: the limbs of 66
    bytes, the fold of the bits from bit 521 on, and the bytes of the limbs. Mathematics only. *)
From Stdlib Require Import ZArith List Lia Bool.
Require Import VST.zlist.sublist.
Require VST.zlist.list_solver.
Require Import fv521.Word fv521.Fe fv521.word_lemmas fv521.Sc fv521.conv_b66_lemmas.
Import ListNotations.
Local Open Scope Z_scope.

(** ** Limbs *)

Lemma limbs_val_app_Zl : forall l1 l2,
  limbs_val (l1 ++ l2) = limbs_val l1 + 2^(64 * Zlength l1) * limbs_val l2.
Proof. intros. rewrite Zlength_correct. apply limbs_val_app. Qed.

Lemma limbs_val_range_Zl : forall l, Forall (fun a => 0 <= a < 2^64) l ->
  0 <= limbs_val l < 2^(64 * Zlength l).
Proof. intros l Hl. rewrite Zlength_correct. apply limbs_val_range. exact Hl. Qed.

(** The value of the first [i + 1] limbs. *)
Lemma limbs_val_sublist_succ : forall l i, 0 <= i < Zlength l ->
  limbs_val (sublist 0 (i + 1) l) = limbs_val (sublist 0 i l) + 2^(64 * i) * Znth i l.
Proof.
  intros l i Hi. rewrite (sublist_split 0 i (i + 1)) by lia. rewrite sublist_len_1 by lia.
  rewrite limbs_val_app_Zl, Zlength_sublist by lia. cbn [limbs_val].
  replace (i - 0) with i by lia. ring.
Qed.

Lemma list9_eta : forall l : list Z, Zlength l = 9 ->
  l = [Znth 0 l; Znth 1 l; Znth 2 l; Znth 3 l; Znth 4 l; Znth 5 l; Znth 6 l; Znth 7 l; Znth 8 l].
Proof.
  intros l H.
  do 9 (destruct l as [|? l]; [exfalso; rewrite ?Zlength_cons, Zlength_nil in H; lia|]).
  destruct l; [reflexivity|].
  exfalso. rewrite !Zlength_cons in H. pose proof (Zlength_nonneg l). lia.
Qed.

(** ** The limbs of 66 bytes *)

(** What secp521r1_scalar_set_b66 reads: eight limbs of eight bytes, and a limb of two. *)
Definition b66_limbs (bs : list Z) : list Z :=
  [be_val (sublist 58 66 bs); be_val (sublist 50 58 bs); be_val (sublist 42 50 bs);
   be_val (sublist 34 42 bs); be_val (sublist 26 34 bs); be_val (sublist 18 26 bs);
   be_val (sublist 10 18 bs); be_val (sublist 2 10 bs); be_val (sublist 0 2 bs)].

Lemma b66_limbs_Zlength : forall bs, Zlength (b66_limbs bs) = 9.
Proof. reflexivity. Qed.

Lemma b66_limbs_Znth : forall bs i, 0 <= i < 8 ->
  Znth i (b66_limbs bs) = be_val (sublist (58 - 8 * i) (58 - 8 * i + 8) bs).
Proof.
  intros bs i Hi.
  assert (C : i = 0 \/ i = 1 \/ i = 2 \/ i = 3 \/ i = 4 \/ i = 5 \/ i = 6 \/ i = 7) by lia.
  destruct C as [->|[->|[->|[->|[->|[->|[->| ->]]]]]]]; reflexivity.
Qed.

(** The limb of the first two bytes, as the C code computes it. *)
Lemma b66_limbs_top : forall bs, Zlength bs = 66 -> Forall (fun b => 0 <= b < 256) bs ->
  Znth 8 (b66_limbs bs) = Z.lor (Z.shiftl (Znth 0 bs) 8) (Znth 1 bs).
Proof.
  intros bs L Hbs. change (Znth 8 (b66_limbs bs)) with (be_val (sublist 0 2 bs)).
  rewrite (sublist_split 0 1 2), (sublist_len_1 0), (sublist_len_1 1) by lia.
  pose proof (Forall_Znth _ bs 0 ltac:(lia) Hbs) as H0.
  pose proof (Forall_Znth _ bs 1 ltac:(lia) Hbs) as H1.
  cbn beta in H0, H1.
  rewrite Z.lor_comm, lor_shl_add by lia.
  unfold be_val. cbn [app fold_left]. lia.
Qed.

Lemma b66_limbs_range : forall bs, Zlength bs = 66 -> Forall (fun b => 0 <= b < 256) bs ->
  Forall (fun a => 0 <= a < 2^64) (b66_limbs bs) /\ 0 <= Znth 8 (b66_limbs bs) < 2^16.
Proof.
  intros bs L Hbs.
  assert (R : forall lo hi, 0 <= lo <= hi -> hi <= 66 ->
              0 <= be_val (sublist lo hi bs) < 256 ^ (hi - lo)).
  { intros lo hi H1 H2. rewrite <- (Zlength_sublist lo hi bs) by lia.
    apply be_val_range. apply Forall_sublist. exact Hbs. }
  split.
  - unfold b66_limbs.
    repeat (apply Forall_cons;
            [match goal with |- _ <= be_val (sublist ?lo ?hi _) < _ =>
               pose proof (R lo hi ltac:(lia) ltac:(lia)); lia end|]).
    apply Forall_nil.
  - change (Znth 8 (b66_limbs bs)) with (be_val (sublist 0 2 bs)).
    pose proof (R 0 2 ltac:(lia) ltac:(lia)). lia.
Qed.

Lemma b66_limbs_val : forall bs, Zlength bs = 66 -> limbs_val (b66_limbs bs) = be_val bs.
Proof.
  intros bs L.
  assert (E : sublist 0 2 bs ++ sublist 2 10 bs ++ sublist 10 18 bs ++ sublist 18 26 bs ++
              sublist 26 34 bs ++ sublist 34 42 bs ++ sublist 42 50 bs ++ sublist 50 58 bs ++
              sublist 58 66 bs = bs).
  { rewrite !sublist_rejoin by lia. apply sublist_same; lia. }
  rewrite <- E at 2.
  rewrite !be_val_app, !Zlength_app, !Zlength_sublist by lia.
  unfold b66_limbs. cbn [limbs_val].
  generalize (be_val (sublist 0 2 bs)) (be_val (sublist 2 10 bs)) (be_val (sublist 10 18 bs))
             (be_val (sublist 18 26 bs)) (be_val (sublist 26 34 bs)) (be_val (sublist 34 42 bs))
             (be_val (sublist 42 50 bs)) (be_val (sublist 50 58 bs)) (be_val (sublist 58 66 bs)).
  intros.
  repeat match goal with |- context [256 ^ ?e] =>
    let v := eval vm_compute in (256 ^ e) in change (256 ^ e) with v
  end.
  lia.
Qed.

Lemma be_val_66_range : forall bs, Zlength bs = 66 -> Forall (fun b => 0 <= b < 256) bs ->
  0 <= be_val bs < 2^528.
Proof.
  intros bs L Hbs. pose proof (be_val_range bs Hbs) as H. rewrite L in H.
  change (256 ^ 66) with (2^528) in H. exact H.
Qed.

(** ** The bits from bit 521 on *)

(** [high = r->d[8] >> 9; r->d[8] &= 0x1FF]. *)
Lemma top_split : forall l, Zlength l = 9 -> Forall (fun a => 0 <= a < 2^64) l ->
  limbs_val (upd_Znth 8 l (Z.land (Znth 8 l) 511)) = limbs_val l mod 2^521 /\
  Z.shiftr (Znth 8 l) 9 = limbs_val l / 2^521.
Proof.
  intros l L Hl.
  rewrite (list9_eta l L) in Hl |- *.
  generalize dependent (Znth 0 l). intro a0. generalize dependent (Znth 1 l). intro a1.
  generalize dependent (Znth 2 l). intro a2. generalize dependent (Znth 3 l). intro a3.
  generalize dependent (Znth 4 l). intro a4. generalize dependent (Znth 5 l). intro a5.
  generalize dependent (Znth 6 l). intro a6. generalize dependent (Znth 7 l). intro a7.
  generalize dependent (Znth 8 l). intro a8. intro Hl. clear l L.
  repeat match goal with
  | H : Forall _ (_ :: _) |- _ => apply Forall_cons_iff in H; destruct H as [? H]
  end.
  change (Znth 8 [a0; a1; a2; a3; a4; a5; a6; a7; a8]) with a8.
  change (upd_Znth 8 [a0; a1; a2; a3; a4; a5; a6; a7; a8] (Z.land a8 511))
    with [a0; a1; a2; a3; a4; a5; a6; a7; Z.land a8 511].
  rewrite (land_ones a8 9 ltac:(lia) : Z.land a8 511 = _), shiftr_div by lia.
  pose proof (Z.div_mod a8 (2^9) ltac:(lia)) as E.
  pose proof (Z.mod_pos_bound a8 (2^9) ltac:(lia)) as Hr.
  assert (Hq : 0 <= a8 / 2^9) by (apply Z.div_pos; lia).
  set (q := a8 / 2^9) in *. set (r := a8 mod 2^9) in *.
  cbn [limbs_val].
  split.
  - apply Z.mod_unique_pos with q; lia.
  - apply Z.div_unique_pos with
      (a0 + 2^64 * (a1 + 2^64 * (a2 + 2^64 * (a3 + 2^64 * (a4 + 2^64 * (a5 + 2^64 *
        (a6 + 2^64 * (a7 + 2^64 * (r + 2^64 * 0))))))))); lia.
Qed.

Lemma top_split_range : forall l, Zlength l = 9 -> Forall (fun a => 0 <= a < 2^64) l ->
  Zlength (upd_Znth 8 l (Z.land (Znth 8 l) 511)) = 9 /\
  Forall (fun a => 0 <= a < 2^64) (upd_Znth 8 l (Z.land (Znth 8 l) 511)) /\
  0 <= Z.shiftr (Znth 8 l) 9 < 2^64.
Proof.
  intros l L Hl.
  assert (H8 : 0 <= Znth 8 l < 2^64) by (apply (Forall_Znth _ l 8 ltac:(lia) Hl)).
  split; [rewrite upd_Znth_Zlength by lia; exact L|].
  split.
  - apply Forall_upd_Znth; [exact Hl|].
    rewrite (land_ones (Znth 8 l) 9 ltac:(lia) : Z.land (Znth 8 l) 511 = _).
    pose proof (Z.mod_pos_bound (Znth 8 l) (2^9) ltac:(lia)). lia.
  - rewrite shiftr_div by lia.
    split; [apply Z.div_pos; lia | apply Z.div_lt_upper_bound; lia].
Qed.

(** One conditional subtraction of n after the fold gives the remainder modulo n. *)
Lemma fold_mod_n : forall v w, 0 <= v < 2^528 ->
  w = v mod 2^521 + (v / 2^521) * sc_c ->
  0 <= w < 2^576 /\ w - (if n521 <=? w then n521 else 0) = v mod n521.
Proof.
  intros v w Hv Ew.
  pose proof n521_range as Hn. pose proof sc_c_range as Hc. pose proof n521_eq as En.
  pose proof (Z.div_mod v (2^521) ltac:(lia)) as E.
  pose proof (Z.mod_pos_bound v (2^521) ltac:(lia)) as Hlo.
  assert (Hh : 0 <= v / 2^521 < 2^7).
  { split; [apply Z.div_pos; lia | apply Z.div_lt_upper_bound; lia]. }
  set (lo := v mod 2^521) in *. set (h := v / 2^521) in *.
  assert (Hp : 0 <= h * sc_c <= (2^7 - 1) * 2^259) by (split; [nia | apply Z.mul_le_mono_nonneg; lia]).
  assert (Hw : 0 <= w < 2 * n521) by lia.
  assert (Ev : v = w + h * n521) by (rewrite En; lia).
  split; [lia|].
  destruct (Z.leb_spec n521 w).
  - apply Z.mod_unique_pos with (h + 1); lia.
  - apply Z.mod_unique_pos with h; lia.
Qed.

(** ** The fold: the carry chain of secp521r1_scalar_set_b66 *)

(** After [i] iterations: the limbs [lr] and the carry [t], for the limbs [l] at the start. *)
Definition fold_inv (l : list Z) (high i : Z) (lr : list Z) (t : Z) : Prop :=
  Zlength lr = 9 /\ Forall (fun a => 0 <= a < 2^64) lr /\
  sublist i 9 lr = sublist i 9 l /\
  0 <= t < 2^64 /\
  limbs_val (sublist 0 i lr) + 2^(64 * i) * t =
  limbs_val (sublist 0 i l) + high * limbs_val (sublist 0 (Z.min i 5) sc_order_c_limbs).

Lemma fold_inv_init : forall l high, Zlength l = 9 -> Forall (fun a => 0 <= a < 2^64) l ->
  fold_inv l high 0 l 0.
Proof.
  intros l high L Hl. unfold fold_inv. repeat split; try assumption; try lia.
  rewrite !sublist_nil. cbn. lia.
Qed.

Lemma fold_inv_Zlength : forall l high i lr t, fold_inv l high i lr t -> Zlength lr = 9.
Proof. intros l high i lr t H. apply H. Qed.

Lemma fold_inv_range : forall l high i lr t, fold_inv l high i lr t ->
  Forall (fun a => 0 <= a < 2^64) lr.
Proof. intros l high i lr t H. apply H. Qed.

Lemma sc_order_c_limbs_Znth : forall i, 0 <= i < 5 -> 0 <= Znth i sc_order_c_limbs < 2^64.
Proof.
  intros i Hi. assert (C : i = 0 \/ i = 1 \/ i = 2 \/ i = 3 \/ i = 4) by lia.
  destruct C as [->|[->|[->|[->| ->]]]];
    match goal with |- context [Znth ?i ?l] =>
      let v := eval vm_compute in (Znth i l) in change (Znth i l) with v
    end; lia.
Qed.

Lemma fold_inv_step : forall l high i lr t,
  Zlength l = 9 -> 0 <= high < 2^64 -> 0 <= i < 9 ->
  fold_inv l high i lr t ->
  let t1 := u128_accum_u64 t (Znth i lr) in
  let t2 := if i <? 5 then u128_accum_mul t1 high (Znth i sc_order_c_limbs) else t1 in
  fold_inv l high (i + 1) (upd_Znth i lr (u128_to_u64 t2)) (u128_rshift t2 64).
Proof.
  intros l high i lr t L Hh Hi (Llr & Hlr & Hs & Ht & Hv) t1 t2.
  assert (Ha : 0 <= Znth i lr < 2^64) by (apply (Forall_Znth _ lr i ltac:(lia) Hlr)).
  assert (Ea : Znth i lr = Znth i l).
  { pose proof (Znth_sublist i 0 9 lr ltac:(lia) ltac:(lia)) as E1.
    pose proof (Znth_sublist i 0 9 l ltac:(lia) ltac:(lia)) as E2.
    rewrite Z.add_0_l in E1, E2. rewrite <- E1, <- E2, Hs. reflexivity. }
  set (ci := if i <? 5 then Znth i sc_order_c_limbs else 0).
  assert (Hci : 0 <= ci < 2^64).
  { subst ci. destruct (Z.ltb_spec i 5); [apply sc_order_c_limbs_Znth; lia | lia]. }
  assert (Hp : 0 <= high * ci <= (2^64 - 1) * (2^64 - 1))
    by (split; [nia | apply Z.mul_le_mono_nonneg; lia]).
  assert (Et2 : t2 = t + Znth i lr + high * ci).
  { subst t2 t1 ci. unfold u128_accum_u64, u128_accum_mul.
    destruct (Z.ltb_spec i 5).
    - rewrite (Z.mod_small (t + Znth i lr)) by lia. apply Z.mod_small. lia.
    - rewrite Z.mod_small by lia. lia. }
  clearbody t2. clear t1.
  assert (Ht2 : 0 <= t2 < 2^128) by lia.
  unfold u128_to_u64, u128_rshift.
  pose proof (Z.div_mod t2 (2^64) ltac:(lia)) as Edm.
  pose proof (Z.mod_pos_bound t2 (2^64) ltac:(lia)) as Hm.
  assert (Hd : 0 <= t2 / 2^64 < 2^64).
  { split; [apply Z.div_pos; lia | apply Z.div_lt_upper_bound; lia]. }
  unfold fold_inv.
  split; [rewrite upd_Znth_Zlength by lia; exact Llr|].
  split; [apply Forall_upd_Znth; [exact Hlr | exact Hm]|].
  split.
  { rewrite sublist_upd_Znth_r by lia.
    replace (sublist (i + 1) 9 lr) with (sublist 1 (9 - i) (sublist i 9 lr))
      by (rewrite sublist_sublist by lia; f_equal; lia).
    replace (sublist (i + 1) 9 l) with (sublist 1 (9 - i) (sublist i 9 l))
      by (rewrite sublist_sublist by lia; f_equal; lia).
    rewrite Hs. reflexivity. }
  split; [exact Hd|].
  rewrite limbs_val_sublist_succ by (rewrite upd_Znth_Zlength by lia; lia).
  rewrite sublist_upd_Znth_l, upd_Znth_same by lia.
  rewrite (limbs_val_sublist_succ l) by lia.
  assert (Ec : limbs_val (sublist 0 (Z.min (i + 1) 5) sc_order_c_limbs) =
               limbs_val (sublist 0 (Z.min i 5) sc_order_c_limbs) + 2^(64 * i) * ci).
  { subst ci. destruct (Z.ltb_spec i 5).
    - rewrite !Z.min_l by lia. apply limbs_val_sublist_succ.
      change (Zlength sc_order_c_limbs) with 5. lia.
    - rewrite !Z.min_r by lia. lia. }
  rewrite Ec, <- Ea.
  replace (64 * (i + 1)) with (64 * i + 64) by lia. rewrite Z.pow_add_r by lia.
  set (P := 2^(64 * i)) in *.
  set (A := limbs_val (sublist 0 i lr)) in *. set (B := limbs_val (sublist 0 i l)) in *.
  set (C := limbs_val (sublist 0 (Z.min i 5) sc_order_c_limbs)) in *.
  transitivity (A + P * t + P * (2^64 * (t2 / 2^64) + t2 mod 2^64 - t)); [ring|].
  rewrite <- Edm, Hv, Et2. ring.
Qed.

(** After the nine iterations the limbs are the folded number, and the carry is 0. *)
Lemma fold_inv_final : forall l high lr t,
  Zlength l = 9 -> fold_inv l high 9 lr t ->
  0 <= limbs_val l + high * sc_c < 2^576 ->
  limbs_val lr = limbs_val l + high * sc_c.
Proof.
  intros l high lr t L (Llr & Hlr & _ & Ht & Hv) Hb.
  rewrite !sublist_same in Hv by lia.
  change (sublist 0 (Z.min 9 5) sc_order_c_limbs) with sc_order_c_limbs in Hv.
  change (limbs_val sc_order_c_limbs) with sc_c in Hv.
  pose proof (limbs_val_range_Zl lr Hlr) as Hr. rewrite Llr in Hr.
  change (64 * 9) with 576 in *. lia.
Qed.

(** What the fold of secp521r1_scalar_set_b66 leaves in r, for the bytes [bs]: one conditional
    subtraction of n gives the number of the bytes modulo n. *)
Lemma set_b66_fold : forall bs lr t,
  Zlength bs = 66 -> Forall (fun b => 0 <= b < 256) bs ->
  fold_inv (upd_Znth 8 (b66_limbs bs) (Z.land (Znth 8 (b66_limbs bs)) 511))
           (Z.shiftr (Znth 8 (b66_limbs bs)) 9) 9 lr t ->
  limbs_val lr - (if n521 <=? limbs_val lr then n521 else 0) = be_val bs mod n521.
Proof.
  intros bs lr t L Hbs Hinv.
  destruct (b66_limbs_range bs L Hbs) as [Hl _].
  destruct (top_split (b66_limbs bs) (b66_limbs_Zlength bs) Hl) as [Elow Ehigh].
  rewrite Ehigh in Hinv. rewrite (b66_limbs_val bs L) in Elow, Ehigh, Hinv.
  pose proof (be_val_66_range bs L Hbs) as Hv.
  destruct (fold_mod_n (be_val bs) _ Hv eq_refl) as [Hw Hmod].
  rewrite <- Hmod.
  assert (E : limbs_val lr = be_val bs mod 2^521 + be_val bs / 2^521 * sc_c).
  { rewrite <- Elow. apply (fold_inv_final _ _ lr t).
    - rewrite upd_Znth_Zlength; rewrite b66_limbs_Zlength; lia.
    - exact Hinv.
    - rewrite Elow. exact Hw. }
  rewrite E. reflexivity.
Qed.

(** What secp521r1_scalar_set_b66_seckey returns: [!overflow & !is_zero]. *)
Lemma seckey_flag : forall v, 0 <= v ->
  (0 <? v) && (v <? n521) = negb (n521 <=? v) && negb (v mod n521 =? 0).
Proof.
  intros v Hv. pose proof n521_pos.
  destruct (Z.leb_spec n521 v) as [H1|H1].
  - rewrite (proj2 (Z.ltb_ge v n521)) by lia. cbn [negb andb]. apply andb_false_r.
  - rewrite (proj2 (Z.ltb_lt v n521)), Z.mod_small by lia. cbn [negb andb]. rewrite andb_true_r.
    destruct (Z.ltb_spec 0 v); destruct (Z.eqb_spec v 0); try lia; reflexivity.
Qed.

(** ** The bytes of the limbs: secp521r1_scalar_get_b66 *)

(** Byte [j] of limb [i] of [x] is byte [8 i + j] of [x]. *)
Lemma byte_of_limb : forall x i j, 0 <= i -> 0 <= j < 8 ->
  (((x / 2^(64 * i)) mod 2^64) / 256 ^ j) mod 256 = (x / 256 ^ (8 * i + j)) mod 256.
Proof.
  intros x i j Hi Hj.
  assert (Hp : 0 < 2^(64 * i)) by (apply Z.pow_pos_nonneg; lia).
  assert (Hq : 0 < 256 ^ j) by (apply Z.pow_pos_nonneg; lia).
  assert (Hm : 0 < 256 ^ (8 - j)) by (apply Z.pow_pos_nonneg; lia).
  replace (256 ^ (8 * i + j)) with (2^(64 * i) * 256 ^ j).
  2:{ rewrite Z.pow_add_r by lia. f_equal.
      change 256 with (2^8). rewrite <- Z.pow_mul_r by lia. f_equal. lia. }
  rewrite <- Z.div_div by lia.
  set (y := x / 2^(64 * i)).
  replace (2^64) with (256 ^ j * 256 ^ (8 - j))
    by (rewrite <- Z.pow_add_r by lia; replace (j + (8 - j)) with 8 by lia; reflexivity).
  rewrite Z.rem_mul_r by lia.
  rewrite (Z.mul_comm (256 ^ j)), Z.div_add by lia.
  rewrite (Z.div_small (y mod 256 ^ j)) by (apply Z.mod_pos_bound; lia).
  rewrite Z.add_0_l.
  apply Z.mod_mod_divide.
  exists (256 ^ (7 - j)).
  replace (8 - j) with (Z.succ (7 - j)) by lia. rewrite Z.pow_succ_r by lia. ring.
Qed.

(** The eight bytes that secp256k1_write_be64 writes for limb [i]. *)
Lemma be_bytes8_limb : forall x i, 0 <= i < 8 ->
  be_bytes 8 ((x / 2^(64 * i)) mod 2^64) = sublist (58 - 8 * i) (58 - 8 * i + 8) (be_bytes 66 x).
Proof.
  intros x i Hi.
  pose proof (Zlength_be_bytes 8 ((x / 2^(64 * i)) mod 2^64)) as L8.
  pose proof (Zlength_be_bytes 66 x) as L66.
  change (Z.of_nat 8) with 8 in L8. change (Z.of_nat 66) with 66 in L66.
  apply VST.zlist.list_solver.Znth_eq_ext.
  - rewrite Zlength_sublist by lia. lia.
  - intros k Hk. rewrite L8 in Hk.
    rewrite Znth_sublist by lia.
    replace k with (Z.of_nat 8 - 1 - (7 - k)) at 1 by (change (Z.of_nat 8) with 8; lia).
    rewrite Znth_be_bytes by (change (Z.of_nat 8) with 8; lia).
    replace (k + (58 - 8 * i)) with (Z.of_nat 66 - 1 - (8 * i + (7 - k)))
      by (change (Z.of_nat 66) with 66; lia).
    rewrite Znth_be_bytes by (change (Z.of_nat 66) with 66; lia).
    apply byte_of_limb; lia.
Qed.

(** The two bytes of limb 8. *)
Lemma be_bytes66_top : forall x,
  sublist 0 2 (be_bytes 66 x) =
  [Z.shiftr ((x / 2^(64 * 8)) mod 2^64) 8 mod 256; ((x / 2^(64 * 8)) mod 2^64) mod 256].
Proof.
  intro x.
  pose proof (Zlength_be_bytes 66 x) as L66. change (Z.of_nat 66) with 66 in L66.
  rewrite (sublist_split 0 1 2), (sublist_len_1 0), (sublist_len_1 1) by lia.
  pose proof (Znth_be_bytes 66 x 65 ltac:(change (Z.of_nat 66) with 66; lia)) as E0.
  pose proof (Znth_be_bytes 66 x 64 ltac:(change (Z.of_nat 66) with 66; lia)) as E1.
  change (Z.of_nat 66 - 1 - 65) with 0 in E0. change (Z.of_nat 66 - 1 - 64) with 1 in E1.
  rewrite E0, E1. cbn [app].
  rewrite shiftr_div by lia.
  pose proof (byte_of_limb x 8 1 ltac:(lia) ltac:(lia)) as H1.
  pose proof (byte_of_limb x 8 0 ltac:(lia) ltac:(lia)) as H0.
  change (256 ^ 1) with (2^8) in H1. change (256 ^ 0) with 1 in H0. rewrite Z.div_1_r in H0.
  change (8 * 8 + 1) with 65 in H1. change (8 * 8 + 0) with 64 in H0.
  rewrite H1, H0. reflexivity.
Qed.
