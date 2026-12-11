(** Arithmetic of secp521r1_scalar_mul_512 (src/secp521r1/scalar_9x64_impl.h): the schoolbook
    multiplication of two numbers of nine limbs, row by row. *)
From Stdlib Require Import ZArith List Lia.
Require Import VST.zlist.sublist.
Require Import fv521.Word fv521.Sc fv521.word_lemmas.
Import ListNotations.
Local Open Scope Z_scope.

(** ** Values of lists of limbs *)

Lemma limbs_val_app_len : forall l1 l2,
  limbs_val (l1 ++ l2) = limbs_val l1 + 2^(64 * Zlength l1) * limbs_val l2.
Proof. intros. rewrite Zlength_correct. apply limbs_val_app. Qed.

Lemma pow64_add : forall a b, 0 <= a -> 0 <= b -> 2^(64 * (a + b)) = 2^(64 * a) * 2^(64 * b).
Proof. intros. rewrite Z.mul_add_distr_l, Z.pow_add_r by lia. reflexivity. Qed.

Lemma pow64_succ : forall a, 0 <= a -> 2^(64 * (a + 1)) = 2^(64 * a) * 2^64.
Proof. intros. apply pow64_add; lia. Qed.

Lemma limbs_val_single : forall a, limbs_val [a] = a.
Proof. intro. cbn [limbs_val]. lia. Qed.

(** The limbs split at limb [k]. *)
Lemma limbs_val_split : forall l k, 0 <= k < Zlength l ->
  limbs_val l = limbs_val (sublist 0 k l) + 2^(64 * k) * Znth k l
                + 2^(64 * (k + 1)) * limbs_val (sublist (k + 1) (Zlength l) l).
Proof.
  intros l k Hk.
  assert (Hl : l = sublist 0 k l ++ [Znth k l] ++ sublist (k + 1) (Zlength l) l).
  { cbn [app]. rewrite <- sublist_next by lia. rewrite <- sublist_split by lia.
    symmetry. apply sublist_same; reflexivity. }
  rewrite Hl at 1. rewrite !limbs_val_app_len, limbs_val_single.
  rewrite Zlength_sublist by lia. change (Zlength [Znth k l]) with 1.
  rewrite pow64_succ by lia. replace (k - 0) with k by lia. change (2^(64 * 1)) with (2^64).
  ring.
Qed.

Lemma upd_Znth_split : forall (l : list Z) k v, 0 <= k < Zlength l ->
  upd_Znth k l v = sublist 0 k l ++ [v] ++ sublist (k + 1) (Zlength l) l.
Proof.
  intros l k v Hk. unfold upd_Znth.
  destruct (Sumbool.sumbool_and _ _ _ _ _ _) as [_|[?|?]]; [reflexivity | lia | lia].
Qed.

(** A new value for limb [k]. *)
Lemma limbs_val_upd_Znth : forall l k v, 0 <= k < Zlength l ->
  limbs_val (upd_Znth k l v) = limbs_val l + 2^(64 * k) * (v - Znth k l).
Proof.
  intros l k v Hk.
  rewrite (limbs_val_split l k Hk).
  rewrite upd_Znth_split by lia.
  rewrite !limbs_val_app_len, limbs_val_single.
  rewrite Zlength_sublist by lia. change (Zlength [v]) with 1.
  rewrite pow64_succ by lia. replace (k - 0) with k by lia. change (2^(64 * 1)) with (2^64).
  ring.
Qed.

(** One more limb. *)
Lemma limbs_val_sublist_succ : forall l j, 0 <= j < Zlength l ->
  limbs_val (sublist 0 (j + 1) l) = limbs_val (sublist 0 j l) + 2^(64 * j) * Znth j l.
Proof.
  intros l j Hj. rewrite (sublist_last_1 0 j l) by lia.
  rewrite limbs_val_app_len, limbs_val_single, Zlength_sublist by lia.
  replace (j - 0) with j by lia. reflexivity.
Qed.

Lemma limbs_val_Zrepeat0 : forall n, limbs_val (Zrepeat 0 n) = 0.
Proof.
  intro n. unfold Zrepeat. induction (Z.to_nat n) as [|k IH]; cbn [repeat limbs_val].
  - reflexivity.
  - rewrite IH. reflexivity.
Qed.

(** ** The accumulator *)

(** a b + x + c for four 64-bit numbers is below 2^128: the accumulator does not wrap. *)
Lemma mul_acc_bound : forall a b x c,
  0 <= a < 2^64 -> 0 <= b < 2^64 -> 0 <= x < 2^64 -> 0 <= c < 2^64 ->
  0 <= a * b + x + c < 2^128.
Proof. intros. nia. Qed.

Lemma mul_acc_eq : forall a b x c,
  0 <= a < 2^64 -> 0 <= b < 2^64 -> 0 <= x < 2^64 -> 0 <= c < 2^64 ->
  u128_accum_u64 (u128_accum_u64 (u128_mul a b) x) c = a * b + x + c.
Proof.
  intros a b x c Ha Hb Hx Hc. unfold u128_accum_u64, u128_mul.
  pose proof (mul_acc_bound a b x c Ha Hb Hx Hc).
  rewrite (Z.mod_small (a * b + x)) by nia. apply Z.mod_small. assumption.
Qed.

(** ** The invariants of the two loops *)

(** After the rows 0 to [i] - 1: the limbs [ll] are the product of the first [i] limbs of [la]
    with [lb], and the limbs from [i] + 9 on are still 0. *)
Definition rows_inv (la lb : list Z) (i : Z) (ll : list Z) : Prop :=
  Zlength ll = 18 /\ Forall (fun a => 0 <= a < 2^64) ll /\
  limbs_val ll = limbs_val (sublist 0 i la) * limbs_val lb /\
  (forall k, i + 9 <= k < 18 -> Znth k ll = 0).

(** In row [i], after the limbs 0 to [j] - 1 of [lb]: [ll] are the limbs before the row. *)
Definition row_inv (la lb ll : list Z) (i j : Z) (ll' : list Z) (carry : Z) : Prop :=
  Zlength ll' = 18 /\ Forall (fun a => 0 <= a < 2^64) ll' /\ 0 <= carry < 2^64 /\
  limbs_val ll' + 2^(64 * (i + j)) * carry
    = limbs_val ll + 2^(64 * i) * Znth i la * limbs_val (sublist 0 j lb) /\
  (forall k, i + 9 <= k < 18 -> Znth k ll' = 0).

Lemma rows_inv_init : forall la lb, rows_inv la lb 0 (Zrepeat 0 18).
Proof.
  intros la lb. split; [reflexivity|]. split; [|split].
  - apply Forall_repeat. lia.
  - rewrite limbs_val_Zrepeat0, sublist_nil. reflexivity.
  - intros k Hk. unfold Zrepeat. apply Znth_repeat_inrange. simpl. lia.
Qed.

Lemma row_inv_init : forall la lb i ll, rows_inv la lb i ll -> row_inv la lb ll i 0 ll 0.
Proof.
  intros la lb i ll (Hlen & Hu & _ & Hz). split; [exact Hlen|]. split; [exact Hu|].
  split; [lia|]. split; [|exact Hz].
  rewrite sublist_nil. cbn [limbs_val]. ring.
Qed.

Lemma Forall_u64_Znth : forall l k, Forall (fun a => 0 <= a < 2^64) l -> 0 <= k < Zlength l ->
  0 <= Znth k l < 2^64.
Proof. intros l k Hl Hk. exact (Forall_Znth _ l k Hk Hl). Qed.

(** One multiplication: limb [i] + [j] and the carry. *)
Lemma row_inv_step : forall la lb ll i j ll' carry,
  Zlength la = 9 -> Forall (fun a => 0 <= a < 2^64) la ->
  Zlength lb = 9 -> Forall (fun a => 0 <= a < 2^64) lb ->
  0 <= i < 9 -> 0 <= j < 9 ->
  row_inv la lb ll i j ll' carry ->
  let c := u128_accum_u64 (u128_accum_u64 (u128_mul (Znth i la) (Znth j lb))
                                           (Znth (i + j) ll')) carry in
  row_inv la lb ll i (j + 1) (upd_Znth (i + j) ll' (u128_to_u64 c)) (c / 2^64).
Proof.
  intros la lb ll i j ll' carry Hla Ula Hlb Ulb Hi Hj (Hlen & Hu & Hc & Hv & Hz) c.
  pose proof (Forall_u64_Znth la i Ula ltac:(lia)) as Ha.
  pose proof (Forall_u64_Znth lb j Ulb ltac:(lia)) as Hb.
  pose proof (Forall_u64_Znth ll' (i + j) Hu ltac:(lia)) as Hx.
  assert (Hceq : c = Znth i la * Znth j lb + Znth (i + j) ll' + carry)
    by (apply mul_acc_eq; assumption).
  pose proof (mul_acc_bound _ _ _ _ Ha Hb Hx Hc) as Hcb. rewrite <- Hceq in Hcb.
  assert (Hdm : c = 2^64 * (c / 2^64) + c mod 2^64) by (apply Z.div_mod; lia).
  assert (Hm : 0 <= c mod 2^64 < 2^64) by (apply Z.mod_pos_bound; lia).
  assert (Hd : 0 <= c / 2^64 < 2^64).
  { split; [apply Z.div_pos; lia|]. apply Z.div_lt_upper_bound; lia. }
  unfold u128_to_u64.
  split; [rewrite upd_Znth_Zlength by lia; exact Hlen|].
  split; [apply Forall_upd_Znth; assumption|].
  split; [exact Hd|]. split.
  - rewrite limbs_val_upd_Znth by lia.
    rewrite limbs_val_sublist_succ by lia.
    replace (i + (j + 1)) with (i + j + 1) by lia.
    rewrite pow64_succ by lia.
    rewrite (pow64_add i j) in * by lia.
    set (Pi := 2^(64 * i)) in *. set (Pj := 2^(64 * j)) in *.
    set (vl := limbs_val ll') in *. set (vb := limbs_val (sublist 0 j lb)) in *.
    set (q := c / 2^64) in *. set (m := c mod 2^64) in *.
    transitivity (vl + Pi * Pj * carry + Pi * Pj * (2^64 * q + m - Znth (i + j) ll' - carry));
      [ring|].
    rewrite Hv, <- Hdm, Hceq. ring.
  - intros k Hk. rewrite upd_Znth_diff by lia. apply Hz. exact Hk.
Qed.

(** The end of row [i]: the carry is limb [i] + 9. *)
Lemma rows_inv_step : forall la lb i ll ll' carry,
  Zlength la = 9 -> Zlength lb = 9 -> 0 <= i < 9 ->
  rows_inv la lb i ll -> row_inv la lb ll i 9 ll' carry ->
  rows_inv la lb (i + 1) (upd_Znth (i + 9) ll' carry).
Proof.
  intros la lb i ll ll' carry Hla Hlb Hi (_ & _ & Hv0 & _) (Hlen & Hu & Hc & Hv & Hz).
  split; [rewrite upd_Znth_Zlength by lia; exact Hlen|].
  split; [apply Forall_upd_Znth; assumption|]. split.
  - rewrite limbs_val_upd_Znth by lia. rewrite (Hz (i + 9)) by lia.
    rewrite limbs_val_sublist_succ by lia.
    rewrite (sublist_same 0 9 lb) in Hv by lia.
    replace (carry - 0) with carry by lia. rewrite Hv, Hv0. ring.
  - intros k Hk. rewrite upd_Znth_diff by lia. apply Hz. lia.
Qed.

Lemma rows_inv_final : forall la lb ll, Zlength la = 9 -> rows_inv la lb 9 ll ->
  Zlength ll = 18 /\ Forall (fun a => 0 <= a < 2^64) ll /\
  limbs_val ll = limbs_val la * limbs_val lb.
Proof.
  intros la lb ll Hla (Hlen & Hu & Hv & _). rewrite sublist_same in Hv by lia.
  repeat split; assumption.
Qed.

(** What the proof of the C code reads off the invariant of a row. *)
Lemma row_inv_facts : forall la lb ll i j ll' carry, row_inv la lb ll i j ll' carry ->
  Zlength ll' = 18 /\ Forall (fun a => 0 <= a < 2^64) ll' /\ 0 <= carry < 2^64.
Proof. intros la lb ll i j ll' carry (Hlen & Hu & Hc & _). repeat split; tauto || lia. Qed.
