(** The mathematics of secp521r1_ecmult_wnaf (src/secp521r1/ecmult_impl.h): the sign and the
    absolute value of [wnaf_scalar], digit lists that are updated in one position, and the
    invariant of the loop that produces the digits. No C code here. *)
From Stdlib Require Import ZArith Lia List Bool.
Require Import VST.zlist.sublist.
Require Import fv521.Sc fv521.Ecm.
Import ListNotations.
Local Open Scope Z_scope.

(** ** Powers of two *)

Lemma pow2_succ : forall k, 1 <= k -> 2 ^ k = 2 * 2 ^ (k - 1).
Proof. intros. rewrite <- Z.pow_succ_r by lia. f_equal. lia. Qed.

(** The lowest bit of the [k] low bits of [a] is the lowest bit of [a]. *)
Lemma mod_pow2_low : forall a k, 1 <= k ->
  exists q, 0 <= q < 2 ^ (k - 1) /\ a mod 2 ^ k = a mod 2 + 2 * q.
Proof.
  intros a k Hk. exists ((a / 2) mod 2 ^ (k - 1)).
  assert (HP : 0 < 2 ^ (k - 1)) by (apply Z.pow_pos_nonneg; lia).
  split; [apply Z.mod_pos_bound; assumption|].
  rewrite (pow2_succ k) by assumption. apply Z.rem_mul_r; lia.
Qed.

(** ** The sign and the absolute value of [wnaf_scalar x] *)

(** 1 if secp521r1_ecmult_wnaf takes the scalar as it is, and -1 if it takes its opposite. *)
Definition wnaf_sign (x : Z) : Z := if x <? 2 ^ 520 then 1 else -1.

Lemma wnaf_sign_cases : forall x, wnaf_sign x = 1 \/ wnaf_sign x = -1.
Proof. intro x. unfold wnaf_sign. destruct (x <? 2 ^ 520); auto. Qed.

Lemma top_bit_cases : forall P n x, 0 < P -> P < n < 2 * P -> 0 <= x < n ->
  ((x / P) mod 2 = 0 /\ x < P) \/ ((x / P) mod 2 = 1 /\ P <= x /\ (- x) mod n = n - x).
Proof.
  intros P n x HP Hn Hx. destruct (Z_lt_le_dec x P) as [Hlt | Hge].
  - left. rewrite Z.div_small by lia. split; [reflexivity | assumption].
  - right. assert (Hq : x / P = 1).
    { symmetry. apply (Z.div_unique x P 1 (x - P)); lia. }
    rewrite Hq. split; [reflexivity|]. split; [assumption|].
    symmetry. apply (Z.mod_unique (- x) n (-1) (n - x)); lia.
Qed.

(** Bit 520 of a scalar says which of the two cases of [wnaf_scalar] it is; in the second
    one the absolute value is the opposite of the scalar modulo n. *)
Lemma wnaf_scalar_cases : forall x, 0 <= x < n521 ->
  ((x / 2 ^ 520) mod 2 ^ 1 = 0 /\ wnaf_sign x = 1 /\ Z.abs (wnaf_scalar x) = x) \/
  ((x / 2 ^ 520) mod 2 ^ 1 = 1 /\ wnaf_sign x = -1 /\
   Z.abs (wnaf_scalar x) = (- x) mod n521).
Proof.
  intros x Hx. pose proof n521_range as Hn.
  assert (HP : 0 < 2 ^ 520) by reflexivity.
  assert (E : 2 ^ 521 = 2 * 2 ^ 520) by reflexivity. rewrite E in Hn. clear E.
  change (2 ^ 1) with 2. unfold wnaf_sign, wnaf_scalar.
  destruct (top_bit_cases (2 ^ 520) n521 x HP Hn Hx) as [(Hb & Hlt) | (Hb & Hge & Hm)].
  - left. destruct (Z.ltb_spec x (2 ^ 520)) as [_ | Hc]; [|exfalso; apply (Z.lt_irrefl x);
      eapply Z.lt_le_trans; eassumption].
    split; [assumption|]. split; [reflexivity|]. apply Z.abs_eq. apply Hx.
  - right. destruct (Z.ltb_spec x (2 ^ 520)) as [Hc | _]; [exfalso; apply (Z.lt_irrefl x);
      eapply Z.lt_le_trans; eassumption|].
    split; [assumption|]. split; [reflexivity|]. rewrite Hm.
    rewrite Z.abs_neq; [ring|]. apply Z.le_sub_0. apply Z.lt_le_incl. apply Hx.
Qed.

Lemma wnaf_scalar_sign : forall x, 0 <= x < n521 ->
  wnaf_scalar x = wnaf_sign x * Z.abs (wnaf_scalar x).
Proof.
  intros x Hx. pose proof n521_range as Hn. unfold wnaf_sign, wnaf_scalar.
  destruct (Z.ltb_spec x (2 ^ 520)).
  - rewrite Z.abs_eq by apply Hx. ring.
  - rewrite Z.abs_neq; [ring|]. apply Z.le_sub_0. apply Z.lt_le_incl. apply Hx.
Qed.

(** ** Digit lists *)

(** One more element of an array that is set from the start. *)
Lemma upd_Znth_Zrepeat_app : forall {A} (x y : A) i n, 0 <= i < n ->
  upd_Znth i (Zrepeat x i ++ Zrepeat y (n - i)) x =
  Zrepeat x (i + 1) ++ Zrepeat y (n - (i + 1)).
Proof.
  intros A x y i n Hi.
  rewrite upd_Znth_app2 by (rewrite !Zlength_Zrepeat by lia; lia).
  rewrite Zlength_Zrepeat by lia. rewrite Z.sub_diag.
  replace (n - i) with (1 + (n - (i + 1))) by lia.
  rewrite <- (Zrepeat_app 1 (n - (i + 1))) by lia.
  change (Zrepeat y 1) with [y]. cbn [app]. rewrite upd_Znth0.
  rewrite <- (Zrepeat_app i 1) by lia. rewrite <- app_assoc. reflexivity.
Qed.

Lemma digits_val_Zrepeat : forall n, digits_val 1 (Zrepeat 0 n) = 0.
Proof.
  intro n. unfold Zrepeat.
  induction (Z.to_nat n) as [|k IH]; cbn [repeat digits_val]; [reflexivity|].
  rewrite IH. reflexivity.
Qed.

Lemma digits_val_upd : forall ds i d, 0 <= i < Zlength ds ->
  digits_val 1 (upd_Znth i ds d) = digits_val 1 ds + 2 ^ i * (d - Znth i ds).
Proof.
  induction ds as [|a ds IH]; intros i d Hi.
  - rewrite Zlength_nil in Hi. lia.
  - rewrite Zlength_cons in Hi. destruct (Z.eq_dec i 0) as [-> | Hne].
    + rewrite upd_Znth0, Znth_0_cons. cbn [digits_val]. change (2 ^ 0) with 1. lia.
    + rewrite upd_Znth_cons by lia. rewrite Znth_pos_cons by lia. cbn [digits_val].
      rewrite IH by lia. rewrite (pow2_succ i) by lia. change (2 ^ 1) with 2. ring.
Qed.

Lemma wnaf_bits_zeros : forall ds,
  (forall j, 0 <= j < Zlength ds -> Znth j ds = 0) -> wnaf_bits ds = 0.
Proof.
  induction ds as [|a ds IH]; intros H; cbn [wnaf_bits]; [reflexivity|].
  pose proof (Zlength_nonneg ds) as Hl. rewrite Zlength_cons in H.
  rewrite IH.
  - assert (a = 0) as ->.
    { specialize (H 0). rewrite Znth_0_cons in H. apply H. lia. }
    reflexivity.
  - intros j Hj. specialize (H (j + 1)). rewrite Znth_pos_cons in H by lia.
    replace (j + 1 - 1) with j in H by lia. apply H. lia.
Qed.

Lemma wnaf_bits_Zrepeat : forall n, wnaf_bits (Zrepeat 0 n) = 0.
Proof.
  intro n. apply wnaf_bits_zeros. intros j Hj.
  destruct (Z_lt_le_dec n 0).
  - rewrite Zrepeat_neg in Hj by lia. rewrite Zlength_nil in Hj. lia.
  - rewrite Zlength_Zrepeat in Hj by lia. apply Znth_Zrepeat. lia.
Qed.

(** A digit that is not 0 at a position after which all digits are 0 is the last one. *)
Lemma wnaf_bits_upd : forall ds i d, 0 <= i < Zlength ds -> d <> 0 ->
  (forall j, i < j < Zlength ds -> Znth j ds = 0) ->
  wnaf_bits (upd_Znth i ds d) = i + 1.
Proof.
  induction ds as [|a ds IH]; intros i d Hi Hd Hz.
  - rewrite Zlength_nil in Hi. lia.
  - rewrite Zlength_cons in Hi, Hz. destruct (Z.eq_dec i 0) as [-> | Hne].
    + rewrite upd_Znth0. cbn [wnaf_bits]. rewrite wnaf_bits_zeros.
      * destruct (Z.eqb_spec d 0); [contradiction | reflexivity].
      * intros j Hj. specialize (Hz (j + 1)). rewrite Znth_pos_cons in Hz by lia.
        replace (j + 1 - 1) with j in Hz by lia. apply Hz. lia.
    + rewrite upd_Znth_cons by lia. cbn [wnaf_bits]. rewrite IH; [| lia | assumption |].
      * cbv zeta. destruct (Z.eqb_spec (i - 1 + 1) 0); [lia|]. cbn [andb]. lia.
      * intros j Hj. specialize (Hz (j + 1)). rewrite Znth_pos_cons in Hz by lia.
        replace (j + 1 - 1) with j in Hz by lia. apply Hz. lia.
Qed.

(** ** One window *)

(** The window of [now] bits [a mod 2^now] whose lowest bit differs from the carry: the word
    is odd, the new carry is its bit [w] - 1, and the digit is odd and below 2^(w-1) in
    absolute value. *)
Lemma wnaf_window_word : forall w a now carry word carry',
  2 <= w -> 1 <= now <= w -> (carry = 0 \/ carry = 1) -> a mod 2 <> carry ->
  word = a mod 2 ^ now + carry ->
  carry' = (word / 2 ^ (w - 1)) mod 2 ->
  1 <= word < 2 ^ now /\
  (carry' = 0 \/ carry' = 1) /\
  (word <= 2 ^ (w - 1) -> carry' = 0) /\
  (now < w -> carry' = 0) /\
  - 2 ^ (w - 1) < word - carry' * 2 ^ w < 2 ^ (w - 1) /\
  Z.odd (word - carry' * 2 ^ w) = true.
Proof.
  intros w a now carry word carry' Hw Hnow Hc Hb Hword Hcarry'.
  destruct (mod_pow2_low a now ltac:(lia)) as (q & Hq & E).
  pose proof (Z.mod_pos_bound a 2 ltac:(lia)) as Ha.
  assert (Hwq : word = 1 + 2 * q) by lia.
  pose proof (pow2_succ now ltac:(lia)) as En.
  pose proof (pow2_succ w ltac:(lia)) as Ew.
  pose proof (pow2_succ (w - 1) ltac:(lia)) as Ew1.
  replace (w - 1 - 1) with (w - 2) in Ew1 by lia.
  assert (HP : 0 < 2 ^ (w - 2)) by (apply Z.pow_pos_nonneg; lia).
  assert (Hle : 2 ^ (now - 1) <= 2 ^ (w - 1)) by (apply Z.pow_le_mono_r; lia).
  assert (Hlt : now < w -> 2 ^ (now - 1) <= 2 ^ (w - 2)) by (intro; apply Z.pow_le_mono_r; lia).
  assert (Hc' : (word < 2 ^ (w - 1) /\ carry' = 0) \/ (2 ^ (w - 1) < word /\ carry' = 1)).
  { rewrite Hcarry'. destruct (Z_lt_le_dec word (2 ^ (w - 1))) as [Hl | Hg].
    - left. split; [assumption|]. rewrite Z.div_small by lia. reflexivity.
    - right. split; [lia|].
      assert (Hd : word / 2 ^ (w - 1) = 1).
      { symmetry. apply (Z.div_unique word (2 ^ (w - 1)) 1 (word - 2 ^ (w - 1))); lia. }
      rewrite Hd. reflexivity. }
  clear Hcarry'.
  assert (Hodd : forall z, Z.odd (1 + 2 * z) = true).
  { intro z. rewrite Z.odd_add_mul_2. reflexivity. }
  split; [lia|]. split; [lia|]. split; [lia|]. split; [intro Hn; specialize (Hlt Hn); lia|].
  destruct Hc' as [[Hl ->] | [Hg ->]].
  - split; [lia|]. replace (word - 0 * 2 ^ w) with (1 + 2 * q) by lia. apply Hodd.
  - split; [lia|].
    replace (word - 1 * 2 ^ w) with (1 + 2 * (q - 2 ^ (w - 1))) by lia. apply Hodd.
Qed.

(** ** The invariant of the loop

    [m] is the number in the local scalar (the absolute value of the scalar) and [sign] the
    variable sign; [ds] are the digits so far, [bit], [carry] and [lsb] the variables bit,
    carry and last_set_bit. The digits stand for the low [bit] bits of [m], less the carry. A
    carry is only left when there are bits to come. *)
Definition wnaf_inv (w len m sign : Z) (ds : list Z) (bit carry lsb : Z) : Prop :=
  0 <= bit <= len /\ (carry = 0 \/ carry = 1 /\ bit < len) /\
  Zlength ds = len /\ Forall (wnaf_digit w) ds /\
  (forall j, bit <= j < len -> Znth j ds = 0) /\
  lsb + 1 = wnaf_bits ds /\
  sign * digits_val 1 ds + 2 ^ bit * carry = m mod 2 ^ bit.

Lemma wnaf_inv_facts : forall w len m sign ds bit carry lsb,
  wnaf_inv w len m sign ds bit carry lsb ->
  0 <= bit <= len /\ (carry = 0 \/ carry = 1) /\ Zlength ds = len /\ -1 <= lsb < len.
Proof.
  intros w len m sign ds bit carry lsb (Hr & Hc & Hlen & Hdig & Hz & Hlsb & Hval).
  pose proof (wnaf_bits_range ds) as Hb. rewrite <- Zlength_correct in Hb.
  repeat split; try lia.
Qed.

Lemma wnaf_inv_init : forall w len m sign, 0 <= len ->
  wnaf_inv w len m sign (Zrepeat 0 len) 0 0 (-1).
Proof.
  intros w len m sign Hlen. unfold wnaf_inv.
  split; [lia|]. split; [left; reflexivity|].
  split; [apply Zlength_Zrepeat; assumption|].
  split. { unfold Zrepeat. apply Forall_repeat. left. reflexivity. }
  split. { intros j Hj. apply Znth_Zrepeat. lia. }
  split. { rewrite wnaf_bits_Zrepeat. reflexivity. }
  rewrite digits_val_Zrepeat. change (2 ^ 0) with 1. rewrite Z.mod_1_r. lia.
Qed.

(** A bit that is equal to the carry is passed over. *)
Lemma wnaf_inv_skip : forall w len m sign ds bit carry lsb,
  0 <= m < 2 ^ (len - 1) ->
  wnaf_inv w len m sign ds bit carry lsb -> bit < len ->
  (m / 2 ^ bit) mod 2 ^ 1 = carry ->
  wnaf_inv w len m sign ds (bit + 1) carry lsb.
Proof.
  intros w len m sign ds bit carry lsb Hm (Hr & Hc & Hlen & Hdig & Hz & Hlsb & Hval) Hbit Hb.
  change (2 ^ 1) with 2 in Hb.
  assert (HP : 0 < 2 ^ bit) by (apply Z.pow_pos_nonneg; lia).
  unfold wnaf_inv.
  split; [lia|].
  split.
  { destruct Hc as [Hc | [Hc _]]; [left; assumption|]. right. split; [assumption|].
    destruct (Z.eq_dec (bit + 1) len) as [E|]; [exfalso | lia].
    replace bit with (len - 1) in Hb by lia. rewrite Z.div_small in Hb by lia.
    rewrite Z.mod_0_l in Hb by lia. lia. }
  split; [assumption|]. split; [assumption|].
  split. { intros j Hj. apply Hz. lia. }
  split; [assumption|].
  rewrite Z.pow_add_r by lia. change (2 ^ 1) with 2.
  rewrite Z.rem_mul_r by lia. rewrite Hb. lia.
Qed.

(** A window: [now] bits from [bit] on, with the carry added; the digit goes to the position
    [bit]. *)
Lemma wnaf_inv_window : forall w len m sign ds bit carry lsb now word carry',
  2 <= w -> 0 <= m < 2 ^ (len - 1) -> (sign = 1 \/ sign = -1) ->
  wnaf_inv w len m sign ds bit carry lsb -> bit < len ->
  (m / 2 ^ bit) mod 2 ^ 1 <> carry ->
  now = Z.min w (len - bit) ->
  word = (m / 2 ^ bit) mod 2 ^ now + carry ->
  carry' = (word / 2 ^ (w - 1)) mod 2 ->
  wnaf_inv w len m sign (upd_Znth bit ds (sign * (word - carry' * 2 ^ w))) (bit + now)
    carry' bit.
Proof.
  intros w len m sign ds bit carry lsb now word carry' Hw Hm Hs
    (Hr & Hc & Hlen & Hdig & Hz & Hlsb & Hval) Hbit Hb Hnow Hword Hcarry'.
  change (2 ^ 1) with 2 in Hb.
  assert (Hnow' : 1 <= now <= w) by lia.
  assert (HPb : 0 < 2 ^ bit) by (apply Z.pow_pos_nonneg; lia).
  assert (HPn : 0 < 2 ^ now) by (apply Z.pow_pos_nonneg; lia).
  destruct (wnaf_window_word w (m / 2 ^ bit) now carry word carry' Hw Hnow' ltac:(lia) Hb
              Hword Hcarry') as (Hwr & Hc01 & Hc0 & Hcn & Hdr & Hdo).
  (* the last window leaves no carry *)
  assert (Hlast : bit + now = len -> carry' = 0).
  { intro El. apply Hc0.
    assert (Hq : m / 2 ^ bit < 2 ^ (now - 1)).
    { apply Z.div_lt_upper_bound; [assumption|].
      rewrite <- Z.pow_add_r by lia. replace (bit + (now - 1)) with (len - 1) by lia. lia. }
    assert (Hmod : (m / 2 ^ bit) mod 2 ^ now <= m / 2 ^ bit).
    { apply Z.mod_le; [apply Z.div_pos; lia | assumption]. }
    assert (Hle : 2 ^ (now - 1) <= 2 ^ (w - 1)) by (apply Z.pow_le_mono_r; lia).
    lia. }
  assert (Hzb : Znth bit ds = 0) by (apply Hz; lia).
  assert (Hd : wnaf_digit w (sign * (word - carry' * 2 ^ w))).
  { right. destruct Hs as [-> | ->].
    - rewrite Z.mul_1_l. split; [assumption | lia].
    - replace (-1 * (word - carry' * 2 ^ w)) with (- (word - carry' * 2 ^ w)) by lia.
      rewrite Z.odd_opp. split; [assumption | lia]. }
  assert (Hd0 : sign * (word - carry' * 2 ^ w) <> 0).
  { assert (word - carry' * 2 ^ w <> 0) by (intro E0; rewrite E0 in Hdo; discriminate Hdo).
    destruct Hs as [-> | ->]; lia. }
  unfold wnaf_inv.
  split; [lia|].
  split.
  { destruct (Z.eq_dec (bit + now) len) as [El | Hne]; [left; auto|].
    destruct Hc01 as [E0 | E1]; [left; assumption | right; lia]. }
  split. { rewrite upd_Znth_Zlength by lia. assumption. }
  split. { apply Forall_upd_Znth; assumption. }
  split. { intros j Hj. rewrite upd_Znth_diff by lia. apply Hz. lia. }
  split. { rewrite wnaf_bits_upd; [reflexivity | lia | assumption | intros j Hj; apply Hz; lia]. }
  rewrite digits_val_upd by lia. rewrite Hzb.
  rewrite Z.pow_add_r by lia. rewrite Z.rem_mul_r by lia. rewrite Hword.
  assert (Hcw : carry' = 0 \/ carry' = 1 /\ now = w).
  { destruct Hc01 as [E0 | E1]; [left; assumption|]. right. split; [assumption|].
    destruct (Z.eq_dec now w); [assumption|]. specialize (Hcn ltac:(lia)). lia. }
  destruct Hcw as [-> | [-> ->]]; destruct Hs as [-> | ->]; lia.
Qed.

(** At the end there is no carry, and the digits stand for the scalar. *)
Lemma wnaf_inv_final : forall w len m sign ds carry lsb,
  0 <= m < 2 ^ (len - 1) -> (sign = 1 \/ sign = -1) ->
  wnaf_inv w len m sign ds len carry lsb ->
  Zlength ds = len /\ Forall (wnaf_digit w) ds /\ digits_val 1 ds = sign * m /\
  lsb + 1 = wnaf_bits ds.
Proof.
  intros w len m sign ds carry lsb Hm Hs (Hr & Hc & Hlen & Hdig & Hz & Hlsb & Hval).
  assert (carry = 0) as -> by lia.
  assert (Hlt : 2 ^ (len - 1) <= 2 ^ len) by (apply Z.pow_le_mono_r; lia).
  rewrite Z.mod_small in Hval by lia.
  repeat split; try assumption. destruct Hs as [-> | ->]; lia.
Qed.

(** ** Digits of at most 8 bits *)

(** One more element of a copy of a list into an array. *)
Lemma upd_Znth_copy : forall {A B C} {d : Inhabitant A} (f : A -> B) (g : B -> C) (y : C)
    (l : list A) n i,
  Zlength l = n -> 0 <= i < n ->
  upd_Znth i (map g (map f (sublist 0 i l)) ++ Zrepeat y (n - i)) (g (f (Znth i l))) =
  map g (map f (sublist 0 (i + 1) l)) ++ Zrepeat y (n - (i + 1)).
Proof.
  intros A B C d f g y l n i Hl Hi. subst n.
  assert (Hlen : Zlength (map g (map f (sublist 0 i l))) = i).
  { rewrite !Zlength_map, Zlength_sublist by lia. lia. }
  rewrite upd_Znth_app2 by (rewrite Hlen, Zlength_Zrepeat by lia; lia).
  rewrite Hlen, Z.sub_diag.
  replace (Zlength l - i) with (1 + (Zlength l - (i + 1))) by lia.
  rewrite <- (Zrepeat_app 1 (Zlength l - (i + 1))) by lia.
  change (Zrepeat y 1) with [y]. cbn [app]. rewrite upd_Znth0.
  rewrite (sublist_split 0 i (i + 1)) by lia. rewrite (sublist_len_1 i) by lia.
  rewrite !map_app. cbn [map]. rewrite <- app_assoc. reflexivity.
Qed.

Lemma wnaf_digit_small : forall w d, 2 <= w <= 8 -> wnaf_digit w d -> -128 < d < 128.
Proof.
  intros w d Hw [-> | [_ Hd]]; [lia|].
  assert (2 ^ (w - 1) <= 2 ^ 7) by (apply Z.pow_le_mono_r; lia).
  change (2 ^ 7) with 128 in *. lia.
Qed.
