(** For the proof of secp256k1_modinv64_521_update_de_62: the 64-bit values that the code
    computes, the lists of limbs, and the loop invariant of one row of the matrix. *)
Require Import fv521.base fv521.word_lemmas fv521.spec_modinv_inner fv521.mi5_lemmas.

Lemma s62_val_eq : forall l, s62_val l = s62 l.
Proof. reflexivity. Qed.

(** ** 64-bit values *)

Lemma is_i64_limb : forall x, - 2^62 < x < 2^62 -> is_i64 x.
Proof. unfold is_i64. intros. lia. Qed.

Lemma is_i64_md : forall x, - 2^63 < x <= 2^62 -> is_i64 x.
Proof. unfold is_i64. intros. lia. Qed.

Lemma trans_ok_i64 : forall u v q r, trans_ok u v q r ->
  is_i64 u /\ is_i64 v /\ is_i64 q /\ is_i64 r.
Proof. unfold trans_ok, is_i64. intros. lia. Qed.

(** x >> 63 for an int64_t *)
Lemma i64_shr63 : forall x, is_i64 x ->
  Int64.shr (Int64.repr x) (Int64.repr (Int.unsigned (Int.repr 63))) =
  Int64.repr (if x <? 0 then -1 else 0).
Proof.
  unfold is_i64. intros x H. unfold Int64.shr.
  rewrite Int64.signed_repr by rep_lia.
  change (Int64.unsigned (Int64.repr (Int.unsigned (Int.repr 63)))) with 63.
  rewrite Z.shiftr_div_pow2 by lia. f_equal.
  destruct (Z.ltb_spec x 0).
  - symmetry. apply (Z.div_unique_pos x (2^63) (-1) (x + 2^63)); lia.
  - apply Z.div_small. lia.
Qed.

(** a & s for s = 0 or -1 *)
Lemma i64_and_sign : forall a (b : bool),
  Int64.and (Int64.repr a) (Int64.repr (if b then -1 else 0)) = Int64.repr (if b then a else 0).
Proof. intros a [|]; [apply Int64.and_mone | apply Int64.and_zero]. Qed.

Lemma land_sign : forall a (b : bool), Z.land a (if b then -1 else 0) = if b then a else 0.
Proof. intros a [|]; [apply Z.land_m1_r | apply Z.land_0_r]. Qed.

(** (u & sd) + (v & se): no overflow, and the value. *)
Lemma i64_md_init_tc : forall u v d8 e8, Z.abs u + Z.abs v <= 2^62 ->
  Int64.min_signed <=
  Int64.signed (Int64.repr (Z.land u (if d8 <? 0 then -1 else 0))) +
  Int64.signed (Int64.repr (Z.land v (if e8 <? 0 then -1 else 0))) <= Int64.max_signed.
Proof.
  intros u v d8 e8 H. rewrite !land_sign.
  rewrite !Int64.signed_repr by (destruct (_ <? _); rep_lia).
  destruct (d8 <? 0), (e8 <? 0); rep_lia.
Qed.

Lemma i64_md_init : forall u v d8 e8,
  Int64.add (Int64.and (Int64.repr u) (Int64.repr (if d8 <? 0 then -1 else 0)))
            (Int64.and (Int64.repr v) (Int64.repr (if e8 <? 0 then -1 else 0))) =
  Int64.repr (md_init u v d8 e8).
Proof. intros. rewrite !i64_and_sign, add64_repr. reflexivity. Qed.

(** UINT64_MAX >> 2 *)
Lemma i64_M62 :
  Int64.shru (Int64.repr (-1)) (Int64.repr (Int.unsigned (Int.repr 2))) =
  Int64.repr 4611686018427387903.
Proof. reflexivity. Qed.

Lemma land_M62 : forall x, Z.land x 4611686018427387903 = x mod 2^62.
Proof. intro. apply (land_ones x 62). lia. Qed.

(** to_u64(c) & M62 *)
Lemma i64_and_M62 : forall c,
  Int64.and (Int64.repr (c mod 2^64)) (Int64.repr 4611686018427387903) = Int64.repr (c mod 2^62).
Proof.
  intro c. rewrite and64_repr. f_equal.
  rewrite land_M62. apply mod64_mod62.
Qed.

(** md - ((minv * to_u64(c) + md) & M62) *)
Lemma i64_md_fix : forall minv c md,
  Int64.sub (Int64.repr md)
    (Int64.and (Int64.add (Int64.mul (Int64.repr minv) (Int64.repr (c mod 2^64))) (Int64.repr md))
       (Int64.repr 4611686018427387903)) = Int64.repr (md_fix minv c md).
Proof.
  intros. rewrite mul64_repr, add64_repr, and64_repr, sub64_repr. unfold md_fix. do 2 f_equal.
  rewrite land_M62. apply mul_add_mod62.
Qed.

(** A limb of the modulus that is zero as a C value. *)
Lemma i64_limb_zero : forall x, - 2^62 < x < 2^62 -> Int64.repr x = Int64.repr 0 -> x = 0.
Proof.
  intros x H E. apply (f_equal Int64.signed) in E.
  rewrite !Int64.signed_repr in E by rep_lia. exact E.
Qed.

(** ** Limbs *)

Lemma de_limbs_ok_Znth : forall l i, de_limbs_ok l -> 0 <= i < 9 -> - 2^62 < Znth i l < 2^62.
Proof.
  intros l i (Hlen & Hlo & Htop) Hi.
  destruct (Z.eq_dec i 8) as [->|]; [assumption|].
  assert (0 <= Znth i (sublist 0 8 l) < 2^62) as H.
  { apply (proj1 (Forall_Znth _ _) Hlo). rewrite Zlength_sublist; lia. }
  rewrite Znth_sublist in H by lia. rewrite Z.add_0_r in H. lia.
Qed.

Lemma limbs_Znth : forall (l : list Z) i, Zlength l = 9 ->
  Forall (fun a => - 2^62 < a < 2^62) l -> 0 <= i < 9 -> - 2^62 < Znth i l < 2^62.
Proof. intros l i Hlen H Hi. apply (proj1 (Forall_Znth _ _) H). lia. Qed.

(** The value of the first i + 1 limbs. *)
Lemma s62_sublist_succ : forall l i, 0 <= i < Zlength l ->
  s62 (sublist 0 (i + 1) l) = s62 (sublist 0 i l) + 2^(62 * i) * Znth i l.
Proof.
  intros l i Hi.
  rewrite (sublist_split 0 i (i + 1)) by lia. rewrite (sublist_len_1 i) by lia.
  rewrite s62_snoc. rewrite Zlength_sublist by lia. do 3 f_equal. lia.
Qed.

Lemma s62_sublist_low : forall l, 0 < Zlength l -> s62 (sublist 0 1 l) = Znth 0 l.
Proof.
  intros l H. rewrite (sublist_len_1 0) by lia. rewrite s62_cons. change (s62 []) with 0. lia.
Qed.

(** A number and its lowest limb. *)
Lemma s62_low_mod : forall l, 0 < Zlength l -> (Znth 0 l) mod 2^62 = s62 l mod 2^62.
Proof.
  intros [|a l] H; [rewrite Zlength_nil in H; lia|].
  rewrite Znth_0_cons, s62_cons. rewrite (Z.mul_comm (2^62)), Z_mod_plus_full. reflexivity.
Qed.

(** A number of 9 limbs: the 8 low limbs and the top limb. *)
Lemma s62_split_top : forall l, Zlength l = 9 ->
  s62 l = s62 (sublist 0 8 l) + 2^496 * Znth 8 l.
Proof.
  intros l H.
  replace (s62 l) with (s62 (sublist 0 (8 + 1) l)) by (rewrite sublist_same by lia; reflexivity).
  rewrite (s62_sublist_succ l 8) by lia. reflexivity.
Qed.

Lemma de_limbs_ok_low : forall l, de_limbs_ok l -> 0 <= s62 (sublist 0 8 l) < 2^496.
Proof.
  intros l (Hlen & Hlo & Htop). pose proof (s62_range _ Hlo) as H.
  rewrite Zlength_sublist in H by lia. exact H.
Qed.

(** The sign of d is the sign of its top limb. *)
Lemma de_limbs_ok_sign : forall l, de_limbs_ok l -> (s62 l <? 0) = (Znth 8 l <? 0).
Proof.
  intros l H. rewrite (s62_split_top l) by apply H. apply sign_top. apply de_limbs_ok_low, H.
Qed.

(** The array while the loop runs: the new limbs [lo], then the old limbs from i - 1. *)
Lemma Znth_new_old : forall (lo l : list Z) i, Zlength lo = i - 1 -> Zlength l = 9 -> 1 <= i < 9 ->
  Znth i (lo ++ sublist (i - 1) 9 l) = Znth i l.
Proof.
  intros lo l i Hlo Hl Hi. rewrite Znth_app2 by lia. rewrite Znth_sublist by lia. f_equal. lia.
Qed.

Lemma Zlength_new_old : forall (lo l : list Z) i, Zlength lo = i - 1 -> Zlength l = 9 ->
  1 <= i <= 9 -> Zlength (lo ++ sublist (i - 1) 9 l) = 9.
Proof. intros. rewrite Zlength_app, Zlength_sublist by lia. lia. Qed.

Lemma upd_new_old : forall (lo l : list Z) i x, Zlength lo = i - 1 -> Zlength l = 9 ->
  1 <= i <= 9 ->
  upd_Znth (i - 1) (map Vlong (map Int64.repr (lo ++ sublist (i - 1) 9 l))) (Vlong (Int64.repr x))
  = map Vlong (map Int64.repr ((lo ++ [x]) ++ sublist (i + 1 - 1) 9 l)).
Proof.
  intros lo l i x Hlo Hl Hi.
  rewrite !upd_Znth_map. do 2 f_equal.
  rewrite upd_Znth_app2 by (rewrite Zlength_sublist by lia; lia).
  rewrite Hlo, Z.sub_diag.
  replace (i + 1 - 1) with (i - 1 + 1) by lia.
  rewrite (sublist_split (i - 1) (i - 1 + 1) 9) by lia.
  rewrite (sublist_len_1 (i - 1)) by lia.
  simpl app. rewrite upd_Znth0. rewrite <- app_assoc. reflexivity.
Qed.

(** ** The loop invariant for one row (u, v) of the matrix

    At the start of iteration i: [lo] are the i - 1 limbs written so far and [c] is the
    accumulator. *)
Definition row_inv (u v md : Z) (ld le lm : list Z) (i : Z) (lo : list Z) (c : Z) : Prop :=
  Zlength lo = i - 1 /\ Forall (fun a => 0 <= a < 2^62) lo /\ - 2^64 <= c <= 2^64 /\
  2^62 * (s62 lo + 2^(62 * (i - 1)) * c) =
  u * s62 (sublist 0 i ld) + v * s62 (sublist 0 i le) + md * s62 (sublist 0 i lm).

Lemma row_inv_init : forall u v md ld le lm c,
  0 < Zlength ld -> 0 < Zlength le -> 0 < Zlength lm ->
  c = u * Znth 0 ld + v * Znth 0 le + Znth 0 lm * md ->
  c mod 2^62 = 0 -> - 2^64 <= c / 2^62 <= 2^64 ->
  row_inv u v md ld le lm 1 [] (c / 2^62).
Proof.
  intros u v md ld le lm c Hd He Hm Hc Hlow Hr.
  split; [reflexivity|]. split; [constructor|]. split; [assumption|].
  rewrite !s62_sublist_low by assumption. change (s62 []) with 0.
  pose proof (Z_div_mod_eq_full c (2^62)) as E. rewrite Hlow in E.
  change (2^(62 * (1 - 1))) with 1. lia.
Qed.

Lemma row_inv_step : forall u v md ld le lm i lo c,
  Zlength ld = 9 -> Zlength le = 9 -> Zlength lm = 9 -> 1 <= i < 9 ->
  row_inv u v md ld le lm i lo c ->
  - 2^64 <= (c + u * Znth i ld + v * Znth i le + Znth i lm * md) / 2^62 <= 2^64 ->
  row_inv u v md ld le lm (i + 1)
    (lo ++ [(c + u * Znth i ld + v * Znth i le + Znth i lm * md) mod 2^62])
    ((c + u * Znth i ld + v * Znth i le + Znth i lm * md) / 2^62).
Proof.
  intros u v md ld le lm i lo c Hd He Hm Hi (Hlen & Hlo & Hc & Hv) Hr.
  split; [rewrite Zlength_app, Hlen, Zlength_cons, Zlength_nil; lia|].
  split; [apply Forall_app; split; [assumption|]; constructor; [|constructor];
          apply Z.mod_pos_bound; lia|].
  split; [assumption|].
  rewrite !s62_sublist_succ by lia. rewrite s62_snoc, Hlen.
  replace (i + 1 - 1) with i by lia.
  assert (Hp : 2^(62 * i) = 2^62 * 2^(62 * (i - 1))).
  { rewrite <- Z.pow_add_r by lia. f_equal. lia. }
  rewrite Hp.
  pose proof (row_step u v md (2^(62 * (i - 1))) (s62 lo) c _ _ _
                (Znth i ld) (Znth i le) (Znth i lm) Hv) as H.
  cbv zeta in H. rewrite <- H. f_equal. ring.
Qed.

(** After the loop: the limbs [lo ++ [c]] are the result. *)
Lemma row_inv_final : forall u v md ld le lm lo c M,
  Zlength ld = 9 -> Zlength le = 9 -> Zlength lm = 9 ->
  row_inv u v md ld le lm 9 lo c ->
  0 < M < 2^521 -> s62 lm = M ->
  - 2^63 * M < u * s62 ld + v * s62 le + M * md < 2^62 * M ->
  de_limbs_ok (lo ++ [c]) /\ - 2 * M < s62 (lo ++ [c]) < M /\
  2^62 * s62 (lo ++ [c]) = u * s62 ld + v * s62 le + M * md.
Proof.
  intros u v md ld le lm lo c M Hd He Hm (Hlen & Hlo & Hc & Hv) HM HlM HT.
  rewrite !sublist_same in Hv by lia. rewrite HlM in Hv.
  assert (Hval : 2^62 * s62 (lo ++ [c]) = u * s62 ld + v * s62 le + M * md).
  { rewrite s62_snoc, Hlen. rewrite Hv. ring. }
  assert (Hrange : - 2 * M < s62 (lo ++ [c]) < M).
  { apply (de_range_div (u * s62 ld + v * s62 le + M * md)); [lia | assumption | assumption]. }
  split; [|split; assumption].
  pose proof (s62_range _ Hlo) as Hlow. rewrite Hlen in Hlow.
  rewrite s62_snoc, Hlen in Hrange.
  assert (Hctop : - 2^62 < c < 2^62) by (apply (top_limb_range (s62 lo) c M); [exact Hlow|lia|exact Hrange]).
  split; [rewrite Zlength_app, Hlen, Zlength_cons, Zlength_nil; lia|].
  split.
  - rewrite sublist_app1 by lia. rewrite sublist_same by lia. assumption.
  - rewrite Znth_app2 by lia. rewrite Hlen. assumption.
Qed.

(** ** What the proof of the C function uses, for one row *)

Lemma md_init_top : forall u v ld le, de_limbs_ok ld -> de_limbs_ok le ->
  md_init u v (Znth 8 ld) (Znth 8 le) = md_init u v (s62 ld) (s62 le).
Proof. intros u v ld le Hd He. unfold md_init. rewrite !de_limbs_ok_sign by assumption. reflexivity. Qed.

(** Before the loop. *)
Lemma row_setup : forall u v ld le lm minv M,
  de_limbs_ok ld -> de_limbs_ok le ->
  Zlength lm = 9 -> Forall (fun a => - 2^62 < a < 2^62) lm -> s62 lm = M -> 0 < M ->
  (minv * M) mod 2^62 = 1 -> Z.abs u + Z.abs v <= 2^62 ->
  - 2 * M < s62 ld < M -> - 2 * M < s62 le < M ->
  let md := md_fix minv (u * Znth 0 ld + v * Znth 0 le) (md_init u v (Znth 8 ld) (Znth 8 le)) in
  - 2^63 < md <= 2^62 /\
  - 2^127 <= u * Znth 0 ld + v * Znth 0 le < 2^127 /\
  - 2^127 <= u * Znth 0 ld + v * Znth 0 le + Znth 0 lm * md < 2^127 /\
  row_inv u v md ld le lm 1 [] ((u * Znth 0 ld + v * Znth 0 le + Znth 0 lm * md) / 2^62) /\
  - 2^63 * M < u * s62 ld + v * s62 le + M * md < 2^62 * M.
Proof.
  intros u v ld le lm minv M Hld Hle Hlm Hlmr HlM HM Hinv Huv HD HE md.
  assert (Hmd : - 2^63 < md <= 2^62) by (apply md_fix_range, md_init_range, Huv).
  assert (Hdn : Zlength ld = 9) by apply Hld. assert (Hen : Zlength le = 9) by apply Hle.
  destruct (acc_bounds0 u v (Znth 0 ld) (Znth 0 le) (Znth 0 lm) md Huv
              (de_limbs_ok_Znth ld 0 Hld ltac:(lia)) (de_limbs_ok_Znth le 0 Hle ltac:(lia))
              (limbs_Znth lm 0 Hlm Hlmr ltac:(lia)) Hmd) as (B1 & B2 & B3).
  split; [assumption|]. split; [assumption|]. split; [assumption|]. split.
  - apply row_inv_init; [lia | lia | lia | reflexivity | | assumption].
    apply (md_fix_low minv M); [assumption|]. rewrite <- HlM. apply s62_low_mod. lia.
  - unfold md. rewrite md_init_top by assumption.
    pose proof (de_range u v (s62 ld) (s62 le) M minv (u * Znth 0 ld + v * Znth 0 le)
                  HM HD HE Huv) as H.
    exact H.
Qed.

(** One iteration of the loop. *)
Lemma row_iter : forall u v md ld le lm i lo c,
  de_limbs_ok ld -> de_limbs_ok le ->
  Zlength lm = 9 -> Forall (fun a => - 2^62 < a < 2^62) lm ->
  Z.abs u + Z.abs v <= 2^62 -> - 2^63 < md <= 2^62 -> 1 <= i < 9 ->
  row_inv u v md ld le lm i lo c ->
  - 2^127 <= c + u * Znth i ld < 2^127 /\
  - 2^127 <= c + u * Znth i ld + v * Znth i le < 2^127 /\
  - 2^127 <= c + u * Znth i ld + v * Znth i le + Znth i lm * md < 2^127 /\
  row_inv u v md ld le lm (i + 1)
    (lo ++ [(c + u * Znth i ld + v * Znth i le + Znth i lm * md) mod 2^62])
    ((c + u * Znth i ld + v * Znth i le + Znth i lm * md) / 2^62).
Proof.
  intros u v md ld le lm i lo c Hld Hle Hlm Hlmr Huv Hmd Hi Hinv.
  assert (Hc : - 2^64 <= c <= 2^64) by apply Hinv.
  destruct (acc_bounds c u v (Znth i ld) (Znth i le) (Znth i lm) md Hc Huv
              (de_limbs_ok_Znth ld i Hld ltac:(lia)) (de_limbs_ok_Znth le i Hle ltac:(lia))
              (limbs_Znth lm i Hlm Hlmr ltac:(lia)) Hmd) as (B1 & B2 & B3 & B4).
  split; [assumption|]. split; [assumption|]. split; [assumption|].
  apply row_inv_step; try assumption; [apply Hld | apply Hle].
Qed.

(** After the loop, in the terms of the specification. *)
Lemma row_result : forall u v md ld le lm lo c M,
  Zlength ld = 9 -> Zlength le = 9 -> Zlength lm = 9 ->
  row_inv u v md ld le lm 9 lo c ->
  0 < M < 2^521 -> s62 lm = M ->
  - 2^63 * M < u * s62 ld + v * s62 le + M * md < 2^62 * M ->
  de_limbs_ok (lo ++ [c]) /\ - 2 * M < s62_val (lo ++ [c]) < M /\
  (2^62 * s62_val (lo ++ [c])) mod M = (u * s62_val ld + v * s62_val le) mod M.
Proof.
  intros u v md ld le lm lo c M Hd He Hm Hinv HM HlM HT.
  destruct (row_inv_final u v md ld le lm lo c M Hd He Hm Hinv HM HlM HT) as (H1 & H2 & H3).
  rewrite !s62_val_eq. split; [assumption|]. split; [assumption|].
  rewrite H3, (Z.mul_comm M md). apply Z_mod_plus_full.
Qed.

(** The last store: the array holds the new limbs. *)
Lemma upd_new_old_last : forall (lo l : list Z) x, Zlength lo = 8 -> Zlength l = 9 ->
  upd_Znth 8 (map Vlong (map Int64.repr (lo ++ sublist 8 9 l))) (Vlong (Int64.repr x))
  = map Vlong (map Int64.repr (lo ++ [x])).
Proof.
  intros lo l x Hlo Hl.
  pose proof (upd_new_old lo l 9 x ltac:(lia) Hl ltac:(lia)) as H.
  change (9 - 1) with 8 in H. change (9 + 1 - 1) with 9 in H.
  rewrite H. rewrite sublist_nil, app_nil_r. reflexivity.
Qed.

Lemma i128_at_data_at_ : forall sh c p, i128_at sh c p |-- data_at_ sh t_u128 p.
Proof. intros. unfold i128_at. Intros. cancel. Qed.

Lemma modinfo_at_intro : forall sh M p lm minv,
  Zlength lm = 9 -> Forall (fun a => - 2^62 < a < 2^62) lm -> signed62_val lm = M ->
  0 <= minv < 2^62 -> (minv * M) mod 2^62 = 1 ->
  data_at sh t_modinfo (map Vlong (map Int64.repr lm), Vlong (Int64.repr minv)) p
  |-- modinfo_at sh M p.
Proof. intros. unfold modinfo_at. Exists lm minv. entailer!. Qed.
