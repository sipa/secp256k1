(** Arithmetic of secp256k1_modinv64_521_update_fg_62 and ..._update_fg_62_var
    (src/modinv64_impl.h): the value of limbs in radix 2^62, the relation between the limbs
    written so far and the accumulator, and facts for the callers of these functions. *)
Require Import fv521.base fv521.spec_modinv_inner.
Local Open Scope Z_scope.

(** ** [s62_val] *)

Lemma s62_val_cons : forall a l, s62_val (a :: l) = a + 2^62 * s62_val l.
Proof. reflexivity. Qed.

Lemma pow62_succ : forall n, 0 <= n -> 2^(62 * (n + 1)) = 2^62 * 2^(62 * n).
Proof.
  intros n Hn. replace (62 * (n + 1)) with (62 + 62 * n) by lia.
  apply Z.pow_add_r; lia.
Qed.

Lemma pow62_pos : forall n, 0 <= n -> 0 < 2^(62 * n).
Proof. intros. apply Z.pow_pos_nonneg; lia. Qed.

Lemma s62_val_app : forall l1 l2,
  s62_val (l1 ++ l2) = s62_val l1 + 2^(62 * Zlength l1) * s62_val l2.
Proof.
  induction l1 as [|a l1 IH]; intro l2.
  - rewrite Zlength_nil. change (s62_val ([] ++ l2)) with (s62_val l2).
    change (s62_val []) with 0. change (2^(62 * 0)) with 1. lia.
  - rewrite <- app_comm_cons, !s62_val_cons, IH, Zlength_cons.
    unfold Z.succ. rewrite pow62_succ by apply Zlength_nonneg. ring.
Qed.

Lemma s62_val_sublist_snoc : forall l i, 0 <= i < Zlength l ->
  s62_val (sublist 0 (i + 1) l) = s62_val (sublist 0 i l) + 2^(62 * i) * Znth i l.
Proof.
  intros l i Hi.
  rewrite (sublist_split 0 i (i + 1)) by lia.
  rewrite (sublist_len_1 i) by lia.
  rewrite s62_val_app, Zlength_sublist by lia.
  change (s62_val [Znth i l]) with (Znth i l + 2^62 * 0).
  replace (i - 0) with i by lia. ring.
Qed.

Lemma s62_val_sublist_1 : forall l, 0 < Zlength l -> s62_val (sublist 0 1 l) = Znth 0 l.
Proof.
  intros l Hl. rewrite (sublist_len_1 0) by lia.
  change (s62_val [Znth 0 l]) with (Znth 0 l + 2^62 * 0). ring.
Qed.

(** Limbs in [0, 2^62). *)
Lemma s62_val_range_pos : forall l, Forall (fun a => 0 <= a < 2^62) l ->
  0 <= s62_val l < 2^(62 * Zlength l).
Proof.
  induction l as [|a l IH]; intro H.
  - rewrite Zlength_nil. change (s62_val []) with 0. change (2^(62 * 0)) with 1. lia.
  - apply Forall_cons_iff in H. destruct H as [Ha H]. specialize (IH H).
    rewrite s62_val_cons, Zlength_cons. unfold Z.succ.
    rewrite pow62_succ by apply Zlength_nonneg. lia.
Qed.

(** Limbs in [-2^62, 2^62). *)
Lemma s62_val_range_fg : forall l, fg_limbs_ok l ->
  - 2 * (2^(62 * Zlength l) - 1) <= s62_val l <= 2^(62 * Zlength l) - 1.
Proof.
  unfold fg_limbs_ok. induction l as [|a l IH]; intro H.
  - rewrite Zlength_nil. change (s62_val []) with 0. change (2^(62 * 0)) with 1. lia.
  - apply Forall_cons_iff in H. destruct H as [Ha H]. specialize (IH H).
    rewrite s62_val_cons, Zlength_cons. unfold Z.succ.
    rewrite pow62_succ by apply Zlength_nonneg. lia.
Qed.

Lemma fg_limbs_ok_prefix : forall l len i, 0 <= i <= len -> len <= Zlength l ->
  fg_limbs_ok (sublist 0 len l) -> fg_limbs_ok (sublist 0 i l).
Proof.
  unfold fg_limbs_ok. intros l len i Hi Hlen H.
  replace (sublist 0 i l) with (sublist 0 i (sublist 0 len l))
    by (rewrite sublist_sublist by lia; f_equal; lia).
  apply Forall_sublist; assumption.
Qed.

Lemma fg_limbs_Znth : forall l len i, 0 <= i < len -> len <= Zlength l ->
  fg_limbs_ok (sublist 0 len l) -> - 2^62 <= Znth i l < 2^62.
Proof.
  unfold fg_limbs_ok. intros l len i Hi Hlen H.
  replace (Znth i l) with (Znth i (sublist 0 len l)) by (rewrite Znth_sublist by lia; f_equal; lia).
  apply (sublist.Forall_Znth _ _ i) in H; [exact H | rewrite Zlength_sublist by lia; lia].
Qed.

(** ** For the callers of update_fg_62 and update_fg_62_var *)

(** The value of limbs as the postconditions of these functions describe them. With the
    divisibility by 2^62, this is the range that the next call requires of the results. *)
Lemma s62_val_range_post : forall l len, 1 <= len <= Zlength l ->
  fg_limbs_ok (sublist 0 len l) ->
  Forall (fun a => 0 <= a < 2^62) (sublist 0 (len - 1) l) ->
  - 2^(62 * len) <= s62_val (sublist 0 len l) < 2^(62 * len).
Proof.
  intros l len Hlen Hfg Hpos.
  pose proof (fg_limbs_Znth l len (len - 1) ltac:(lia) ltac:(lia) Hfg) as Htop.
  pose proof (s62_val_range_pos _ Hpos) as Hlow.
  rewrite Zlength_sublist in Hlow by lia.
  replace (sublist 0 len l) with (sublist 0 (len - 1 + 1) l) by (f_equal; lia).
  rewrite s62_val_sublist_snoc by lia.
  replace (62 * len) with (62 * (len - 1 + 1)) by lia.
  rewrite pow62_succ by lia.
  replace (len - 1 - 0) with (len - 1) in Hlow by lia.
  pose proof (pow62_pos (len - 1) ltac:(lia)).
  nia.
Qed.

(** Divsteps keep f and g in a range [-B, B). *)
Lemma edivstep_range : forall B s, - B <= dst_f s < B -> - B <= dst_g s < B ->
  - B <= dst_f (edivstep s) < B /\ - B <= dst_g (edivstep s) < B.
Proof.
  intros B [[eta f] g]. unfold dst_f, dst_g, edivstep; cbn [fst snd]. intros Hf Hg.
  destruct (andb (eta <? 0) (Z.odd g)); cbn [fst snd].
  - split; [lia|].
    split; [apply Z.div_le_lower_bound; lia | apply Z.div_lt_upper_bound; lia].
  - split; [lia|].
    pose proof (Z.mod_pos_bound g 2 ltac:(lia)).
    assert (Hc : g mod 2 = 0 \/ g mod 2 = 1) by lia.
    destruct Hc as [-> | ->];
      (split; [apply Z.div_le_lower_bound; lia | apply Z.div_lt_upper_bound; lia]).
Qed.

Lemma hdivstep_range : forall B s, - B <= dst_f s < B -> - B <= dst_g s < B ->
  - B <= dst_f (hdivstep s) < B /\ - B <= dst_g (hdivstep s) < B.
Proof.
  intros B [[zeta f] g]. unfold dst_f, dst_g, hdivstep; cbn [fst snd]. intros Hf Hg.
  destruct (andb (zeta <? 0) (Z.odd g)); cbn [fst snd].
  - split; [lia|].
    split; [apply Z.div_le_lower_bound; lia | apply Z.div_lt_upper_bound; lia].
  - split; [lia|].
    pose proof (Z.mod_pos_bound g 2 ltac:(lia)).
    assert (Hc : g mod 2 = 0 \/ g mod 2 = 1) by lia.
    destruct Hc as [-> | ->];
      (split; [apply Z.div_le_lower_bound; lia | apply Z.div_lt_upper_bound; lia]).
Qed.

Lemma edivsteps_range : forall B n s, - B <= dst_f s < B -> - B <= dst_g s < B ->
  - B <= dst_f (edivsteps n s) < B /\ - B <= dst_g (edivsteps n s) < B.
Proof.
  intros B n s Hf Hg. induction n as [|n IH]; [split; assumption|].
  change (edivsteps (S n) s) with (edivstep (edivsteps n s)).
  destruct IH. apply edivstep_range; assumption.
Qed.

Lemma hdivsteps_range : forall B n s, - B <= dst_f s < B -> - B <= dst_g s < B ->
  - B <= dst_f (hdivsteps n s) < B /\ - B <= dst_g (hdivsteps n s) < B.
Proof.
  intros B n s Hf Hg. induction n as [|n IH]; [split; assumption|].
  change (hdivsteps (S n) s) with (hdivstep (hdivsteps n s)).
  destruct IH. apply hdivstep_range; assumption.
Qed.

(** The two range preconditions of [update_fg_62_spec] and [update_fg_62_var_spec], from an
    equation as the specifications of the divsteps functions give it. *)
Lemma update_fg_range_pre : forall x f' P,
  x = 2^62 * f' -> - P <= f' < P -> - 2^62 * P <= x < 2^62 * P.
Proof. intros. lia. Qed.

(** ** One row of the matrix: the limbs written so far and the accumulator *)

(** [row_inv a b lf lg l0 i lo c]: before the iteration [i] of the loop. [lf], [lg] are the limbs
    of f and g at the start, [l0] those of the number that is overwritten ([lf] or [lg]), [lo]
    its limbs now and [c] the accumulator. *)
Definition row_inv (a b : Z) (lf lg l0 : list Z) (i : Z) (lo : list Z) (c : Z) : Prop :=
  Zlength lo = 9 /\
  sublist (i - 1) 9 lo = sublist (i - 1) 9 l0 /\
  Forall (fun x => 0 <= x < 2^62) (sublist 0 (i - 1) lo) /\
  c * 2^(62 * i) + 2^62 * s62_val (sublist 0 (i - 1) lo) =
  a * s62_val (sublist 0 i lf) + b * s62_val (sublist 0 i lg).

Lemma row_inv_Zlength : forall a b lf lg l0 i lo c,
  row_inv a b lf lg l0 i lo c -> Zlength lo = 9.
Proof. intros * H. exact (proj1 H). Qed.

(** The limbs that are still to be read are those of the start. *)
Lemma row_inv_Znth : forall a b lf lg l0 i lo c j,
  row_inv a b lf lg l0 i lo c -> Zlength l0 = 9 -> 1 <= i -> i - 1 <= j < 9 ->
  Znth j lo = Znth j l0.
Proof.
  intros * (Hlen & Hsame & _) Hl0 Hi Hj.
  replace (Znth j lo) with (Znth (j - (i - 1)) (sublist (i - 1) 9 lo))
    by (rewrite Znth_sublist by lia; f_equal; lia).
  rewrite Hsame. rewrite Znth_sublist by lia. f_equal; lia.
Qed.

Lemma row_inv_init : forall a b lf lg l0 len,
  1 <= len <= 9 -> Zlength lf = 9 -> Zlength lg = 9 -> Zlength l0 = 9 ->
  (2^62 | a * s62_val (sublist 0 len lf) + b * s62_val (sublist 0 len lg)) ->
  row_inv a b lf lg l0 1 l0 ((a * Znth 0 lf + b * Znth 0 lg) / 2^62).
Proof.
  intros a b lf lg l0 len Hlen Hlf Hlg Hl0 Hdiv.
  assert (Hsplit : forall l, Zlength l = 9 ->
            s62_val (sublist 0 len l) = Znth 0 l + 2^62 * s62_val (sublist 1 len l)).
  { intros l Hl. rewrite (sublist_split 0 1 len) by lia.
    rewrite s62_val_app, s62_val_sublist_1, Zlength_sublist by lia. reflexivity. }
  rewrite (Hsplit lf Hlf), (Hsplit lg Hlg) in Hdiv.
  assert (Hdiv0 : (2^62 | a * Znth 0 lf + b * Znth 0 lg)).
  { destruct Hdiv as [k Hk].
    exists (k - a * s62_val (sublist 1 len lf) - b * s62_val (sublist 1 len lg)). lia. }
  split; [assumption|]. split; [reflexivity|].
  split; [change (1 - 1) with 0; rewrite sublist_nil; apply Forall_nil|].
  change (1 - 1) with 0. rewrite sublist_nil. change (s62_val []) with 0.
  rewrite !s62_val_sublist_1 by lia.
  change (62 * 1) with 62.
  destruct Hdiv0 as [k Hk]. rewrite Hk, Z.div_mul by lia. lia.
Qed.

Lemma row_inv_step : forall a b lf lg l0 i lo c,
  Zlength lf = 9 -> Zlength lg = 9 -> 1 <= i < 9 ->
  row_inv a b lf lg l0 i lo c ->
  row_inv a b lf lg l0 (i + 1)
    (upd_Znth (i - 1) lo ((c + a * Znth i lf + b * Znth i lg) mod 2^62))
    ((c + a * Znth i lf + b * Znth i lg) / 2^62).
Proof.
  intros a b lf lg l0 i lo c Hlf Hlg Hi (Hlen & Hsame & Hpos & Heq).
  set (c' := c + a * Znth i lf + b * Znth i lg).
  unfold row_inv. replace (i + 1 - 1) with i by lia.
  assert (Hpre : sublist 0 i (upd_Znth (i - 1) lo (c' mod 2^62)) =
                 sublist 0 (i - 1) lo ++ [c' mod 2^62]).
  { rewrite (sublist_split 0 (i - 1) i) by (rewrite ?upd_Znth_Zlength; lia).
    rewrite sublist_upd_Znth_l by lia.
    rewrite (sublist_one (i - 1) i) by (rewrite ?upd_Znth_Zlength; lia).
    rewrite upd_Znth_same by lia. reflexivity. }
  split; [rewrite upd_Znth_Zlength; lia|].
  split.
  { rewrite sublist_upd_Znth_r by lia.
    apply (f_equal (sublist 1 (10 - i))) in Hsame.
    rewrite !sublist_sublist in Hsame by lia.
    replace (1 + (i - 1)) with i in Hsame by lia.
    replace (10 - i + (i - 1)) with 9 in Hsame by lia. exact Hsame. }
  split.
  { rewrite Hpre. apply Forall_app. split; [assumption|].
    apply Forall_cons; [apply Z.mod_pos_bound; lia | apply Forall_nil]. }
  rewrite Hpre, s62_val_app, Zlength_sublist by lia.
  change (s62_val [c' mod 2^62]) with (c' mod 2^62 + 2^62 * 0).
  rewrite !s62_val_sublist_snoc by lia.
  rewrite pow62_succ by lia.
  replace (i - 1 - 0) with (i - 1) by lia.
  assert (HP : 2^(62 * i) = 2^62 * 2^(62 * (i - 1))).
  { rewrite <- pow62_succ by lia. f_equal; lia. }
  set (P := 2^(62 * i)) in *. set (Q := 2^(62 * (i - 1))) in *.
  set (S := s62_val (sublist 0 (i - 1) lo)) in *.
  set (F := s62_val (sublist 0 i lf)) in *. set (G := s62_val (sublist 0 i lg)) in *.
  pose proof (Z.div_mod c' (2^62) ltac:(lia)) as Hdm.
  transitivity (P * (2^62 * (c' / 2^62) + c' mod 2^62) + 2^62 * S); [rewrite HP; ring|].
  rewrite <- Hdm. unfold c'.
  transitivity (c * P + 2^62 * S + P * (a * Znth i lf + b * Znth i lg)); [ring|].
  rewrite Heq. ring.
Qed.

Lemma lin_comb_bound : forall a b x y K B,
  Z.abs a + Z.abs b <= K -> Z.abs x <= B -> Z.abs y <= B -> Z.abs (a * x + b * y) <= K * B.
Proof.
  intros a b x y K B HK Hx Hy.
  eapply Z.le_trans; [apply Z.abs_triangle|]. rewrite !Z.abs_mul.
  pose proof (Z.abs_nonneg a). pose proof (Z.abs_nonneg b).
  pose proof (Z.abs_nonneg x). pose proof (Z.abs_nonneg y).
  assert (Z.abs a * Z.abs x <= Z.abs a * B) by (apply Z.mul_le_mono_nonneg_l; lia).
  assert (Z.abs b * Z.abs y <= Z.abs b * B) by (apply Z.mul_le_mono_nonneg_l; lia).
  assert ((Z.abs a + Z.abs b) * B <= K * B) by (apply Z.mul_le_mono_nonneg_r; lia).
  lia.
Qed.

(** The accumulator is small: about 2^63. *)
Lemma row_inv_bound : forall a b lf lg l0 len i lo c,
  Zlength lf = 9 -> Zlength lg = 9 -> 1 <= i <= len -> len <= 9 ->
  fg_limbs_ok (sublist 0 len lf) -> fg_limbs_ok (sublist 0 len lg) ->
  Z.abs a + Z.abs b <= 2^62 ->
  row_inv a b lf lg l0 i lo c ->
  - 2^64 <= c <= 2^64.
Proof.
  intros a b lf lg l0 len i lo c Hlf Hlg Hi Hlen Hfg Hgg Hab (Hlo & Hsame & Hpos & Heq).
  pose proof (s62_val_range_fg _ (fg_limbs_ok_prefix lf len i ltac:(lia) ltac:(lia) Hfg)) as HF.
  pose proof (s62_val_range_fg _ (fg_limbs_ok_prefix lg len i ltac:(lia) ltac:(lia) Hgg)) as HG.
  pose proof (s62_val_range_pos _ Hpos) as HS.
  rewrite Zlength_sublist in HF, HG, HS by lia.
  replace (i - 0) with i in HF, HG by lia. replace (i - 1 - 0) with (i - 1) in HS by lia.
  assert (HP : 2^(62 * i) = 2^62 * 2^(62 * (i - 1))).
  { rewrite <- pow62_succ by lia. f_equal; lia. }
  pose proof (pow62_pos (i - 1) ltac:(lia)) as HQ.
  set (P := 2^(62 * i)) in *. set (Q := 2^(62 * (i - 1))) in *.
  set (S := s62_val (sublist 0 (i - 1) lo)) in *.
  set (F := s62_val (sublist 0 i lf)) in *. set (G := s62_val (sublist 0 i lg)) in *.
  pose proof (lin_comb_bound a b F G (2^62) (2 * P) Hab ltac:(lia) ltac:(lia)) as HX.
  assert (Hc : - (2^64 * P) <= c * P <= 2^64 * P) by lia.
  assert (0 < P) by lia.
  split.
  - apply (Z.mul_le_mono_pos_r _ _ P); lia.
  - apply (Z.mul_le_mono_pos_r _ _ P); lia.
Qed.

(** The four calls of secp256k1_i128_accum_mul of an iteration do not overflow. *)
Lemma accum_bounds : forall c a b x y,
  - 2^64 <= c <= 2^64 -> Z.abs a + Z.abs b <= 2^62 ->
  - 2^62 <= x < 2^62 -> - 2^62 <= y < 2^62 ->
  - 2^127 <= c + a * x < 2^127 /\ - 2^127 <= c + a * x + b * y < 2^127.
Proof.
  intros c a b x y Hc Hab Hx Hy.
  pose proof (lin_comb_bound a b x y (2^62) (2^62) Hab ltac:(lia) ltac:(lia)) as H1.
  pose proof (lin_comb_bound a 0 x 0 (2^62) (2^62) ltac:(lia) ltac:(lia) ltac:(lia)) as H2.
  replace (a * x + 0 * 0) with (a * x) in H2 by ring.
  lia.
Qed.

(** The first two products. *)
Lemma accum_bounds_0 : forall a b x y,
  Z.abs a + Z.abs b <= 2^62 -> - 2^62 <= x < 2^62 -> - 2^62 <= y < 2^62 ->
  - 2^127 <= a * x + b * y < 2^127.
Proof.
  intros a b x y Hab Hx Hy.
  pose proof (lin_comb_bound a b x y (2^62) (2^62) Hab ltac:(lia) ltac:(lia)). lia.
Qed.

(** After the loop: the accumulator is the top limb. *)
Lemma row_inv_final : forall a b lf lg l0 len lo c,
  1 <= len <= 9 ->
  row_inv a b lf lg l0 len lo c ->
  - 2^62 * 2^(62 * len) <=
    a * s62_val (sublist 0 len lf) + b * s62_val (sublist 0 len lg) < 2^62 * 2^(62 * len) ->
  Zlength (upd_Znth (len - 1) lo c) = 9 /\
  fg_limbs_ok (sublist 0 len (upd_Znth (len - 1) lo c)) /\
  Forall (fun x => 0 <= x < 2^62) (sublist 0 (len - 1) (upd_Znth (len - 1) lo c)) /\
  2^62 * s62_val (sublist 0 len (upd_Znth (len - 1) lo c)) =
    a * s62_val (sublist 0 len lf) + b * s62_val (sublist 0 len lg) /\
  sublist len 9 (upd_Znth (len - 1) lo c) = sublist len 9 l0.
Proof.
  intros a b lf lg l0 len lo c Hlen (Hlo & Hsame & Hpos & Heq) Hrange.
  assert (Hpre : sublist 0 len (upd_Znth (len - 1) lo c) = sublist 0 (len - 1) lo ++ [c]).
  { rewrite (sublist_split 0 (len - 1) len) by (rewrite ?upd_Znth_Zlength; lia).
    rewrite sublist_upd_Znth_l by lia.
    rewrite (sublist_one (len - 1) len) by (rewrite ?upd_Znth_Zlength; lia).
    rewrite upd_Znth_same by lia. reflexivity. }
  pose proof (s62_val_range_pos _ Hpos) as HS.
  rewrite Zlength_sublist in HS by lia.
  replace (len - 1 - 0) with (len - 1) in HS by lia.
  assert (HP : 2^(62 * len) = 2^62 * 2^(62 * (len - 1))).
  { rewrite <- pow62_succ by lia. f_equal; lia. }
  pose proof (pow62_pos (len - 1) ltac:(lia)) as HQ.
  assert (Hc : - 2^62 <= c < 2^62).
  { set (P := 2^(62 * len)) in *. set (Q := 2^(62 * (len - 1))) in *.
    set (S := s62_val (sublist 0 (len - 1) lo)) in *.
    assert (0 < P) by lia.
    assert ((- 2^62 - 1) * P < c * P) by lia.
    assert (c * P < 2^62 * P) by lia.
    split.
    - assert (- 2^62 - 1 < c) by (apply (Z.mul_lt_mono_pos_r P); lia). lia.
    - apply (Z.mul_lt_mono_pos_r P); lia. }
  split; [rewrite upd_Znth_Zlength; lia|].
  split.
  { unfold fg_limbs_ok. rewrite Hpre. apply Forall_app. split.
    - eapply Forall_impl; [|exact Hpos]. cbv beta. intros; lia.
    - apply Forall_cons; [exact Hc | apply Forall_nil]. }
  split; [rewrite sublist_upd_Znth_l by lia; assumption|].
  split.
  { rewrite Hpre, s62_val_app, Zlength_sublist by lia.
    change (s62_val [c]) with (c + 2^62 * 0).
    replace (len - 1 - 0) with (len - 1) by lia.
    rewrite <- Heq, HP. ring. }
  rewrite sublist_upd_Znth_r by lia.
  apply (f_equal (sublist 1 (10 - len))) in Hsame.
  rewrite !sublist_sublist in Hsame by lia.
  replace (1 + (len - 1)) with len in Hsame by lia.
  replace (10 - len + (len - 1)) with 9 in Hsame by lia. exact Hsame.
Qed.

(** ** Machine arithmetic *)

(** The mask: the low 62 bits of the low 64 bits. *)
Lemma land_M62 : forall c, Z.land (c mod 2^64) 4611686018427387903 = c mod 2^62.
Proof.
  intro c. change 4611686018427387903 with (Z.ones 62).
  rewrite Z.land_ones by lia.
  apply Z.mod_mod_divide. exists 4; reflexivity.
Qed.

(** The constant M62, as the symbolic execution leaves it. *)
Lemma M62_val :
  Int64.shru (Int64.repr (-1)) (Int64.repr (Int.unsigned (Int.repr 2))) =
  Int64.repr 4611686018427387903.
Proof. reflexivity. Qed.

(** The stores into the limbs: a masked limb and the top limb. *)
Lemma store_M62 : forall i l c,
  upd_Znth i (map Vlong (map Int64.repr l))
    (Vlong (Int64.and (Int64.repr (c mod 2^64)) (Int64.repr 4611686018427387903))) =
  map Vlong (map Int64.repr (upd_Znth i l (c mod 2^62))).
Proof.
  intros. rewrite and64_repr, land_M62. rewrite <- !upd_Znth_map. reflexivity.
Qed.

Lemma store_i64 : forall i l c,
  upd_Znth i (map Vlong (map Int64.repr l)) (Vlong (Int64.repr c)) =
  map Vlong (map Int64.repr (upd_Znth i l c)).
Proof. intros. rewrite <- !upd_Znth_map. reflexivity. Qed.

Lemma trans_ok_is_i64 : forall u v q r, trans_ok u v q r ->
  is_i64 u /\ is_i64 v /\ is_i64 q /\ is_i64 r.
Proof. unfold trans_ok, is_i64. intros. lia. Qed.

Lemma limb_is_i64 : forall x, - 2^62 <= x < 2^62 -> is_i64 x.
Proof. unfold is_i64. intros. lia. Qed.
