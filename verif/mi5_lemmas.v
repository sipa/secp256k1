(** Arithmetic of secp256k1_modinv64_521_update_de_62 (src/modinv64_impl.h): one row
    (u, v) of the matrix, the integers D and E of the limbs of d and e, the modulus M.

    The function computes (u D + v E + M md) / 2^62, where md is chosen so that the division
    is exact and the result is in (-2M, M) again. *)
From Stdlib Require Import ZArith Lia List.
Import ListNotations.
Local Open Scope Z_scope.

(** The integer that a list of limbs stands for, radix 2^62 ([s62_val] of
    spec_modinv_inner.v). *)
Definition s62 (l : list Z) : Z := fold_right (fun a acc => a + 2^62 * acc) 0 l.

Lemma s62_cons : forall a l, s62 (a :: l) = a + 2^62 * s62 l.
Proof. reflexivity. Qed.

Lemma s62_app : forall l1 l2, s62 (l1 ++ l2) = s62 l1 + 2^(62 * Zlength l1) * s62 l2.
Proof.
  induction l1 as [|a l1 IH]; intro l2.
  - simpl app. change (s62 []) with 0. rewrite Zlength_nil, Z.mul_0_r, Z.pow_0_r. lia.
  - simpl app. rewrite !s62_cons, IH, Zlength_cons.
    replace (62 * Z.succ (Zlength l1)) with (62 + 62 * Zlength l1) by lia.
    rewrite Z.pow_add_r by (pose proof (Zlength_correct l1); lia). ring.
Qed.

Lemma s62_snoc : forall l a, s62 (l ++ [a]) = s62 l + 2^(62 * Zlength l) * a.
Proof. intros. rewrite s62_app, s62_cons. change (s62 []) with 0. f_equal. f_equal. lia. Qed.

Lemma s62_range : forall l, Forall (fun a => 0 <= a < 2^62) l -> 0 <= s62 l < 2^(62 * Zlength l).
Proof.
  induction 1 as [|a l Ha _ IH].
  - rewrite Zlength_nil, Z.mul_0_r, Z.pow_0_r. change (s62 []) with 0. lia.
  - rewrite s62_cons, Zlength_cons.
    replace (62 * Z.succ (Zlength l)) with (62 + 62 * Zlength l) by lia.
    rewrite Z.pow_add_r by (pose proof (Zlength_correct l); lia). nia.
Qed.

(** ** The choice of md *)

(** The first value of md: u if D < 0, plus v if E < 0. *)
Definition md_init (u v D E : Z) : Z := (if D <? 0 then u else 0) + (if E <? 0 then v else 0).

(** The corrected value, with c = u D + v E (of which only the low 62 bits matter) and minv the
    inverse of M modulo 2^62. *)
Definition md_fix (minv c md : Z) : Z := md - (minv * c + md) mod 2^62.

Lemma md_init_range : forall u v D E,
  Z.abs u + Z.abs v <= 2^62 -> - 2^62 <= md_init u v D E <= 2^62.
Proof. intros u v D E H. unfold md_init. destruct (D <? 0), (E <? 0); lia. Qed.

Lemma md_fix_range : forall minv c md,
  - 2^62 <= md <= 2^62 -> - 2^63 < md_fix minv c md <= 2^62.
Proof.
  intros minv c md H. unfold md_fix.
  pose proof (Z.mod_pos_bound (minv * c + md) (2^62) ltac:(lia)). lia.
Qed.

(** The low 62 bits of c + m0 md are zero, where m0 is the lowest limb of M. *)
Lemma md_fix_low : forall minv M m0 c md,
  (minv * M) mod 2^62 = 1 -> m0 mod 2^62 = M mod 2^62 ->
  (c + m0 * md_fix minv c md) mod 2^62 = 0.
Proof.
  intros minv M m0 c md Hinv Hm0. unfold md_fix.
  pose proof (Z_div_mod_eq_full (minv * M) (2^62)) as E1. rewrite Hinv in E1.
  pose proof (Z_div_mod_eq_full (minv * c + md) (2^62)) as E2.
  pose proof (Z_div_mod_eq_full m0 (2^62)) as E3.
  pose proof (Z_div_mod_eq_full M (2^62)) as E4. rewrite <- Hm0 in E4.
  set (k1 := minv * M / 2^62) in *. set (k2 := (minv * c + md) / 2^62) in *.
  set (x := (minv * c + md) mod 2^62) in *.
  set (k3 := m0 / 2^62) in *. set (k4 := M / 2^62) in *. set (y := m0 mod 2^62) in *.
  assert (Em : m0 = M + 2^62 * (k3 - k4)) by lia.
  assert (Ex : md - x = 2^62 * k2 - minv * c) by lia.
  replace (c + m0 * (md - x))
    with ((k2 * m0 - (k3 - k4) * minv * c - k1 * c) * 2^62).
  - apply Z_mod_mult.
  - transitivity (c - (minv * M) * c + 2^62 * (k2 * m0 - (k3 - k4) * minv * c)).
    + rewrite E1. ring.
    + rewrite Ex.
      replace (m0 * (2^62 * k2 - minv * c))
        with (2^62 * k2 * m0 - (M + 2^62 * (k3 - k4)) * minv * c) by (rewrite <- Em; ring).
      ring.
Qed.

(** ** The range of the result *)

Lemma abs_mul_le : forall a b B, Z.abs b <= B -> Z.abs (a * b) <= Z.abs a * B.
Proof. intros a b B H. rewrite Z.abs_mul. apply Z.mul_le_mono_nonneg_l; lia. Qed.

(** With D1 = D or D + M and E1 = E or E + M in (-M, M), and 0 <= x < 2^62:
    u D + v E + M md = u D1 + v E1 - M x, which is in (-2^63 M, 2^62 M). *)
Lemma de_range : forall u v D E M minv c,
  0 < M -> - 2 * M < D < M -> - 2 * M < E < M -> Z.abs u + Z.abs v <= 2^62 ->
  - 2^63 * M < u * D + v * E + M * md_fix minv c (md_init u v D E) < 2^62 * M.
Proof.
  intros u v D E M minv c HM HD HE Huv. unfold md_fix.
  set (md := md_init u v D E).
  pose proof (Z.mod_pos_bound (minv * c + md) (2^62) ltac:(lia)) as Hx.
  set (x := (minv * c + md) mod 2^62) in *.
  set (D1 := if D <? 0 then D + M else D). set (E1 := if E <? 0 then E + M else E).
  assert (HD1 : Z.abs D1 <= M - 1) by (unfold D1; destruct (Z.ltb_spec D 0); lia).
  assert (HE1 : Z.abs E1 <= M - 1) by (unfold E1; destruct (Z.ltb_spec E 0); lia).
  assert (Eq : u * D + v * E + M * (md - x) = u * D1 + v * E1 - M * x).
  { unfold md, md_init, D1, E1. destruct (D <? 0), (E <? 0); ring. }
  rewrite Eq.
  pose proof (abs_mul_le u D1 (M - 1) HD1). pose proof (abs_mul_le v E1 (M - 1) HE1).
  assert (Z.abs u * (M - 1) + Z.abs v * (M - 1) <= 2^62 * (M - 1)) by nia.
  assert (0 <= M * x <= M * (2^62 - 1)) by nia.
  lia.
Qed.

Lemma de_range_div : forall T N M,
  0 < M -> - 2^63 * M < T < 2^62 * M -> 2^62 * N = T -> - 2 * M < N < M.
Proof. intros. lia. Qed.

(** The sign of the number is the sign of its top limb. *)
Lemma sign_top : forall S a, 0 <= S < 2^496 -> (S + 2^496 * a <? 0) = (a <? 0).
Proof. intros S a H. destruct (Z.ltb_spec a 0), (Z.ltb_spec (S + 2^496 * a) 0); lia. Qed.

(** The top limb of a number in (-2M, M). *)
Lemma top_limb_range : forall S c M,
  0 <= S < 2^496 -> M < 2^521 -> - 2 * M < S + 2^496 * c < M -> - 2^62 < c < 2^62.
Proof. intros. lia. Qed.

(** ** The accumulator *)

(** No overflow of the 128-bit accumulator in one step
    c := (c + u di + v ei + mi md) >> 62, and the range of the new c. *)
Lemma acc_bounds : forall c u v di ei mi md,
  - 2^64 <= c <= 2^64 -> Z.abs u + Z.abs v <= 2^62 ->
  - 2^62 < di < 2^62 -> - 2^62 < ei < 2^62 -> - 2^62 < mi < 2^62 -> - 2^63 < md <= 2^62 ->
  - 2^127 <= c + u * di < 2^127 /\
  - 2^127 <= c + u * di + v * ei < 2^127 /\
  - 2^127 <= c + u * di + v * ei + mi * md < 2^127 /\
  - 2^64 <= (c + u * di + v * ei + mi * md) / 2^62 <= 2^64.
Proof.
  intros c u v di ei mi md Hc Huv Hdi Hei Hmi Hmd.
  pose proof (abs_mul_le u di (2^62) ltac:(lia)).
  pose proof (abs_mul_le v ei (2^62) ltac:(lia)).
  assert (Z.abs (mi * md) <= 2^62 * 2^63).
  { rewrite Z.abs_mul. apply Z.mul_le_mono_nonneg; lia. }
  pose proof (Z_div_mod_eq_full (c + u * di + v * ei + mi * md) (2^62)).
  pose proof (Z.mod_pos_bound (c + u * di + v * ei + mi * md) (2^62) ltac:(lia)).
  lia.
Qed.

(** The same for the first limbs, where the accumulator starts from zero. *)
Lemma acc_bounds0 : forall u v d0 e0 m0 md,
  Z.abs u + Z.abs v <= 2^62 ->
  - 2^62 < d0 < 2^62 -> - 2^62 < e0 < 2^62 -> - 2^62 < m0 < 2^62 -> - 2^63 < md <= 2^62 ->
  - 2^127 <= u * d0 + v * e0 < 2^127 /\
  - 2^127 <= u * d0 + v * e0 + m0 * md < 2^127 /\
  - 2^64 <= (u * d0 + v * e0 + m0 * md) / 2^62 <= 2^64.
Proof.
  intros u v d0 e0 m0 md Huv Hd He Hm Hmd.
  pose proof (acc_bounds 0 u v d0 e0 m0 md ltac:(lia) Huv Hd He Hm Hmd) as H.
  rewrite !Z.add_0_l in H. destruct H as (_ & H1 & H2 & H3). auto.
Qed.

(** One step of the carry chain: the output limb o = x mod 2^62 and the new accumulator
    x / 2^62 for x = c + u di + v ei + mi md, where So and P c are the value of the limbs
    written so far and the weight of the accumulator, and Dl, El, Ml the values of the limbs
    of d, e and the modulus that have been used. *)
Lemma row_step : forall u v md P So c Dl El Ml di ei mi,
  2^62 * (So + P * c) = u * Dl + v * El + md * Ml ->
  let x := c + u * di + v * ei + mi * md in
  2^62 * ((So + P * (x mod 2^62)) + (P * 2^62) * (x / 2^62)) =
  u * (Dl + (2^62 * P) * di) + v * (El + (2^62 * P) * ei) + md * (Ml + (2^62 * P) * mi).
Proof.
  intros u v md P So c Dl El Ml di ei mi H x.
  replace (So + P * (x mod 2^62) + P * 2^62 * (x / 2^62)) with (So + P * x)
    by (rewrite (Z_div_mod_eq_full x (2^62)) at 1; ring).
  transitivity (2^62 * (So + P * c) + 2^62 * P * (u * di + v * ei + mi * md));
    [unfold x; ring | rewrite H; ring].
Qed.

(** (a (c mod 2^64) + b) & M62 *)
Lemma mul_add_mod62 : forall a c b, (a * (c mod 2^64) + b) mod 2^62 = (a * c + b) mod 2^62.
Proof.
  intros a c b.
  rewrite (Z_div_mod_eq_full c (2^64)) at 2.
  replace (a * (2^64 * (c / 2^64) + c mod 2^64) + b)
    with (a * (c mod 2^64) + b + (a * (c / 2^64) * 4) * 2^62) by ring.
  rewrite Z_mod_plus_full. reflexivity.
Qed.

Lemma mod64_mod62 : forall c, (c mod 2^64) mod 2^62 = c mod 2^62.
Proof.
  intro c. pose proof (mul_add_mod62 1 c 0) as H. rewrite !Z.mul_1_l, !Z.add_0_r in H. exact H.
Qed.
