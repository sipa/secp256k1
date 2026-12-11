(** Pure facts for the inverse and the square root of the field: the repacking of the limbs
    between radix 2^58 and radix 2^62, the modulus data of the modular inverse, and the inverse
    as a power (Fermat's little theorem). *)
From Stdlib Require Import ZArith Zcomplements List Lia Znumtheory Zpow_facts.
From Coqprime Require Import Euler Zp.
Require Import fv521.Word fv521.Fe fv521.word_lemmas fv521.p521_prime.
Import ListNotations.
Local Open Scope Z_scope.
Local Open Scope fe_scope.

(** ** Repacking limbs *)

(** [(q | y << k) & (2^m - 1)] for [q] below [2^k]. *)
Lemma lor_shl_mask : forall q y k m, 0 <= k <= m -> 0 <= q < 2^k -> 0 <= y ->
  Z.land (Z.lor q (Z.shiftl y k)) (2^m - 1) = q + (y mod 2^(m-k)) * 2^k /\
  0 <= q + (y mod 2^(m-k)) * 2^k < 2^m.
Proof.
  intros q y k m Hk Hq Hy.
  rewrite shiftl_mul, lor_add_disjoint, land_ones by lia.
  assert (HB : 0 < 2^k) by (apply Z.pow_pos_nonneg; lia).
  assert (HC : 0 < 2^(m-k)) by (apply Z.pow_pos_nonneg; lia).
  assert (Hm : 2^m = 2^(m-k) * 2^k) by (rewrite <- Z.pow_add_r by lia; f_equal; lia).
  pose proof (Z.div_mod y (2^(m-k)) ltac:(lia)) as Hd.
  pose proof (Z.mod_pos_bound y (2^(m-k)) HC) as Hr.
  assert (Hb : 0 <= q + (y mod 2^(m-k)) * 2^k < 2^m) by (rewrite Hm; nia).
  split; [|exact Hb].
  assert (Hs : q + y * 2^k = q + (y mod 2^(m-k)) * 2^k + (y / 2^(m-k)) * 2^m).
  { rewrite Hm. remember (y / 2^(m-k)) as d. remember (y mod 2^(m-k)) as r. rewrite Hd. ring. }
  rewrite Hs, Z.mod_add by lia. apply Z.mod_small. exact Hb.
Qed.

(** [x >> s] for [x] below [2^(s+k)]. *)
Lemma shiftr_bound : forall x s k, 0 <= s -> 0 <= k -> 0 <= x < 2^(s+k) ->
  Z.shiftr x s = x / 2^s /\ 0 <= x / 2^s < 2^k.
Proof.
  intros x s k Hs Hk Hx. split; [apply shiftr_div; assumption|].
  assert (0 < 2^s) by (apply Z.pow_pos_nonneg; lia).
  split; [apply Z.div_pos; lia|].
  apply Z.div_lt_upper_bound; [assumption|]. rewrite <- Z.pow_add_r by lia. lia.
Qed.

(** [(x >> s | y << k) & (2^m - 1)], with [s], [k], [m] literals. *)
Lemma repack : forall x y s k m, 0 <= s -> 0 <= k <= m -> 0 <= x < 2^(s+k) -> 0 <= y ->
  Z.land (Z.lor (Z.shiftr x s) (Z.shiftl y k)) (2^m - 1) = x / 2^s + (y mod 2^(m-k)) * 2^k /\
  0 <= x / 2^s + (y mod 2^(m-k)) * 2^k < 2^m.
Proof.
  intros x y s k m Hs Hk Hx Hy.
  destruct (shiftr_bound x s k Hs ltac:(lia) Hx) as [-> Hq].
  apply lor_shl_mask; assumption.
Qed.

(** The limbs that secp521r1_fe_to_signed62 computes. *)
Definition to_signed62_limbs (l : list Z) : list Z :=
  match l with
  | [a0; a1; a2; a3; a4; a5; a6; a7; a8] =>
      [Z.land (Z.lor a0 (Z.shiftl a1 58)) 4611686018427387903;
       Z.land (Z.lor (Z.shiftr a1 4) (Z.shiftl a2 54)) 4611686018427387903;
       Z.land (Z.lor (Z.shiftr a2 8) (Z.shiftl a3 50)) 4611686018427387903;
       Z.land (Z.lor (Z.shiftr a3 12) (Z.shiftl a4 46)) 4611686018427387903;
       Z.land (Z.lor (Z.shiftr a4 16) (Z.shiftl a5 42)) 4611686018427387903;
       Z.land (Z.lor (Z.shiftr a5 20) (Z.shiftl a6 38)) 4611686018427387903;
       Z.land (Z.lor (Z.shiftr a6 24) (Z.shiftl a7 34)) 4611686018427387903;
       Z.land (Z.lor (Z.shiftr a7 28) (Z.shiftl a8 30)) 4611686018427387903;
       Z.land (Z.shiftr a8 32) 33554431]
  | _ => []
  end.

(** The limbs that secp521r1_fe_from_signed62 computes. *)
Definition from_signed62_limbs (v : list Z) : list Z :=
  match v with
  | [v0; v1; v2; v3; v4; v5; v6; v7; v8] =>
      [Z.land v0 288230376151711743;
       Z.land (Z.lor (Z.shiftr v0 58) (Z.shiftl v1 4)) 288230376151711743;
       Z.land (Z.lor (Z.shiftr v1 54) (Z.shiftl v2 8)) 288230376151711743;
       Z.land (Z.lor (Z.shiftr v2 50) (Z.shiftl v3 12)) 288230376151711743;
       Z.land (Z.lor (Z.shiftr v3 46) (Z.shiftl v4 16)) 288230376151711743;
       Z.land (Z.lor (Z.shiftr v4 42) (Z.shiftl v5 20)) 288230376151711743;
       Z.land (Z.lor (Z.shiftr v5 38) (Z.shiftl v6 24)) 288230376151711743;
       Z.land (Z.lor (Z.shiftr v6 34) (Z.shiftl v7 28)) 288230376151711743;
       Z.land (Z.lor (Z.shiftr v7 30) (Z.shiftl v8 32)) 144115188075855871]
  | _ => []
  end.

(** The limbs of a secp256k1_modinv64_521_signed62 that secp521r1_fe_from_signed62 takes. *)
Definition signed62_limbs_range (v : list Z) : Prop := Forall (fun a => 0 <= a < 2^62) v.

Ltac use_repack x y s k m :=
  let E := fresh "E" in let B := fresh "B" in
  destruct (repack x y s k m ltac:(lia) ltac:(lia) ltac:(simpl Z.add; lia) ltac:(lia)) as [E B];
  change (2^m - 1) with ltac:(let c := eval compute in (2^m - 1) in exact c) in E;
  simpl Z.sub in E, B.

(** The limbs of radix 2^62 of a normalized field element: all in [0, 2^62), same value. *)
Lemma to_signed62_correct : forall l, fe_norm l ->
  Zlength (to_signed62_limbs l) = 9 /\ signed62_limbs_range (to_signed62_limbs l) /\
  signed62_val (to_signed62_limbs l) = feval l.
Proof.
  intros l (a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & -> & H0 & H1 & H2 & H3 & H4 & H5 & H6
            & H7 & H8 & Hv).
  assert (H8' : a8 < 2^57) by (unfold feval, p521 in Hv; lia).
  unfold to_signed62_limbs. split; [reflexivity|].
  destruct (lor_shl_mask a0 a1 58 62 ltac:(lia) ltac:(lia) ltac:(lia)) as [E0 B0].
  change (2^62 - 1) with 4611686018427387903 in E0. simpl Z.sub in E0, B0.
  use_repack a1 a2 4 54 62. use_repack a2 a3 8 50 62. use_repack a3 a4 12 46 62.
  use_repack a4 a5 16 42 62. use_repack a5 a6 20 38 62. use_repack a6 a7 24 34 62.
  use_repack a7 a8 28 30 62.
  assert (E8 : Z.land (Z.shiftr a8 32) 33554431 = a8 / 2^32).
  { change 33554431 with (2^25 - 1). rewrite land_ones, shiftr_div by lia.
    apply Z.mod_small. split; [apply Z.div_pos; lia|].
    apply Z.div_lt_upper_bound; lia. }
  rewrite E0, E, E1, E2, E3, E4, E5, E6, E8.
  split.
  - unfold signed62_limbs_range. repeat (apply Forall_cons; [lia|]).
    apply Forall_cons; [|apply Forall_nil].
    split; [apply Z.div_pos; lia | apply Z.div_lt_upper_bound; lia].
  - unfold signed62_val, feval. Z.div_mod_to_equations. lia.
Qed.

(** The limbs of radix 2^58 of a value below p: normalized, same value. *)
Lemma from_signed62_correct : forall v0 v1 v2 v3 v4 v5 v6 v7 v8,
  signed62_limbs_range [v0; v1; v2; v3; v4; v5; v6; v7; v8] ->
  0 <= signed62_val [v0; v1; v2; v3; v4; v5; v6; v7; v8] < p521 ->
  fe_norm (from_signed62_limbs [v0; v1; v2; v3; v4; v5; v6; v7; v8]) /\
  feval (from_signed62_limbs [v0; v1; v2; v3; v4; v5; v6; v7; v8]) =
  signed62_val [v0; v1; v2; v3; v4; v5; v6; v7; v8].
Proof.
  intros v0 v1 v2 v3 v4 v5 v6 v7 v8 Hr Hv. unfold signed62_limbs_range in Hr.
  repeat match goal with
  | H : Forall _ (_ :: _) |- _ => apply Forall_cons_iff in H; destruct H as [? H]
  end.
  assert (H8' : v8 < 2^25) by (unfold signed62_val, p521 in Hv; lia).
  unfold from_signed62_limbs.
  assert (E0 : Z.land v0 288230376151711743 = v0 mod 2^58) by apply land_M58.
  use_repack v0 v1 58 4 58. use_repack v1 v2 54 8 58. use_repack v2 v3 50 12 58.
  use_repack v3 v4 46 16 58. use_repack v4 v5 42 20 58. use_repack v5 v6 38 24 58.
  use_repack v6 v7 34 28 58. use_repack v7 v8 30 32 57.
  rewrite E0, E, E1, E2, E3, E4, E5, E6, E7.
  assert (Hval : feval [v0 mod 2^58; v0 / 2^58 + v1 mod 2^54 * 2^4;
                        v1 / 2^54 + v2 mod 2^50 * 2^8; v2 / 2^50 + v3 mod 2^46 * 2^12;
                        v3 / 2^46 + v4 mod 2^42 * 2^16; v4 / 2^42 + v5 mod 2^38 * 2^20;
                        v5 / 2^38 + v6 mod 2^34 * 2^24; v6 / 2^34 + v7 mod 2^30 * 2^28;
                        v7 / 2^30 + v8 mod 2^25 * 2^32]
                 = signed62_val [v0; v1; v2; v3; v4; v5; v6; v7; v8]).
  { unfold signed62_val, feval. rewrite (Z.mod_small v8 (2^25)) by lia.
    Z.div_mod_to_equations. lia. }
  split; [|exact Hval].
  do 9 eexists. split; [reflexivity|].
  rewrite Hval. pose proof (Z.mod_pos_bound v0 (2^58) ltac:(lia)). lia.
Qed.

(** ** The modulus data of the modular inverse *)

Definition modinfo_fe_limbs : list Z := [-1; 0; 0; 0; 0; 0; 0; 0; 33554432].
Definition modinfo_fe_inv62 : Z := 4611686018427387903.

Lemma modinfo_fe_limbs_range : Forall (fun a => - 2^62 < a < 2^62) modinfo_fe_limbs.
Proof. unfold modinfo_fe_limbs. repeat (apply Forall_cons; [lia|]). apply Forall_nil. Qed.

Lemma modinfo_fe_limbs_val : signed62_val modinfo_fe_limbs = p521.
Proof. reflexivity. Qed.

Lemma modinfo_fe_inv62_range : 0 <= modinfo_fe_inv62 < 2^62.
Proof. unfold modinfo_fe_inv62. lia. Qed.

Lemma modinfo_fe_inv62_correct : (modinfo_fe_inv62 * p521) mod 2^62 = 1.
Proof. reflexivity. Qed.

Lemma p521_range : 3 <= p521 < 2^521.
Proof. unfold p521. lia. Qed.

Lemma p521_odd : Z.odd p521 = true.
Proof. reflexivity. Qed.

(** ** The inverse *)

Lemma p521_rel_prime : forall x, 0 < x < p521 -> rel_prime x p521.
Proof. intros x Hx. destruct p521_prime as [_ H]. apply H. lia. Qed.

Lemma p521_gcd : forall x, 0 < x < p521 -> Z.gcd x p521 = 1.
Proof.
  intros x Hx. apply rel_prime_iff_coprime. apply p521_rel_prime. assumption.
Qed.

(** Fermat's little theorem for p. *)
Lemma p521_fermat : forall x, 0 < x < p521 -> x ^ (p521 - 1) mod p521 = 1.
Proof.
  intros x Hx. rewrite <- (prime_phi_n_minus_1 p521 p521_prime).
  apply phi_power_is_1; [lia|]. apply p521_rel_prime. assumption.
Qed.

Lemma finv_mod : forall x, finv (x mod p521) = finv x.
Proof.
  intro x. unfold finv. symmetry. apply Zpower_mod. exact p521_pos.
Qed.

Lemma finv_feq : forall x x', x == x' -> finv x = finv x'.
Proof. intros x x' H. rewrite <- (finv_mod x), <- (finv_mod x'). f_equal. exact H. Qed.

(** The result of the modular inverse, as secp256k1_modinv64_521 specifies it, is x^(p-2). *)
Lemma modinv_result_finv : forall x y xa,
  0 <= x < p521 -> x == xa -> 0 <= y < p521 ->
  (x = 0 -> y = 0) -> (x <> 0 -> (y * x) mod p521 = 1) ->
  y == finv xa.
Proof.
  intros x y xa Hx Hxa Hy H0 H1.
  rewrite <- (finv_feq x xa Hxa).
  assert (Hp : p521 <> 0) by (pose proof p521_pos; lia).
  assert (E : y = finv x); [|rewrite E; reflexivity].
  unfold finv. destruct (Z.eq_dec x 0) as [->|Hnz].
  - rewrite (H0 eq_refl). rewrite Z.pow_0_l by (unfold p521; lia). reflexivity.
  - specialize (H1 Hnz).
    pose proof (p521_fermat x ltac:(lia)) as HF.
    replace (p521 - 1) with (1 + (p521 - 2)) in HF by ring.
    rewrite Z.pow_add_r, Z.pow_1_r in HF by (unfold p521; lia).
    rewrite <- (Z.mod_small y p521) at 1 by assumption.
    rewrite <- (Z.mul_1_r y) at 1. rewrite <- HF.
    rewrite Z.mul_mod_idemp_r by assumption.
    rewrite Z.mul_assoc. rewrite <- Z.mul_mod_idemp_l by assumption.
    rewrite H1. rewrite Z.mul_1_l. reflexivity.
Qed.

(** ** The square root *)

Lemma fsqrt_feq_pow : forall x, x ^ (2 ^ 519) == fsqrt x.
Proof. intro x. unfold fsqrt. symmetry. apply feq_mod. Qed.
