(** The integers modulo the order of the group of secp521r1, and the limbs of a scalar
    (src/secp521r1/scalar_9x64.h). Mathematics only; no C code here. *)
From Stdlib Require Import ZArith Lia List.
Import ListNotations.
Local Open Scope Z_scope.

(** The number n that the standards give as the order of the group of secp521r1 (SEC 2,
    FIPS 186). n521_prime.v proves that it is prime, and curve_order.v that it is the number of
    points of the curve. Nothing here uses either. *)
Definition n521 : Z :=
  6864797660130609714981900799081393217269435300143305409394463459185543183397655394245057746333217197532963996371363321113864768612440380340372808892707005449.

(** c = 2^521 - n, the number that the reduction modulo n multiplies with. *)
Definition sc_c : Z := 2^521 - n521.

Lemma n521_range : 2^520 < n521 < 2^521.
Proof. split; reflexivity. Qed.

Lemma n521_pos : 0 < n521.
Proof. reflexivity. Qed.

Lemma sc_c_range : 0 < sc_c < 2^259.
Proof. split; reflexivity. Qed.

Lemma n521_eq : n521 = 2^521 - sc_c.
Proof. reflexivity. Qed.

(** 2^521 is c modulo n: this is what the reduction uses. *)
Lemma pow521_mod : 2^521 mod n521 = sc_c.
Proof. reflexivity. Qed.

(** ** Limbs *)

(** The integer that limbs of 64 bits stand for, least significant limb first. *)
Fixpoint limbs_val (l : list Z) : Z :=
  match l with
  | [] => 0
  | a :: l' => a + 2^64 * limbs_val l'
  end.

Lemma limbs_val_app : forall l1 l2,
  limbs_val (l1 ++ l2) = limbs_val l1 + 2^(64 * Z.of_nat (length l1)) * limbs_val l2.
Proof.
  induction l1 as [|a l1 IH]; intro l2.
  - cbn [app limbs_val length]. change (2 ^ (64 * Z.of_nat 0)) with 1. lia.
  - cbn [app limbs_val length]. rewrite IH.
    replace (64 * Z.of_nat (S (length l1))) with (64 + 64 * Z.of_nat (length l1)) by lia.
    rewrite Z.pow_add_r by lia. ring.
Qed.

Lemma limbs_val_range : forall l, Forall (fun a => 0 <= a < 2^64) l ->
  0 <= limbs_val l < 2^(64 * Z.of_nat (length l)).
Proof.
  induction 1 as [|a l Ha _ IH].
  - cbn [limbs_val length]. change (2 ^ (64 * Z.of_nat 0)) with 1. lia.
  - cbn [limbs_val length].
    replace (64 * Z.of_nat (S (length l))) with (64 + 64 * Z.of_nat (length l)) by lia.
    rewrite Z.pow_add_r by lia.
    assert (HB : 0 < 2^64) by reflexivity.
    set (B := 2^64) in *. set (P := 2 ^ (64 * Z.of_nat (length l))) in *. nia.
Qed.

(** Limbs are determined by their value. *)
Lemma limbs_val_inj : forall l1 l2, length l1 = length l2 ->
  Forall (fun a => 0 <= a < 2^64) l1 -> Forall (fun a => 0 <= a < 2^64) l2 ->
  limbs_val l1 = limbs_val l2 -> l1 = l2.
Proof.
  induction l1 as [|a l1 IH]; intros [|b l2] Hlen H1 H2 Hv; try discriminate Hlen.
  - reflexivity.
  - inversion H1 as [|? ? Ha H1']; inversion H2 as [|? ? Hb H2']; subst.
    cbn [limbs_val] in Hv. injection Hlen as Hlen.
    assert (HB : 0 < 2^64) by reflexivity.
    set (B := 2^64) in *.
    assert (Hab : a = b).
    { assert (a mod B = b mod B) as Hm.
      { rewrite <- (Z.mod_add a (limbs_val l1) B), <- (Z.mod_add b (limbs_val l2) B) by lia.
        f_equal. lia. }
      rewrite !Z.mod_small in Hm by lia. exact Hm. }
    subst b. f_equal. apply IH; auto. nia.
Qed.

(** The [k] limbs of [x]: the inverse of [limbs_val] for 0 <= x < 2^(64 k). *)
Fixpoint limbs_of (k : nat) (x : Z) : list Z :=
  match k with
  | O => []
  | S k' => x mod 2^64 :: limbs_of k' (x / 2^64)
  end.

Lemma limbs_of_length : forall k x, length (limbs_of k x) = k.
Proof. induction k; intro x; cbn [limbs_of length]; [reflexivity | rewrite IHk; reflexivity]. Qed.

Lemma limbs_of_range : forall k x, Forall (fun a => 0 <= a < 2^64) (limbs_of k x).
Proof.
  induction k; intro x; cbn [limbs_of]; constructor; [|apply IHk].
  apply Z.mod_pos_bound. reflexivity.
Qed.

Lemma limbs_val_limbs_of : forall k x, limbs_val (limbs_of k x) = x mod 2^(64 * Z.of_nat k).
Proof.
  induction k as [|k IH]; intro x; cbn [limbs_of limbs_val].
  - change (2 ^ (64 * Z.of_nat 0)) with 1. rewrite Z.mod_1_r. reflexivity.
  - rewrite IH.
    replace (64 * Z.of_nat (S k)) with (64 + 64 * Z.of_nat k) by lia.
    rewrite Z.pow_add_r by lia.
    assert (HB : 0 < 2^64) by reflexivity.
    assert (HP : 0 < 2 ^ (64 * Z.of_nat k)) by (apply Z.pow_pos_nonneg; lia).
    rewrite Z.rem_mul_r by lia. reflexivity.
Qed.

Lemma limbs_of_limbs_val : forall l, Forall (fun a => 0 <= a < 2^64) l ->
  limbs_of (length l) (limbs_val l) = l.
Proof.
  intros l Hl. apply limbs_val_inj.
  - apply limbs_of_length.
  - apply limbs_of_range.
  - exact Hl.
  - rewrite limbs_val_limbs_of. apply Z.mod_small. apply limbs_val_range. exact Hl.
Qed.

Lemma limbs_of_nth : forall k x i, (i < k)%nat ->
  nth i (limbs_of k x) 0 = (x / 2^(64 * Z.of_nat i)) mod 2^64.
Proof.
  induction k as [|k IH]; intros x i Hi; [lia|].
  destruct i as [|i]; cbn [limbs_of nth].
  - change (2 ^ (64 * Z.of_nat 0)) with 1. rewrite Z.div_1_r. reflexivity.
  - rewrite IH by lia.
    replace (64 * Z.of_nat (S i)) with (64 + 64 * Z.of_nat i) by lia.
    rewrite Z.pow_add_r by lia. rewrite Z.div_div.
    + reflexivity.
    + intro H; discriminate H.
    + apply Z.pow_pos_nonneg; lia.
Qed.

(** The limbs of a scalar: nine limbs. *)
Definition sc_limbs (x : Z) : list Z := limbs_of 9 x.

Lemma sc_limbs_length : forall x, length (sc_limbs x) = 9%nat.
Proof. intro. apply limbs_of_length. Qed.

Lemma sc_limbs_range : forall x, Forall (fun a => 0 <= a < 2^64) (sc_limbs x).
Proof. intro. apply limbs_of_range. Qed.

Lemma limbs_val_sc_limbs : forall x, 0 <= x < 2^576 -> limbs_val (sc_limbs x) = x.
Proof. intros x Hx. unfold sc_limbs. rewrite limbs_val_limbs_of. apply Z.mod_small. exact Hx. Qed.

Lemma sc_limbs_limbs_val : forall l, length l = 9%nat -> Forall (fun a => 0 <= a < 2^64) l ->
  sc_limbs (limbs_val l) = l.
Proof. intros l Hlen Hl. unfold sc_limbs. rewrite <- Hlen. apply limbs_of_limbs_val. exact Hl. Qed.

(** The limbs of the constants of the C code: secp521r1_scalar_order, secp521r1_scalar_order_c
    (2^521 - n; five limbs) and secp521r1_scalar_order_half (n / 2, rounded down). *)
Definition sc_order_limbs : list Z :=
  [13506215149420700681; 4302566813442262958; 9208736750959699408; 5874531763869423211;
   18446744073709551610; 18446744073709551615; 18446744073709551615; 18446744073709551615; 511].
Definition sc_order_c_limbs : list Z :=
  [4940528924288850935; 14144177260267288657; 9238007322749852207; 12572212309840128404; 5].
Definition sc_order_half_limbs : list Z :=
  [6753107574710350340; 2151283406721131479; 13827740412334625512; 2937265881934711605;
   18446744073709551613; 18446744073709551615; 18446744073709551615; 18446744073709551615; 255].

Lemma sc_order_limbs_eq : sc_order_limbs = sc_limbs n521.
Proof. reflexivity. Qed.
Lemma sc_order_c_limbs_eq : sc_order_c_limbs = limbs_of 5 sc_c.
Proof. reflexivity. Qed.
Lemma sc_order_half_limbs_eq : sc_order_half_limbs = sc_limbs (n521 / 2).
Proof. reflexivity. Qed.

(** ** Arithmetic modulo n *)

(** Half of [x] modulo n: n is odd, and (n + 1) / 2 is the inverse of 2. *)
Definition sc_half (x : Z) : Z := (x * ((n521 + 1) / 2)) mod n521.

Lemma sc_half_double : forall x, (2 * sc_half x) mod n521 = x mod n521.
Proof.
  intro x. unfold sc_half.
  rewrite Z.mul_mod_idemp_r by (intro H; discriminate H).
  assert (Hh : 2 * ((n521 + 1) / 2) = n521 + 1) by reflexivity.
  set (h := (n521 + 1) / 2) in *.
  replace (2 * (x * h)) with (x * (2 * h)) by ring. rewrite Hh.
  replace (x * (n521 + 1)) with (x + x * n521) by ring.
  apply Z.mod_add. intro H; discriminate H.
Qed.
