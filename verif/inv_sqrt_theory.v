(** secp521r1_fe_sqrt returns 1 exactly for the squares modulo p.

    p = 2^521 - 1 is 3 modulo 4, and secp521r1_fe_sqrt computes r = x^((p+1)/4) = x^(2^519)
    ([fsqrt]) and returns whether r^2 = x. By Euler's criterion r^2 = x * x^((p-1)/2) is x if x
    is a square modulo p, and -x otherwise. Nothing in this file depends on C or on
    Verifiable C. *)
From Stdlib Require Import ZArith Lia Znumtheory Zpow_facts.
Require Import fv521.Fe fv521.p521_prime fv521.inv_lemmas.
Local Open Scope Z_scope.
Local Open Scope fe_scope.

(** [x] is a square modulo p. *)
Definition is_square (x : Z) : Prop := exists z, z * z == x.

Lemma feq_pow : forall x y n, x == y -> x ^ n == y ^ n.
Proof.
  unfold feq. intros x y n H.
  rewrite (Zpower_mod x n p521), (Zpower_mod y n p521) by exact p521_pos.
  rewrite H. reflexivity.
Qed.

Lemma feq_zero_iff : forall x, x == 0 <-> x mod p521 = 0.
Proof. intro x. unfold feq. rewrite Z.mod_0_l by (unfold p521; lia). reflexivity. Qed.

(** Fermat's little theorem. *)
Lemma fermat : forall x, ~ x == 0 -> x ^ (p521 - 1) == 1.
Proof.
  intros x Hx. unfold feq.
  rewrite Zpower_mod by exact p521_pos.
  rewrite p521_fermat.
  - symmetry. apply Z.mod_1_l. unfold p521; lia.
  - assert (x mod p521 <> 0) by (intro E; apply Hx; apply feq_zero_iff; exact E).
    pose proof (Z.mod_pos_bound x p521 p521_pos). lia.
Qed.

(** The square roots of 1 are 1 and -1, as p is prime. *)
Lemma sqr_one : forall e, e * e == 1 -> e == 1 \/ e == -1.
Proof.
  intros e He. apply feq_iff in He. destruct He as [k Hk].
  assert (Hd : (p521 | (e - 1) * (e + 1))).
  { exists k. replace ((e - 1) * (e + 1)) with (e * e - 1) by ring. rewrite Hk. ring. }
  apply Z.divide_prime_mul in Hd; [|apply prime_alt; exact p521_prime].
  destruct Hd as [[q Hq] | [q Hq]].
  - left. apply (feq_intro _ _ q). lia.
  - right. apply (feq_intro _ _ q). lia.
Qed.

(** The exponent (p-1)/2 of Euler's criterion. *)
Definition euler_exp : Z := 2 ^ 520 - 1.

Lemma euler_exp_nonneg : 0 <= euler_exp.
Proof. unfold euler_exp. lia. Qed.

Lemma euler_exp_double : euler_exp + euler_exp = p521 - 1.
Proof. reflexivity. Qed.

(** 2 * (p+1)/4 = 1 + (p-1)/2 *)
Lemma sqrt_exp_double : 2 ^ 519 + 2 ^ 519 = 1 + euler_exp.
Proof. reflexivity. Qed.

(** x^((p-1)/2) is 1 or -1 for x <> 0. *)
Lemma euler_pm1 : forall x, ~ x == 0 -> x ^ euler_exp == 1 \/ x ^ euler_exp == -1.
Proof.
  intros x Hx. apply sqr_one.
  rewrite <- Z.pow_add_r by exact euler_exp_nonneg.
  rewrite euler_exp_double. apply fermat. exact Hx.
Qed.

(** It is 1 for the squares. *)
Lemma euler_square : forall x z, ~ x == 0 -> z * z == x -> x ^ euler_exp == 1.
Proof.
  intros x z Hx Hz.
  assert (Hz0 : ~ z == 0).
  { intro E. apply Hx. rewrite <- Hz, E. reflexivity. }
  rewrite <- (feq_pow _ _ euler_exp Hz).
  rewrite Z.pow_mul_l, <- Z.pow_add_r by exact euler_exp_nonneg.
  rewrite euler_exp_double. apply fermat. exact Hz0.
Qed.

(** The square of the result of secp521r1_fe_sqrt: x * x^((p-1)/2). *)
Lemma fsqrt_sqr : forall x, fsqrt x * fsqrt x == x * x ^ euler_exp.
Proof.
  intro x. unfold fsqrt. rewrite !feq_mod. apply feq_of_eq.
  rewrite <- Z.pow_add_r by (apply Z.pow_nonneg; lia).
  rewrite sqrt_exp_double.
  rewrite Z.pow_add_r by (try exact euler_exp_nonneg; lia).
  rewrite Z.pow_1_r. reflexivity.
Qed.

Lemma fsqrt_zero : forall x, x == 0 -> fsqrt x * fsqrt x == x.
Proof.
  intros x Hx. rewrite fsqrt_sqr. generalize (x ^ euler_exp). intro e.
  rewrite Hx. reflexivity.
Qed.

(** For a square x, the result of secp521r1_fe_sqrt is a square root of x. *)
Theorem fsqrt_square : forall x, is_square x -> fsqrt x * fsqrt x == x.
Proof.
  intros x [z Hz]. destruct (Z.eq_dec (x mod p521) 0) as [E | E].
  - apply fsqrt_zero. apply feq_zero_iff. exact E.
  - assert (Hx : ~ x == 0) by (intro H; apply E; apply feq_zero_iff; exact H).
    rewrite fsqrt_sqr, (euler_square x z Hx Hz). apply feq_of_eq. ring.
Qed.

(** For a non-square x, it is a square root of -x. *)
Theorem fsqrt_nonsquare : forall x, ~ is_square x -> fsqrt x * fsqrt x == - x.
Proof.
  intros x Hns.
  assert (Hx : ~ x == 0).
  { intro H. apply Hns. exists 0. rewrite H. reflexivity. }
  destruct (euler_pm1 x Hx) as [He | He].
  - exfalso. apply Hns. exists (fsqrt x).
    rewrite fsqrt_sqr, He. apply feq_of_eq. ring.
  - rewrite fsqrt_sqr, He. apply feq_of_eq. ring.
Qed.

(** The return value of secp521r1_fe_sqrt (see [fe_sqrt_spec]) is 1 exactly for the squares
    modulo p. *)
Theorem fsqrt_test : forall x,
  ((fsqrt x * fsqrt x) mod p521 =? x mod p521) = true <-> is_square x.
Proof.
  intro x. rewrite Z.eqb_eq. split.
  - intro H. exists (fsqrt x). exact H.
  - apply fsqrt_square.
Qed.

Corollary fsqrt_test_false : forall x,
  ((fsqrt x * fsqrt x) mod p521 =? x mod p521) = false <-> ~ is_square x.
Proof.
  intro x. rewrite <- fsqrt_test. destruct (_ =? _); split; congruence.
Qed.
