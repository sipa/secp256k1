(** One step of an elliptic curve primality proof (Goldwasser-Kilian, Atkin-Morain) as a test
    that Rocq computes, with the theorem of the Coqprime library that the test is sound.

    [ell_check N x y A B lR F]: N is odd and more than 2; the point (x, y) is on the curve
    y^2 = x^3 + A x + B modulo N; with m = the product of the prime powers of lR (more than
    (N^(1/4) + 1)^2), F m times the point is the point at infinity, and for each prime q of lR
    (F m / q) times the point has a third coordinate that is coprime to N. The arithmetic is
    that of [Z], so the test needs nothing but computation. *)
From Stdlib Require Import ZArith Znumtheory List Lia Bool.
From Coqprime Require Import ZEll.
Local Open Scope Z_scope.

Definition ell_check (N x y A B : Z) (lR : list (positive * positive)) (F : positive) : bool :=
  (2 <? N) && Z.odd N && (4 * N <? (Zpos (Zmullp lR) - 1)^2) &&
  (y^2 mod N =? (x^3 + A * x + B) mod N) &&
  (let a := ntriple x y 1 in
   let isc := nplus N (nmul N (nmul N (nmul N 4 A) A) A) (nmul N (nmul N 27 B) B) in
   let (a1, sc1) := scal N A isc a F in
   let (S1, R1) := psplit lR in
   let (a2, sc2) := scal N A sc1 a1 S1 in
   let (a3, sc3) := scalL N A sc2 a2 R1 in
   match a3 with nzero => Z.gcd sc3 N =? 1 | _ => false end).

Lemma odd_not_div_2 : forall N, Z.odd N = true -> ~ (2 | N).
Proof.
  intros N H [k Hk]. subst N. rewrite Z.odd_mul in H. rewrite andb_comm in H. discriminate H.
Qed.

Theorem ell_check_prime : forall N x y A B lR F,
  (forall p, In p lR -> prime (Zpos (fst p))) ->
  ell_check N x y A B lR F = true -> prime N.
Proof.
  intros N x y A B lR F Hpr H. unfold ell_check in H.
  apply andb_prop in H. destruct H as [H Hs].
  apply andb_prop in H. destruct H as [H Hc].
  apply andb_prop in H. destruct H as [H Hb].
  apply andb_prop in H. destruct H as [H2 Ho].
  apply Z.ltb_lt in H2. apply Z.ltb_lt in Hb. apply Z.eqb_eq in Hc.
  apply odd_not_div_2 in Ho.
  pose proof (@scalL_prime N x y A B H2 Ho lR Hpr F Hb Hc) as HP.
  cbv zeta in HP, Hs.
  destruct (scal N A _ _ F) as [a1 sc1].
  destruct (psplit lR) as [S1 R1].
  destruct (scal N A sc1 a1 S1) as [a2 sc2].
  destruct (scalL N A sc2 a2 R1) as [a3 sc3].
  destruct a3; [|discriminate Hs].
  rewrite Hs in HP. exact HP.
Qed.

(** The case of one prime q. *)
Corollary ell_check_prime1 : forall N x y A B (q F : positive),
  prime (Zpos q) -> ell_check N x y A B ((q, 1%positive) :: nil) F = true -> prime N.
Proof.
  intros N x y A B q F Hq H.
  apply (ell_check_prime N x y A B ((q, 1%positive) :: nil) F); [|exact H].
  intros p [Hp | []]. subst p. exact Hq.
Qed.
