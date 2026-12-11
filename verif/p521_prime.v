(** p = 2^521 - 1 is prime, by the Lucas-Lehmer test for Mersenne numbers of the Coqprime
    library. *)
From Stdlib Require Import ZArith Znumtheory.
From Coqprime Require Import LucasLehmer.
Require Import fv521.Fe.
Local Open Scope Z_scope.

Theorem p521_prime : prime p521.
Proof.
  change p521 with (Mp 521).
  apply LucasTest. vm_compute. reflexivity.
Qed.
