(** The order n of the group of secp521r1 is prime.

    gen_n521_prime.py wrote this file. The proof is a chain of 24 elliptic curve steps
    (Goldwasser-Kilian, Atkin-Morain; the curves and points come from PARI's primecert), each
    "N is prime if q is" for a smaller q, down to a prime of 51 bits, which has a Pocklington
    certificate. Rocq checks every step by computation with the integers of its standard
    library (ecpp_check.v, and PocklingtonCertificat of the Coqprime library), so nothing about
    the programs that found the certificate is assumed. The steps are in the files
    n521_prime_1.v to n521_prime_6.v. *)
From Stdlib Require Import ZArith Znumtheory List.
From Coqprime Require Import PocklingtonCertificat.
Require Import fv521.Sc.
Require Import fv521.generated.n521_prime_1 fv521.generated.n521_prime_2 fv521.generated.n521_prime_3 fv521.generated.n521_prime_4 fv521.generated.n521_prime_5 fv521.generated.n521_prime_6.
Local Open Scope positive_scope.

Lemma prime_2' : prime 2.
Proof. apply prime_alt, Z.prime_2. Qed.

Lemma ecpp_last : prime 1694583238679971.
Proof.
  apply (Pocklington_refl
    (Pock_certif 1694583238679971 2 ((1455489911,1)::(197,2)::(5,1)::(3,1)::(2,1)::nil) 1)
    ((Pock_certif 1455489911 7 ((131,1)::(103,1)::(67,1)::(23,1)::(7,1)::(5,1)::(2,1)::nil) 1) ::
     (Pock_certif 197 2 ((7,2)::(2,2)::nil) 1) ::
     (Pock_certif 131 2 ((13,1)::(5,1)::(2,1)::nil) 1) ::
     (Pock_certif 103 5 ((17,1)::(3,1)::(2,1)::nil) 1) ::
     (Pock_certif 67 2 ((11,1)::(3,1)::(2,1)::nil) 1) ::
     (Pock_certif 23 5 ((11,1)::(2,1)::nil) 1) ::
     (Pock_certif 17 3 ((2,4)::nil) 1) ::
     (Pock_certif 13 2 ((3,1)::(2,2)::nil) 1) ::
     (Pock_certif 11 2 ((5,1)::(2,1)::nil) 1) ::
     (Pock_certif 7 3 ((3,1)::(2,1)::nil) 1) ::
     (Pock_certif 5 2 ((2,2)::nil) 1) ::
     (Pock_certif 3 2 ((2,1)::nil) 1) ::
     (Proof_certif 2 prime_2') ::
     nil)).
  vm_cast_no_check (eq_refl true).
Qed.

Theorem n521_prime : prime n521.
Proof.
  apply n521_prime_1.ecpp_step_0.
  apply n521_prime_2.ecpp_step_1.
  apply n521_prime_3.ecpp_step_2.
  apply n521_prime_4.ecpp_step_3.
  apply n521_prime_5.ecpp_step_4.
  apply n521_prime_6.ecpp_step_5.
  apply n521_prime_6.ecpp_step_6.
  apply n521_prime_5.ecpp_step_7.
  apply n521_prime_4.ecpp_step_8.
  apply n521_prime_3.ecpp_step_9.
  apply n521_prime_2.ecpp_step_10.
  apply n521_prime_1.ecpp_step_11.
  apply n521_prime_6.ecpp_step_12.
  apply n521_prime_5.ecpp_step_13.
  apply n521_prime_4.ecpp_step_14.
  apply n521_prime_1.ecpp_step_15.
  apply n521_prime_2.ecpp_step_16.
  apply n521_prime_3.ecpp_step_17.
  apply n521_prime_5.ecpp_step_18.
  apply n521_prime_2.ecpp_step_19.
  apply n521_prime_6.ecpp_step_20.
  apply n521_prime_3.ecpp_step_21.
  apply n521_prime_3.ecpp_step_22.
  apply n521_prime_4.ecpp_step_23.
  exact ecpp_last.
Qed.
