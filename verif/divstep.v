(** The "divsteps" of the safegcd algorithm (Bernstein and Yang, "Fast constant-time gcd
    computation and modular inversion"), as src/modinv64_impl.h uses them, on integers.

    A state is (e, f, g) with f odd. The C code has two variants, which differ in the counter:
    - [edivstep], with eta = - delta, where delta is the counter of the paper (which starts at 1);
      used by secp256k1_modinv64_divsteps_62_var.
    - [hdivstep], with zeta = - (delta + 1/2), for the variant where delta starts at 1/2;
      used by secp256k1_modinv64_521_divsteps_61. *)
From Stdlib Require Import ZArith.
Local Open Scope Z_scope.

Definition dstate : Type := Z * Z * Z.

Definition dst_e (s : dstate) : Z := fst (fst s).
Definition dst_f (s : dstate) : Z := snd (fst s).
Definition dst_g (s : dstate) : Z := snd s.

Definition edivstep (s : dstate) : dstate :=
  let '(eta, f, g) := s in
  if andb (eta <? 0) (Z.odd g) then (- eta - 1, g, (g - f) / 2)
  else (eta - 1, f, (g + (g mod 2) * f) / 2).

Definition hdivstep (s : dstate) : dstate :=
  let '(zeta, f, g) := s in
  if andb (zeta <? 0) (Z.odd g) then (- zeta - 2, g, (g - f) / 2)
  else (zeta - 1, f, (g + (g mod 2) * f) / 2).

Definition edivsteps (n : nat) (s : dstate) : dstate := Nat.iter n edivstep s.
Definition hdivsteps (n : nat) (s : dstate) : dstate := Nat.iter n hdivstep s.

(** The number of [hdivstep]s that secp256k1_modinv64_521 performs (20 times 61) brings g to 0,
    for an odd f below 2^521 and 0 <= g < f. This is the statement that the comment in that
    function refers to; cv_converge.v proves it ([hdivsteps_converge_holds]). *)
Definition hdivsteps_converge : Prop :=
  forall f g, Z.odd f = true -> 0 <= g < f -> f < 2^521 ->
  dst_g (hdivsteps 1220 (-1, f, g)) = 0.
