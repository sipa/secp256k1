(** 1220 [hdivstep]s bring g to 0 for an odd f < 2^521 and 0 <= g < f: the number of steps of
    secp256k1_modinv64_521 suffices.

    The proof is a computation with the checker of cv_check.v ([conv_ok], with the soundness
    theorem [conv_ok_sound]). An over-approximation of the reachable (f, g), one convex polygon
    for every value of zeta, rounded outwards to a grid of at most 8 bits per coordinate, is
    followed for 1220 steps, and every step is checked. With this grid all polygons are inside
    |g| < 1 after 1207 steps (with exact hulls: after 1201 steps, the number that the comment in
    the C code cites).

    The computation takes about 17 minutes. *)
From Stdlib Require Import ZArith List Lia.
From fv521 Require Import divstep cv_hull cv_check.
Local Open Scope Z_scope.

Lemma conv_521 : conv_ok 8 1220 521 = true.
Proof. vm_cast_no_check (eq_refl true). Qed.

Theorem hdivsteps_converge_holds : hdivsteps_converge.
Proof. exact (conv_ok_sound 8 1220 521 ltac:(lia) conv_521). Qed.

Print Assumptions hdivsteps_converge_holds.
