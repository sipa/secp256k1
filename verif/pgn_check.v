(** secp521r1_ecmult_gen_prec_table passes the test of pgn_comb.v ([eg_list_check]): its 11
    rows of 32 entries are the multiples of G/2 that secp521r1_ecmult_gen_gej takes them for.
    The proof is one computation: 528 doublings of G, each with a candidate for a quotient
    that is tested, and 363 equations of a chord or of the curve. *)
From Stdlib Require Import ZArith List Bool Lia.
Require Import fv521.pg_curve fv521.pgn_comb fv521.pgn_lists.

Lemma pre_gen_list_check : eg_list_check pre_gen_list = true.
Proof. vm_cast_no_check (eq_refl true). Qed.
