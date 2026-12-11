(** The entries of the tables secp521r1_pre_g and secp521r1_pre_g_261 of precomputed_ecmult.c
    are the odd multiples of G and of 2^261 G: entry i of [pre_g_list] is (2 i + 1) G and
    entry i of [pre_g_261_list] is (2 i + 1) 2^261 G.

    The first entries are G and 2^261 G (pg_dbl.v), and each entry is the one before it plus
    2 G or 2^262 G (pg_check_g.v, pg_check_g_261.v). *)
From Stdlib Require Import ZArith List Lia Bool.
Require Import fv521.Fe fv521.fe_field fv521.curve fv521.cg_group fv521.Ecm.
Require Import fv521.pg_curve fv521.pg_lists fv521.pg_dbl.
Require Import fv521.pg_check_g fv521.pg_check_g_261.
Local Open Scope Z_scope.

Theorem pre_g_list_mul : forall i, (i < 4096)%nat ->
  pt_eq (aff (nth i pre_g_list (0, 0))) (pt_mul (2 * Z.of_nat i + 1) G521).
Proof.
  intros i Hi. rewrite <- (Z.mul_1_r (2 * Z.of_nat i + 1)).
  apply (chain_mul 1 pg_d1 pre_g_list).
  - rewrite pre_g_first. exact pg_g_mul.
  - exact pg_d1_mul.
  - intros j Hj. rewrite pre_g_list_length in Hj.
    apply (segs_ok_sound pg_d1 1024 4 pre_g_list); [lia | exact pre_g_segs | lia |].
    rewrite pre_g_list_length. exact Hj.
  - rewrite pre_g_list_length. exact Hi.
Qed.

Theorem pre_g_261_list_mul : forall i, (i < 4096)%nat ->
  pt_eq (aff (nth i pre_g_261_list (0, 0))) (pt_mul ((2 * Z.of_nat i + 1) * 2 ^ 261) G521).
Proof.
  intros i Hi.
  apply (chain_mul (2 ^ 261) pg_d261 pre_g_261_list).
  - rewrite pg_g261_eq. exact pg_g261_mul.
  - exact pg_d261_mul.
  - intros j Hj. rewrite pre_g_261_list_length in Hj.
    apply (segs_ok_sound pg_d261 1024 4 pre_g_261_list); [lia | exact pre_g_261_segs | lia |].
    rewrite pre_g_261_list_length. exact Hj.
  - rewrite pre_g_261_list_length. exact Hi.
Qed.
