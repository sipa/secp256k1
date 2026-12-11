(** The points that the test of the tables starts from: 2 G, which is the difference of the
    entries of secp521r1_pre_g, the first entry of secp521r1_pre_g_261, which is 2^261 G, and
    2^262 G, the difference of the entries of that table. The doublings are computed with
    candidates for the quotients and tested ([dbl_iter] and [tangent_ok] of pg_curve.v). *)
From Stdlib Require Import ZArith List Lia Bool.
Require Import fv521.Fe fv521.fe_field fv521.curve fv521.cg_group fv521.Ecm.
Require Import fv521.pg_curve fv521.pg_lists.
Local Open Scope Z_scope.

(** The coordinates of G. *)
Definition pg_g : Z * Z := (gx521, gy521).

Lemma pg_g_mul : pt_eq (aff pg_g) (pt_mul 1 G521).
Proof. change (aff pg_g) with G521. symmetry. apply pt_mul_1. Qed.

(** It is the first entry of secp521r1_pre_g. *)
Lemma pre_g_first : nth 0 pre_g_list (0, 0) = pg_g.
Proof. vm_cast_no_check (eq_refl pg_g). Qed.

(** 2 G. *)
Definition pg_d1 : Z * Z := Eval vm_compute in dbl_cand pg_g.

Lemma pg_d1_ok : tangent_ok pg_g pg_d1 = true.
Proof. vm_cast_no_check (eq_refl true). Qed.

Lemma pg_d1_mul : pt_eq (aff pg_d1) (pt_mul (2 * 1) G521).
Proof. exact (tangent_ok_mul pg_g pg_d1 1 pg_d1_ok pg_g_mul). Qed.

(** The first entry of secp521r1_pre_g_261 is G doubled 261 times. *)
Definition pg_g261 : Z * Z := nth 0 pre_g_261_list (0, 0).

Lemma pg_g261_eq : nth 0 pre_g_261_list (0, 0) = pg_g261.
Proof. reflexivity. Qed.

#[global] Opaque pg_g261.

Lemma pg_g261_ok : dbl_iter 261 pg_g = Some pg_g261.
Proof. vm_cast_no_check (eq_refl (Some pg_g261)). Qed.

Lemma pg_g261_mul : pt_eq (aff pg_g261) (pt_mul (2 ^ 261) G521).
Proof. exact (dbl_iter_sound 261 pg_g pg_g261 1 pg_g261_ok pg_g_mul). Qed.

(** 2^262 G. *)
Definition pg_d261 : Z * Z := Eval vm_compute in dbl_cand pg_g261.

Lemma pg_d261_ok : tangent_ok pg_g261 pg_d261 = true.
Proof. vm_cast_no_check (eq_refl true). Qed.

Lemma pg_d261_mul : pt_eq (aff pg_d261) (pt_mul (2 * 2 ^ 261) G521).
Proof. exact (tangent_ok_mul pg_g261 pg_d261 (2 ^ 261) pg_d261_ok pg_g261_mul). Qed.
