(** The tables secp521r1_pre_g and secp521r1_pre_g_261 of src/secp521r1/precomputed_ecmult.c
    as lists of the coordinates of their entries: [pre_g_list] and [pre_g_261_list].

    The lists are computed ([decode_table] of pg_decode.v) from the initializers of the two
    variables in the Clight program pre_g.v, which clightgen writes for pre_g.c, the
    translation unit that includes precomputed_ecmult.c. Here are the facts about them that
    need no arithmetic modulo p. All proofs are computations. *)
From Stdlib Require Import ZArith List Lia Bool.
From compcert Require Import Integers AST.
Require Import fv521.Fe fv521.pg_curve fv521.pg_decode.
Require fv521.generated.pre_g.
Local Open Scope Z_scope.

Definition pre_g_list : list (Z * Z) := decode_table (gvar_init pre_g.v_secp521r1_pre_g).
Definition pre_g_261_list : list (Z * Z) :=
  decode_table (gvar_init pre_g.v_secp521r1_pre_g_261).

Lemma pre_g_list_eq : pre_g_list = decode_table (gvar_init pre_g.v_secp521r1_pre_g).
Proof. reflexivity. Qed.

Lemma pre_g_261_list_eq :
  pre_g_261_list = decode_table (gvar_init pre_g.v_secp521r1_pre_g_261).
Proof. reflexivity. Qed.

(** The lists have 4096 entries of 521 bits each: tactics other than [vm_compute] must not
    unfold them. *)
#[global] Opaque pre_g_list pre_g_261_list.

(** The initializers are 4096 times 18 words of 64 bits. *)
Lemma pre_g_init64 : forallb is_init_int64 (gvar_init pre_g.v_secp521r1_pre_g) = true.
Proof. vm_cast_no_check (eq_refl true). Qed.

Lemma pre_g_261_init64 : forallb is_init_int64 (gvar_init pre_g.v_secp521r1_pre_g_261) = true.
Proof. vm_cast_no_check (eq_refl true). Qed.

Lemma pre_g_init_Zlength : Zlength (gvar_init pre_g.v_secp521r1_pre_g) = 18 * 4096.
Proof. vm_cast_no_check (eq_refl 73728). Qed.

Lemma pre_g_261_init_Zlength : Zlength (gvar_init pre_g.v_secp521r1_pre_g_261) = 18 * 4096.
Proof. vm_cast_no_check (eq_refl 73728). Qed.

Lemma pre_g_list_length : length pre_g_list = 4096%nat.
Proof. vm_cast_no_check (eq_refl 4096%nat). Qed.

Lemma pre_g_261_list_length : length pre_g_261_list = 4096%nat.
Proof. vm_cast_no_check (eq_refl 4096%nat). Qed.

(** All coordinates are in [0, p). *)
Lemma pre_g_list_coords : forallb coord_ok pre_g_list = true.
Proof. vm_cast_no_check (eq_refl true). Qed.

Lemma pre_g_261_list_coords : forallb coord_ok pre_g_261_list = true.
Proof. vm_cast_no_check (eq_refl true). Qed.
