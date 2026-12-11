(** The table secp521r1_ecmult_gen_prec_table of src/secp521r1/precomputed_ecmult_gen.c as a
    list of the coordinates of its entries, row after row: [pre_gen_list].

    The list is computed ([decode_table] of pg_decode.v) from the initializer of the variable
    in the Clight program pre_gen.v, which clightgen writes for pre_gen.c, the translation unit
    that includes precomputed_ecmult_gen.c. Here are the facts about it that need no arithmetic
    modulo p. All proofs are computations. *)
From Stdlib Require Import ZArith List Lia Bool.
From compcert Require Import Integers AST.
Require Import fv521.Fe fv521.pg_curve fv521.pg_decode.
Require fv521.generated.pre_gen.
Local Open Scope Z_scope.

Definition pre_gen_list : list (Z * Z) :=
  decode_table (gvar_init pre_gen.v_secp521r1_ecmult_gen_prec_table).

Lemma pre_gen_list_eq :
  pre_gen_list = decode_table (gvar_init pre_gen.v_secp521r1_ecmult_gen_prec_table).
Proof. reflexivity. Qed.

(** The list has 352 entries of 521 bits each: tactics other than [vm_compute] must not unfold
    it. *)
#[global] Opaque pre_gen_list.

(** The variable is a constant, and its initializer is 352 times 18 words of 64 bits. *)
Lemma pre_gen_volatile : gvar_volatile pre_gen.v_secp521r1_ecmult_gen_prec_table = false.
Proof. reflexivity. Qed.

Lemma pre_gen_readonly : gvar_readonly pre_gen.v_secp521r1_ecmult_gen_prec_table = true.
Proof. reflexivity. Qed.

Lemma pre_gen_init64 :
  forallb is_init_int64 (gvar_init pre_gen.v_secp521r1_ecmult_gen_prec_table) = true.
Proof. vm_cast_no_check (eq_refl true). Qed.

Lemma pre_gen_init_Zlength :
  Zlength (gvar_init pre_gen.v_secp521r1_ecmult_gen_prec_table) = 18 * 352.
Proof. vm_cast_no_check (eq_refl 6336). Qed.

Lemma pre_gen_list_length : length pre_gen_list = 352%nat.
Proof. vm_cast_no_check (eq_refl 352%nat). Qed.

(** All coordinates are in [0, p). *)
Lemma pre_gen_list_coords : forallb coord_ok pre_gen_list = true.
Proof. vm_cast_no_check (eq_refl true). Qed.
