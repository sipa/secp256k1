(** The table of multiples of the generator in src/secp521r1/precomputed_ecmult_gen.c is what
    the specifications of the multiplication of the generator assume ([ecmult_gen_table_at]
    of spec_ecmult_gen.v).

    [pre_gen_list] (pgn_lists.v) is the list of the coordinates of the entries of
    secp521r1_ecmult_gen_prec_table, row after row, computed from the initializer of the
    variable in the Clight program pre_gen.v. That program is what clightgen writes for
    pre_gen.c, a translation unit that only includes precomputed_ecmult_gen.c.
    - [pre_gen_table_ok]: the entry idx of the row blk is the multiple [eg_entry blk idx] of
      G/2 ([eg_table_ok], for the 11 rows of 32 entries of the default configuration).
    - [pre_gen_init_at]: the initial memory of the variable of pre_gen.v gives
      [ecmult_gen_table_at].

    pre_gen.v is a program of its own: fe_ge.v, the program of the other proofs, only declares
    the variable. Its name is the same identifier in both programs ([pre_gen_ident]), and the
    declaration has the type of the definition ([pre_gen_decl]). *)
Require Import fv521.base fv521.curve fv521.spec_ecmult fv521.spec_ecmult_gen.
Require Import fv521.pg_curve fv521.pg_decode fv521.pg_init.
Require Import fv521.pgn_comb fv521.pgn_check.
Require Export fv521.pgn_lists.
Require fv521.generated.pre_gen.

(** ** The entries *)

Lemma eg_table_ok_of_nth : forall l : list (Z * Z),
  length l = 352%nat ->
  (forall blk idx, (blk < 11)%nat -> (idx < 32)%nat ->
     pt_eq (aff (nth (32 * blk + idx) l (0, 0))) (eg_table_pt (Z.of_nat blk) (Z.of_nat idx))) ->
  eg_table_ok l.
Proof.
  intros l Hlen H. split.
  - rewrite Zlength_correct, Hlen. reflexivity.
  - intros blk idx Hblk Hidx.
    change (pt_eq (aff (Znth (32 * blk + idx) l)) (eg_table_pt blk idx)).
    replace (Znth (32 * blk + idx) l) with (nth (32 * Z.to_nat blk + Z.to_nat idx) l (0, 0)).
    + specialize (H (Z.to_nat blk) (Z.to_nat idx) ltac:(lia) ltac:(lia)).
      rewrite !Z2Nat.id in H by lia. exact H.
    + unfold Znth. destruct (Z_lt_dec (32 * blk + idx) 0); [lia|].
      replace (Z.to_nat (32 * blk + idx)) with (32 * Z.to_nat blk + Z.to_nat idx)%nat by lia.
      apply nth_indep. lia.
Qed.

Theorem pre_gen_table_ok : eg_table_ok pre_gen_list.
Proof.
  destruct (eg_list_check_sound pre_gen_list pre_gen_list_check) as [Hlen H].
  exact (eg_table_ok_of_nth pre_gen_list Hlen H).
Qed.

(** ** The initial memory *)

Local Open Scope logic.

(** The variable of pre_gen.v has the name that fe_ge.v declares the table with, and fe_ge.v
    declares it with the type and the attributes that it has in pre_gen.v, and without an
    initializer. *)
Lemma pre_gen_ident :
  pre_gen._secp521r1_ecmult_gen_prec_table = _secp521r1_ecmult_gen_prec_table.
Proof. reflexivity. Qed.

Lemma pre_gen_decl :
  gvar_info v_secp521r1_ecmult_gen_prec_table =
    gvar_info pre_gen.v_secp521r1_ecmult_gen_prec_table /\
  gvar_init v_secp521r1_ecmult_gen_prec_table = [] /\
  gvar_readonly v_secp521r1_ecmult_gen_prec_table =
    gvar_readonly pre_gen.v_secp521r1_ecmult_gen_prec_table /\
  gvar_volatile v_secp521r1_ecmult_gen_prec_table =
    gvar_volatile pre_gen.v_secp521r1_ecmult_gen_prec_table.
Proof. repeat split. Qed.

(** The initial memory of the variable secp521r1_ecmult_gen_prec_table of pre_gen.v is the
    array of stored group elements with the coordinates [pre_gen_list]. *)
Lemma pre_gen_init : forall gv, headptr (gv _secp521r1_ecmult_gen_prec_table) ->
  globvar2pred gv
    (_secp521r1_ecmult_gen_prec_table, pre_gen.v_secp521r1_ecmult_gen_prec_table)
  |-- ge_storage_array Ers pre_gen_list (gv _secp521r1_ecmult_gen_prec_table).
Proof.
  intros gv Hp. rewrite pre_gen_list_eq.
  apply (ge_storage_table_init gv _secp521r1_ecmult_gen_prec_table
           pre_gen.v_secp521r1_ecmult_gen_prec_table 352 Hp).
  - exact pre_gen_volatile.
  - exact pre_gen_readonly.
  - exact pre_gen_init64.
  - exact pre_gen_init_Zlength.
  - rewrite <- pre_gen_list_eq, Zlength_correct, pre_gen_list_length. reflexivity.
  - reflexivity.
  - rewrite <- pre_gen_list_eq. exact pre_gen_list_coords.
Qed.

(** With the theorem above: the precondition of the specifications. *)
Theorem pre_gen_init_at : forall gv, headptr (gv _secp521r1_ecmult_gen_prec_table) ->
  globvar2pred gv
    (_secp521r1_ecmult_gen_prec_table, pre_gen.v_secp521r1_ecmult_gen_prec_table)
  |-- ecmult_gen_table_at gv.
Proof.
  intros gv Hp. unfold ecmult_gen_table_at. apply (exp_right pre_gen_list).
  apply andp_right; [apply prop_right; exact pre_gen_table_ok | apply pre_gen_init; exact Hp].
Qed.
