(** The tables of multiples of the generator in src/secp521r1/precomputed_ecmult.c are what
    the specifications of the multiplication of points assume ([pre_g_at] and [pre_g_261_at]
    of spec_ecmult.v).

    [pre_g_list] and [pre_g_261_list] (pg_lists.v) are the coordinates of the entries of
    secp521r1_pre_g and secp521r1_pre_g_261, computed from the initializers of the two
    variables in the Clight program pre_g.v. That program is what clightgen writes for pre_g.c,
    a translation unit that only includes precomputed_ecmult.c.
    - [pre_g_table_ok], [pre_g_261_table_ok]: entry i is (2 i + 1) G, respectively
      (2 i + 1) 2^261 G.
    - [pre_g_init_at], [pre_g_261_init_at]: the initial memory of the two variables of
      pre_g.v gives [pre_g_at] and [pre_g_261_at].

    pre_g.v is a program of its own: fe_ge.v, the program of the other proofs, only declares
    the two variables. Their names are the same identifiers in both programs. *)
Require Import fv521.base fv521.curve fv521.spec_ecmult.
Require Import fv521.pg_curve fv521.pg_decode fv521.pg_init.
Require Export fv521.pg_lists fv521.pg_tables.
Require fv521.generated.pre_g.

(** ** The entries *)

Lemma table_ok_of_nth : forall (f : Z -> point) (l : list (Z * Z)),
  length l = 4096%nat ->
  (forall i, (i < 4096)%nat -> pt_eq (aff (nth i l (0, 0))) (f (Z.of_nat i))) ->
  table_ok f l.
Proof.
  intros f l Hlen H. split.
  - rewrite Zlength_correct, Hlen. reflexivity.
  - intros i Hi. change (pt_eq (aff (Znth i l)) (f i)).
    replace (Znth i l) with (nth (Z.to_nat i) l (0, 0)).
    + specialize (H (Z.to_nat i) ltac:(lia)). rewrite Z2Nat.id in H by lia. exact H.
    + unfold Znth. destruct (Z_lt_dec i 0); [lia|]. apply nth_indep. lia.
Qed.

Theorem pre_g_table_ok : table_ok pre_g_pt pre_g_list.
Proof.
  apply table_ok_of_nth; [exact pre_g_list_length|].
  intros i Hi. exact (pre_g_list_mul i Hi).
Qed.

Theorem pre_g_261_table_ok : table_ok pre_g_261_pt pre_g_261_list.
Proof.
  apply table_ok_of_nth; [exact pre_g_261_list_length|].
  intros i Hi. exact (pre_g_261_list_mul i Hi).
Qed.

(** ** The initial memory *)

Local Open Scope logic.

(** The initial memory of the variable secp521r1_pre_g of pre_g.v is the array of stored
    group elements with the coordinates [pre_g_list]. *)
Lemma pre_g_init : forall gv, headptr (gv _secp521r1_pre_g) ->
  globvar2pred gv (_secp521r1_pre_g, pre_g.v_secp521r1_pre_g)
  |-- ge_storage_array Ers pre_g_list (gv _secp521r1_pre_g).
Proof.
  intros gv Hp. rewrite pre_g_list_eq.
  apply (ge_storage_table_init gv _secp521r1_pre_g pre_g.v_secp521r1_pre_g 4096 Hp).
  - reflexivity.
  - reflexivity.
  - exact pre_g_init64.
  - exact pre_g_init_Zlength.
  - rewrite <- pre_g_list_eq, Zlength_correct, pre_g_list_length. reflexivity.
  - reflexivity.
  - rewrite <- pre_g_list_eq. exact pre_g_list_coords.
Qed.

Lemma pre_g_261_init : forall gv, headptr (gv _secp521r1_pre_g_261) ->
  globvar2pred gv (_secp521r1_pre_g_261, pre_g.v_secp521r1_pre_g_261)
  |-- ge_storage_array Ers pre_g_261_list (gv _secp521r1_pre_g_261).
Proof.
  intros gv Hp. rewrite pre_g_261_list_eq.
  apply (ge_storage_table_init gv _secp521r1_pre_g_261 pre_g.v_secp521r1_pre_g_261 4096 Hp).
  - reflexivity.
  - reflexivity.
  - exact pre_g_261_init64.
  - exact pre_g_261_init_Zlength.
  - rewrite <- pre_g_261_list_eq, Zlength_correct, pre_g_261_list_length. reflexivity.
  - reflexivity.
  - rewrite <- pre_g_261_list_eq. exact pre_g_261_list_coords.
Qed.

(** With the theorems above: the preconditions of the specifications. *)
Theorem pre_g_init_at : forall gv, headptr (gv _secp521r1_pre_g) ->
  globvar2pred gv (_secp521r1_pre_g, pre_g.v_secp521r1_pre_g) |-- pre_g_at gv.
Proof.
  intros gv Hp. unfold pre_g_at. apply (exp_right pre_g_list).
  apply andp_right; [apply prop_right; exact pre_g_table_ok | apply pre_g_init; exact Hp].
Qed.

Theorem pre_g_261_init_at : forall gv, headptr (gv _secp521r1_pre_g_261) ->
  globvar2pred gv (_secp521r1_pre_g_261, pre_g.v_secp521r1_pre_g_261) |-- pre_g_261_at gv.
Proof.
  intros gv Hp. unfold pre_g_261_at. apply (exp_right pre_g_261_list).
  apply andp_right;
    [apply prop_right; exact pre_g_261_table_ok | apply pre_g_261_init; exact Hp].
Qed.
