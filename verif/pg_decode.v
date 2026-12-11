(** From the initializer of a table of secp521r1_ge_storage in a Clight program to the list of
    the coordinates of its entries.

    clightgen writes the initializer of such a table as a list of [Init_int64]: 18 words for
    each entry, 9 for x and 9 for y, least significant first (SECP521R1_GE_STORAGE_CONST of
    group.h). [storage_val] of Fe.v is the integer that 9 words stand for. *)
From Stdlib Require Import ZArith List Lia Bool.
From compcert Require Import Integers AST.
Require Import fv521.Fe.
Import ListNotations.
Local Open Scope Z_scope.

(** The coordinates of the entries that a list of words holds. Words at the end that do not
    make up an entry are left out. *)
Fixpoint decode_ge (w : list Z) : list (Z * Z) :=
  match w with
  | x0 :: x1 :: x2 :: x3 :: x4 :: x5 :: x6 :: x7 :: x8 ::
    y0 :: y1 :: y2 :: y3 :: y4 :: y5 :: y6 :: y7 :: y8 :: w' =>
      (storage_val [x0; x1; x2; x3; x4; x5; x6; x7; x8],
       storage_val [y0; y1; y2; y3; y4; y5; y6; y7; y8]) :: decode_ge w'
  | _ => []
  end.

(** The word of an initializer of 64 bits. *)
Definition init_int64 (d : init_data) : int64 :=
  match d with Init_int64 i => i | _ => Int64.zero end.

Definition is_init_int64 (d : init_data) : bool :=
  match d with Init_int64 _ => true | _ => false end.

Lemma init_int64_map : forall l,
  forallb is_init_int64 l = true -> l = map Init_int64 (map init_int64 l).
Proof.
  induction l as [|d l IH]; cbn [forallb map]; intros H; [reflexivity|].
  apply andb_prop in H. destruct H as [Hd Hl].
  rewrite <- (IH Hl). destruct d; try discriminate Hd. reflexivity.
Qed.

(** The entries of a table with the initializer [l]. *)
Definition decode_table (l : list init_data) : list (Z * Z) :=
  decode_ge (map Int64.unsigned (map init_int64 l)).
