(** Specification of secp521r1_ge_set_all_gej_var: an array of points in Jacobian coordinates to
    affine coordinates. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group.
Require Export fv521.gb_lemmas.

(** ** Arrays of group elements *)

(** Objects of [sz] bytes one after the other from [p] on: [R x] for each element [x] of the
    list. *)
Fixpoint elems {A : Type} (sz : Z) (R : A -> val -> mpred) (l : list A) (p : val) : mpred :=
  match l with
  | [] => emp
  | x :: l' => (R x p * elems sz R l' (offset_val sz p))%logic
  end.

(** A group element with the coordinates and the flag [c]. *)
Definition gej_at (sh : share) (c : Z * Z * Z * bool) (p : val) : mpred :=
  let '(X, Y, Zc, inf) := c in gej_rep sh X Y Zc inf p.
Definition ge_at (sh : share) (c : Z * Z * bool) (p : val) : mpred :=
  let '(x, y, inf) := c in ge_rep sh x y inf p.
(** The same with the magnitudes of the coordinates ([ge_rep_m]). *)
Definition ge_at_m (sh : share) (mx : Z) (nx : bool) (my : Z) (ny : bool) (c : Z * Z * bool)
    (p : val) : mpred :=
  let '(x, y, inf) := c in ge_rep_m sh mx nx my ny x y inf p.

(** An array of secp521r1_gej (224 bytes each), and one of secp521r1_ge (152 bytes each), that
    hold the group elements [l]. [field_compatible] says that [p] is a pointer with the alignment
    of the elements, and that the array ends before the end of the address space. *)
Definition gej_array (sh : share) (l : list (Z * Z * Z * bool)) (p : val) : mpred :=
  !! field_compatible (tarray t_gej (Zlength l)) [] p && elems 224 (gej_at sh) l p.
Definition ge_array (sh : share) (l : list (Z * Z * bool)) (p : val) : mpred :=
  !! field_compatible (tarray t_ge (Zlength l)) [] p && elems 152 (ge_at sh) l p.
(** An array of secp521r1_ge whose elements all have coordinates of the magnitudes [mx] and
    [my], normalized if [nx] and [ny] are true. [ge_array] is the case of the limits of
    group.h (gb_array.v: [ge_array_eq_m], [ge_array_m_weaken]). *)
Definition ge_array_m (sh : share) (mx : Z) (nx : bool) (my : Z) (ny : bool)
    (l : list (Z * Z * bool)) (p : val) : mpred :=
  !! field_compatible (tarray t_ge (Zlength l)) [] p && elems 152 (ge_at_m sh mx nx my ny) l p.

(** ** The specification

    [a] is an array of group elements in Jacobian coordinates that stand for the points [Ps]
    (so the z coordinate of every element that is not infinity is not zero), and [r] is an
    array of the same length that is not initialized. The function writes to r[i] affine
    coordinates of the point of a[i], and does not change [a]. These coordinates are products,
    of magnitude 1 and not normalized (and 0 for an element that is infinity, which is within
    that).

    The length is the value of a size_t because the arrays fit into the address space. *)
Abbreviation ge_set_all_gej_var_funspec :=
 (WITH r : val, a : val, shr : share, sha : share, Ps : list point,
      l : list (Z * Z * Z * bool), gv : globals
 PRE [ tptr t_ge, tptr t_gej, tulong ]
   PROP (writable_share shr; readable_share sha; Forall2 gej_pt_of Ps l)
   PARAMS (r; a; Vlong (Int64.repr (Zlength l))) GLOBALS (gv)
   SEP (data_at_ shr (tarray t_ge (Zlength l)) r; gej_array sha l a; modinfo_fe_at gv;
        ctz64_table_at gv)
 POST [ tvoid ]
   EX l' : list (Z * Z * bool),
   PROP (Forall2 ge_pt_of Ps l')
   RETURN ()
   SEP (ge_array_m shr 1 false 1 false l' r; gej_array sha l a; modinfo_fe_at gv;
        ctz64_table_at gv)).
Definition ge_set_all_gej_var_impl_spec :=
  (_secp521r1_ge_impl_set_all_gej_var, ge_set_all_gej_var_funspec).
Definition ge_set_all_gej_var_spec := (_secp521r1_ge_set_all_gej_var, ge_set_all_gej_var_funspec).
