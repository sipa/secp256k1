(** Specifications of the multiplication of points, src/secp521r1/ecmult_impl.h.

    The points are those of curve.v, and [pt_mul k P] is the multiple k P (Ecm.v). The main
    statement is that of secp521r1_ecmult: the result stands for na A + ng G.

    A scalar of 521 bits is multiplied as the opposite of n minus the scalar. That gives the
    same point, because n times every point of the curve is infinity ([on_curve_n_torsion] in
    curve_order.v). The multiple of G comes from two tables, which are not part of the program
    here: the specifications take what the tables have to hold as a precondition ([pre_g_at],
    [pre_g_261_at]), and pre_g_table.v proves it of the tables of precomputed_ecmult.c. *)
Require Import fv521.base fv521.Sc fv521.Ecm fv521.spec_fe fv521.fe_lemmas fv521.spec_group.
Require Import fv521.gb_spec fv521.spec_modinv fv521.spec_scalar.
Require Export fv521.Ecm.

(** ** Group elements, arrays and tables in memory *)

(** A group element in Jacobian coordinates that stands for the point [P]. *)
Definition gej_is (sh : share) (P : point) (p : val) : mpred :=
  EX c : Z * Z * Z * bool, !! gej_pt_of P c && gej_at sh c p.

(** An array of scalars (72 bytes each) with the values [xs]. *)
Definition sc_array (sh : share) (xs : list Z) (p : val) : mpred :=
  !! field_compatible (tarray t_scalar (Zlength xs)) [] p && elems 72 (scalar_rep sh) xs p.

(** An array of stored group elements (144 bytes each) with the coordinates [l]. *)
Definition ge_storage_at (sh : share) (c : Z * Z) (p : val) : mpred :=
  ge_storage_rep sh (fst c) (snd c) p.
Definition ge_storage_array (sh : share) (l : list (Z * Z)) (p : val) : mpred :=
  !! field_compatible (tarray t_ge_storage (Zlength l)) [] p &&
  elems 144 (ge_storage_at sh) l p.

(** The 4096 entries [l] of a table are the points [f 0], [f 1], ... *)
Definition table_ok (f : Z -> point) (l : list (Z * Z)) : Prop :=
  Zlength l = 4096 /\
  forall i, 0 <= i < 4096 -> pt_eq (Aff (fst (Znth i l)) (snd (Znth i l))) (f i).

(** The tables of the odd multiples of G and of 2^261 G. *)
Definition pre_g_at (gv : globals) : mpred :=
  EX l : list (Z * Z), !! table_ok pre_g_pt l && ge_storage_array Ers l (gv _secp521r1_pre_g).
Definition pre_g_261_at (gv : globals) : mpred :=
  EX l : list (Z * Z),
  !! table_ok pre_g_261_pt l && ge_storage_array Ers l (gv _secp521r1_pre_g_261).

(** The constants that secp521r1_ecmult reads: the tables, the modulus of the field for the
    inverse, n for the opposite of a scalar, and the table with which the inverse counts
    trailing zero bits. *)
Definition ecmult_consts (gv : globals) : mpred :=
  (pre_g_at gv * pre_g_261_at gv * modinfo_fe_at gv * sc_order_at gv * ctz64_table_at gv)%logic.

(** The entry of a table of odd multiples for the digit [n]: the entry (|n| - 1) / 2, and its
    opposite if [n] is negative. *)
Definition ge_tab_entry (l : list (Z * Z * bool)) (n : Z) : Z * Z * bool :=
  let '(x, y, inf) := Znth ((Z.abs n - 1) / 2) l in
  if 0 <? n then (x, y, inf) else (x, - y, inf).

(** ** The tables of odd multiples *)

(** prej[i] = (2 i + 1) A for i < n. *)
Definition ecmult_odd_multiples_table_gej_spec :=
 DECLARE _secp521r1_ecmult_odd_multiples_table_gej
 WITH n : Z, prej : val, a : val, shr : share, sha : share, A : point,
      X : Z, Y : Z, Zc : Z, inf : bool
 PRE [ tulong, tptr t_gej, tptr t_gej ]
   PROP (writable_share shr; readable_share sha; 1 <= n; gej_pt A X Y Zc inf; on_curve A)
   PARAMS (Vlong (Int64.repr n); prej; a)
   SEP (data_at_ shr (tarray t_gej n) prej; gej_rep sha X Y Zc inf a)
 POST [ tvoid ]
   EX l : list (Z * Z * Z * bool),
   PROP (Zlength l = n;
         forall i, 0 <= i < n -> gej_pt_of (pt_mul (2 * i + 1) A) (Znth i l))
   RETURN ()
   SEP (gej_array shr l prej; gej_rep sha X Y Zc inf a).

(** Does nothing in a build without VERIFY. *)
Definition ecmult_table_verify_spec :=
 DECLARE _secp521r1_ecmult_table_verify
 WITH n : Z, w : Z
 PRE [ tint, tint ] PROP () PARAMS (Vint (Int.repr n); Vint (Int.repr w)) SEP ()
 POST [ tvoid ] PROP () RETURN () SEP ().

(** r = pre[(n - 1) / 2] for n > 0, and its opposite for the index (- n - 1) / 2 otherwise.
    The entries of the table have coordinates of magnitude 1. *)
Definition ecmult_table_get_ge_spec :=
 DECLARE _secp521r1_ecmult_table_get_ge
 WITH r : val, pre : val, shr : share, shp : share, l : list (Z * Z * bool), n : Z, w : Z
 PRE [ tptr t_ge, tptr t_ge, tint, tint ]
   PROP (writable_share shr; readable_share shp; Z.odd n = true;
         Int.min_signed < n <= Int.max_signed; (Z.abs n - 1) / 2 < Zlength l)
   PARAMS (r; pre; Vint (Int.repr n); Vint (Int.repr w))
   SEP (data_at_ shr t_ge r; ge_array_m shp 1 false 1 false l pre)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (ge_at_m shr 1 false 2 false (ge_tab_entry l n) r;
        ge_array_m shp 1 false 1 false l pre).

(** The same from a table of stored group elements. *)
Definition ecmult_table_get_ge_storage_spec :=
 DECLARE _secp521r1_ecmult_table_get_ge_storage
 WITH r : val, pre : val, shr : share, shp : share, l : list (Z * Z), n : Z, w : Z
 PRE [ tptr t_ge, tptr t_ge_storage, tint, tint ]
   PROP (writable_share shr; readable_share shp; Z.odd n = true;
         Int.min_signed < n <= Int.max_signed; (Z.abs n - 1) / 2 < Zlength l)
   PARAMS (r; pre; Vint (Int.repr n); Vint (Int.repr w))
   SEP (data_at_ shr t_ge r; ge_storage_array shp l pre)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (ge_rep_m shr 1 true 2 false (fst (Znth ((Z.abs n - 1) / 2) l))
          (if 0 <? n then snd (Znth ((Z.abs n - 1) / 2) l)
           else - snd (Znth ((Z.abs n - 1) / 2) l)) false r;
        ge_storage_array shp l pre).

(** ** Digits *)

(** The digits of [wnaf_scalar x] (x itself, or x - n for an x of 521 bits) in the window
    [w]: [len] digits that are 0 or odd and below 2^(w-1) in absolute value, with the sum of
    d_i 2^i equal to that number. The number has to fit: its absolute value is below
    2^(len-1). The result is the index after the last digit that is not 0. *)
Definition ecmult_wnaf_spec :=
 DECLARE _secp521r1_ecmult_wnaf
 WITH wnaf : val, a : val, shw : share, sha : share, x : Z, len : Z, w : Z, gv : globals
 PRE [ tptr tint, tint, tptr t_scalar, tint ]
   PROP (writable_share shw; readable_share sha; 1 <= len <= 521; 2 <= w <= 30;
         Z.abs (wnaf_scalar x) < 2 ^ (len - 1))
   PARAMS (wnaf; Vint (Int.repr len); a; Vint (Int.repr w)) GLOBALS (gv)
   SEP (data_at_ shw (tarray tint len) wnaf; scalar_rep sha x a; sc_order_at gv)
 POST [ tint ]
   EX ds : list Z,
   PROP (Zlength ds = len; Forall (wnaf_digit w) ds; digits_val 1 ds = wnaf_scalar x)
   RETURN (Vint (Int.repr (wnaf_bits ds)))
   SEP (data_at shw (tarray tint len) (map Vint (map Int.repr ds)) wnaf;
        scalar_rep sha x a; sc_order_at gv).

(** The same into an array of int8_t, for windows of at most 8 bits. *)
Definition ecmult_wnaf_small_spec :=
 DECLARE _secp521r1_ecmult_wnaf_small
 WITH wnaf : val, a : val, shw : share, sha : share, x : Z, len : Z, w : Z, gv : globals
 PRE [ tptr tschar, tint, tptr t_scalar, tint ]
   PROP (writable_share shw; readable_share sha; 1 <= len <= 521; 2 <= w <= 8;
         Z.abs (wnaf_scalar x) < 2 ^ (len - 1))
   PARAMS (wnaf; Vint (Int.repr len); a; Vint (Int.repr w)) GLOBALS (gv)
   SEP (data_at_ shw (tarray tschar len) wnaf; scalar_rep sha x a; sc_order_at gv)
 POST [ tint ]
   EX ds : list Z,
   PROP (Zlength ds = len; Forall (wnaf_digit w) ds; digits_val 1 ds = wnaf_scalar x)
   RETURN (Vint (Int.repr (wnaf_bits ds)))
   SEP (data_at shw (tarray tschar len) (map Vint (map Int.repr ds)) wnaf;
        scalar_rep sha x a; sc_order_at gv).

(** ** Strauss' algorithm, and secp521r1_ecmult *)

(** r = sum of xs[i] Ps[i], plus g G if [ng] is not a null pointer ([has_ng]).

    [a] and [na] are arrays of [num] points in Jacobian coordinates and of [num] scalars.
    [state] points to three arrays that the function works in: 8 [num] group elements in
    Jacobian coordinates, as many in affine coordinates, and [num] states. With [alias], [num]
    is 1 and [r] is the same object as the point. *)
Definition ecmult_strauss_wnaf_spec :=
 DECLARE _secp521r1_ecmult_strauss_wnaf
 WITH state : val, r : val, a : val, na : val, ng : val, prej : val, pre_a : val, ps : val,
      shs : share, shr : share, sha : share, shn : share, shg : share,
      la : list (Z * Z * Z * bool), Ps : list point, xs : list Z, g : Z,
      alias : bool, has_ng : bool, gv : globals
 PRE [ tptr t_strauss_state, tptr t_gej, tulong, tptr t_gej, tptr t_scalar, tptr t_scalar ]
   PROP (readable_share shs; writable_share shr; readable_share sha; readable_share shn;
         readable_share shg; Zlength xs = Zlength la; Forall2 gej_pt_of Ps la;
         Forall on_curve Ps; alias = true -> Zlength la = 1 /\ a = r)
   PARAMS (state; r; Vlong (Int64.repr (Zlength la)); a; na; if has_ng then ng else nullval)
   GLOBALS (gv)
   SEP (data_at shs t_strauss_state (prej, (pre_a, ps)) state;
        data_at_ Tsh (tarray t_gej (8 * Zlength la)) prej;
        data_at_ Tsh (tarray t_ge (8 * Zlength la)) pre_a;
        data_at_ Tsh (tarray t_strauss_point_state (Zlength la)) ps;
        if alias then emp else data_at_ shr t_gej r;
        gej_array (if alias then shr else sha) la a;
        sc_array shn xs na;
        if has_ng then scalar_rep shg g ng else emp;
        ecmult_consts gv)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (data_at shs t_strauss_state (prej, (pre_a, ps)) state;
        data_at_ Tsh (tarray t_gej (8 * Zlength la)) prej;
        data_at_ Tsh (tarray t_ge (8 * Zlength la)) pre_a;
        data_at_ Tsh (tarray t_strauss_point_state (Zlength la)) ps;
        gej_is shr (pt_add (msm (combine xs Ps)) (pt_mul (if has_ng then g else 0) G521)) r;
        if alias then emp else gej_array sha la a;
        sc_array shn xs na;
        if has_ng then scalar_rep shg g ng else emp;
        ecmult_consts gv).

(** r = x A + g G, for the point A of [a], the scalar x of [na] and the scalar g of [ng]; just
    x A if [ng] is a null pointer. [r] and [a] can be the same object ([alias]). *)
Definition ecmult_spec :=
 DECLARE _secp521r1_ecmult
 WITH r : val, a : val, na : val, ng : val, shr : share, sha : share, shn : share, shg : share,
      A : point, X : Z, Y : Z, Zc : Z, inf : bool, x : Z, g : Z,
      alias : bool, has_ng : bool, gv : globals
 PRE [ tptr t_gej, tptr t_gej, tptr t_scalar, tptr t_scalar ]
   PROP (writable_share shr; readable_share sha; readable_share shn; readable_share shg;
         gej_pt A X Y Zc inf; on_curve A; alias = true -> a = r)
   PARAMS (r; a; na; if has_ng then ng else nullval) GLOBALS (gv)
   SEP (if alias then emp else data_at_ shr t_gej r;
        gej_rep (if alias then shr else sha) X Y Zc inf a;
        scalar_rep shn x na;
        if has_ng then scalar_rep shg g ng else emp;
        ecmult_consts gv)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (gej_is shr (pt_add (pt_mul x A) (pt_mul (if has_ng then g else 0) G521)) r;
        if alias then emp else gej_rep sha X Y Zc inf a;
        scalar_rep shn x na;
        if has_ng then scalar_rep shg g ng else emp;
        ecmult_consts gv).

Definition ecmult_specs : funspecs :=
  [ecmult_odd_multiples_table_gej_spec; ecmult_table_verify_spec; ecmult_table_get_ge_spec;
   ecmult_table_get_ge_storage_spec; ecmult_wnaf_spec; ecmult_wnaf_small_spec;
   ecmult_strauss_wnaf_spec; ecmult_spec].
