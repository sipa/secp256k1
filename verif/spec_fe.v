(** Specifications of the field functions (src/secp521r1/field.h).

    They follow the rules that the comments of field.h state and that the VERIFY build checks at
    run time: every field element has a magnitude, which bounds its limbs, it may be normalized,
    and it stands for an integer modulo p = 2^521 - 1. The proofs are for the build without
    VERIFY, in which secp521r1_fe_X is a macro for secp521r1_fe_impl_X. *)
Require Import fv521.base.

(** A secp521r1_fe at [p] with the limbs [l]. *)
Definition fe_at (sh : share) (l : list Z) (p : val) : mpred := data_at sh t_fe (u64s l) p.

(** A secp521r1_fe at [p] of magnitude at most [m], normalized if [n] is true, that stands for
    [x] modulo p. *)
Definition fe_rep (sh : share) (m : Z) (n : bool) (x : Z) (p : val) : mpred :=
  EX l : list Z,
  !! (fe_mag m l /\ (n = true -> fe_norm l) /\ feq (feval l) x) && fe_at sh l p.

(** A secp521r1_fe_storage at [p] that stands for [x] modulo p: the value of its words is the
    representative of [x] in [0, p). *)
Definition fe_storage_rep (sh : share) (x : Z) (p : val) : mpred :=
  EX w : list Z,
  !! (Zlength w = 9 /\ Forall is_u64 w /\ storage_val w = x mod p521) &&
  data_at sh t_fe_storage (u64s w) p.

(** An array of bytes at [p]. *)
Definition bytes_at (sh : share) (bs : list Z) (p : val) : mpred :=
  data_at sh (tarray tuchar (Zlength bs)) (map Vint (map Int.repr bs)) p.
Definition is_bytes (bs : list Z) : Prop := Forall (fun b => 0 <= b < 256) bs.

(** The modulus and the constant 1/p mod 2^62 that the modular inverse takes
    (secp521r1_const_modinfo_fe). *)
Definition modinfo_fe_at (gv : globals) : mpred :=
  data_at Ers t_modinfo
    (map Vlong (map Int64.repr [-1; 0; 0; 0; 0; 0; 0; 0; 33554432]),
     Vlong (Int64.repr 4611686018427387903))
    (gv _secp521r1_const_modinfo_fe).

(** The result of a function that returns 0 or 1. *)
Definition bool_int (b : bool) : val := Vint (Int.repr (if b then 1 else 0)).

(** ** Normalization *)

Definition fe_normalize_spec :=
 DECLARE _secp521r1_fe_impl_normalize
 WITH r : val, sh : share, m : Z, n : bool, x : Z
 PRE [ tptr t_fe ]
   PROP (writable_share sh) PARAMS (r) SEP (fe_rep sh m n x r)
 POST [ tvoid ]
   PROP () RETURN () SEP (fe_rep sh 1 true x r).

Definition fe_normalize_weak_spec :=
 DECLARE _secp521r1_fe_impl_normalize_weak
 WITH r : val, sh : share, m : Z, n : bool, x : Z
 PRE [ tptr t_fe ]
   PROP (writable_share sh) PARAMS (r) SEP (fe_rep sh m n x r)
 POST [ tvoid ]
   PROP () RETURN () SEP (fe_rep sh 1 n x r).

Definition fe_normalize_var_spec :=
 DECLARE _secp521r1_fe_impl_normalize_var
 WITH r : val, sh : share, m : Z, n : bool, x : Z
 PRE [ tptr t_fe ]
   PROP (writable_share sh) PARAMS (r) SEP (fe_rep sh m n x r)
 POST [ tvoid ]
   PROP () RETURN () SEP (fe_rep sh 1 true x r).

Definition fe_normalizes_to_zero_spec :=
 DECLARE _secp521r1_fe_impl_normalizes_to_zero
 WITH r : val, sh : share, m : Z, n : bool, x : Z
 PRE [ tptr t_fe ]
   PROP (readable_share sh) PARAMS (r) SEP (fe_rep sh m n x r)
 POST [ tint ]
   PROP () RETURN (bool_int (x mod p521 =? 0)) SEP (fe_rep sh m n x r).

Definition fe_normalizes_to_zero_var_spec :=
 DECLARE _secp521r1_fe_impl_normalizes_to_zero_var
 WITH r : val, sh : share, m : Z, n : bool, x : Z
 PRE [ tptr t_fe ]
   PROP (readable_share sh) PARAMS (r) SEP (fe_rep sh m n x r)
 POST [ tint ]
   PROP () RETURN (bool_int (x mod p521 =? 0)) SEP (fe_rep sh m n x r).

(** ** Setting, copying and comparing *)

Definition fe_set_int_spec :=
 DECLARE _secp521r1_fe_impl_set_int_unchecked
 WITH r : val, sh : share, a : Z
 PRE [ tptr t_fe, tint ]
   PROP (writable_share sh; 0 <= a <= 32767)
   PARAMS (r; Vint (Int.repr a))
   SEP (data_at_ sh t_fe r)
 POST [ tvoid ]
   PROP () RETURN () SEP (fe_rep sh (if a =? 0 then 0 else 1) true a r).

(** r and a can be the same field element ([alias]). *)
Definition fe_copy_spec :=
 DECLARE _secp521r1_fe_copy
 WITH r : val, a : val, shr : share, sha : share, m : Z, n : bool, x : Z, alias : bool
 PRE [ tptr t_fe, tptr t_fe ]
   PROP (writable_share shr; readable_share sha; alias = true -> a = r)
   PARAMS (r; a)
   SEP (if alias then emp else data_at_ shr t_fe r;
        fe_rep (if alias then shr else sha) m n x a)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (fe_rep shr m n x r; if alias then emp else fe_rep sha m n x a).

Definition fe_is_zero_spec :=
 DECLARE _secp521r1_fe_impl_is_zero
 WITH a : val, sh : share, m : Z, x : Z
 PRE [ tptr t_fe ]
   PROP (readable_share sh) PARAMS (a) SEP (fe_rep sh m true x a)
 POST [ tint ]
   PROP () RETURN (bool_int (x mod p521 =? 0)) SEP (fe_rep sh m true x a).

Definition fe_is_odd_spec :=
 DECLARE _secp521r1_fe_impl_is_odd
 WITH a : val, sh : share, m : Z, x : Z
 PRE [ tptr t_fe ]
   PROP (readable_share sh) PARAMS (a) SEP (fe_rep sh m true x a)
 POST [ tint ]
   PROP () RETURN (bool_int (Z.odd (x mod p521))) SEP (fe_rep sh m true x a).

Definition fe_equal_spec :=
 DECLARE _secp521r1_fe_equal
 WITH a : val, b : val, sha : share, shb : share, ma : Z, na : bool, xa : Z,
      mb : Z, nb : bool, xb : Z
 PRE [ tptr t_fe, tptr t_fe ]
   PROP (readable_share sha; readable_share shb; ma <= 1; mb <= 30)
   PARAMS (a; b)
   SEP (fe_rep sha ma na xa a; fe_rep shb mb nb xb b)
 POST [ tint ]
   PROP () RETURN (bool_int (xa mod p521 =? xb mod p521))
   SEP (fe_rep sha ma na xa a; fe_rep shb mb nb xb b).

Definition fe_cmp_var_spec :=
 DECLARE _secp521r1_fe_impl_cmp_var
 WITH a : val, b : val, sha : share, shb : share, ma : Z, xa : Z, mb : Z, xb : Z
 PRE [ tptr t_fe, tptr t_fe ]
   PROP (readable_share sha; readable_share shb)
   PARAMS (a; b)
   SEP (fe_rep sha ma true xa a; fe_rep shb mb true xb b)
 POST [ tint ]
   PROP ()
   RETURN (Vint (Int.repr (match xa mod p521 ?= xb mod p521 with
                           | Gt => 1 | Lt => -1 | Eq => 0 end)))
   SEP (fe_rep sha ma true xa a; fe_rep shb mb true xb b).

(** ** Conversion from and to bytes *)

Definition fe_set_b66_mod_spec :=
 DECLARE _secp521r1_fe_impl_set_b66_mod
 WITH r : val, a : val, shr : share, sha : share, bs : list Z
 PRE [ tptr t_fe, tptr tuchar ]
   PROP (writable_share shr; readable_share sha; Zlength bs = 66; is_bytes bs)
   PARAMS (r; a)
   SEP (data_at_ shr t_fe r; bytes_at sha bs a)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (fe_rep shr 1 true (be_val bs) r; bytes_at sha bs a).

Definition fe_set_b66_limit_spec :=
 DECLARE _secp521r1_fe_impl_set_b66_limit
 WITH r : val, a : val, shr : share, sha : share, bs : list Z
 PRE [ tptr t_fe, tptr tuchar ]
   PROP (writable_share shr; readable_share sha; Zlength bs = 66; is_bytes bs)
   PARAMS (r; a)
   SEP (data_at_ shr t_fe r; bytes_at sha bs a)
 POST [ tint ]
   PROP () RETURN (bool_int (be_val bs <? p521))
   SEP (fe_rep shr 1 true (be_val bs) r; bytes_at sha bs a).

Definition fe_get_b66_spec :=
 DECLARE _secp521r1_fe_impl_get_b66
 WITH r : val, a : val, shr : share, sha : share, m : Z, x : Z
 PRE [ tptr tuchar, tptr t_fe ]
   PROP (writable_share shr; readable_share sha)
   PARAMS (r; a)
   SEP (data_at_ shr (tarray tuchar 66) r; fe_rep sha m true x a)
 POST [ tvoid ]
   EX bs : list Z,
   PROP (Zlength bs = 66; is_bytes bs; be_val bs = x mod p521)
   RETURN ()
   SEP (bytes_at shr bs r; fe_rep sha m true x a).

(** ** Arithmetic *)

(** r and a can be the same field element. *)
Definition fe_negate_spec :=
 DECLARE _secp521r1_fe_impl_negate_unchecked
 WITH r : val, a : val, shr : share, sha : share, ma : Z, n : bool, x : Z, m : Z, alias : bool
 PRE [ tptr t_fe, tptr t_fe, tint ]
   PROP (writable_share shr; readable_share sha; ma <= m; 0 <= m <= 31; alias = true -> a = r)
   PARAMS (r; a; Vint (Int.repr m))
   SEP (if alias then emp else data_at_ shr t_fe r;
        fe_rep (if alias then shr else sha) ma n x a)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (fe_rep shr (m + 1) false (- x) r; if alias then emp else fe_rep sha ma n x a).

Definition fe_mul_int_spec :=
 DECLARE _secp521r1_fe_impl_mul_int_unchecked
 WITH r : val, sh : share, m : Z, n : bool, x : Z, a : Z
 PRE [ tptr t_fe, tint ]
   PROP (writable_share sh; 0 <= a <= 32; m * a <= 32)
   PARAMS (r; Vint (Int.repr a))
   SEP (fe_rep sh m n x r)
 POST [ tvoid ]
   PROP () RETURN () SEP (fe_rep sh (m * a) false (x * a) r).

Definition fe_add_spec :=
 DECLARE _secp521r1_fe_impl_add
 WITH r : val, a : val, shr : share, sha : share, mr : Z, nr : bool, xr : Z,
      ma : Z, na : bool, xa : Z
 PRE [ tptr t_fe, tptr t_fe ]
   PROP (writable_share shr; readable_share sha; mr + ma <= 32)
   PARAMS (r; a)
   SEP (fe_rep shr mr nr xr r; fe_rep sha ma na xa a)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (fe_rep shr (mr + ma) false (xr + xa) r; fe_rep sha ma na xa a).

(** r and a can be the same field element ([alias]); b is not the element that r points to. *)
Definition fe_mul_spec :=
 DECLARE _secp521r1_fe_impl_mul
 WITH r : val, a : val, b : val, shr : share, sha : share, shb : share,
      ma : Z, na : bool, xa : Z, mb : Z, nb : bool, xb : Z, alias : bool
 PRE [ tptr t_fe, tptr t_fe, tptr t_fe ]
   PROP (writable_share shr; readable_share sha; readable_share shb; ma <= 8; mb <= 8;
         alias = true -> a = r)
   PARAMS (r; a; b)
   SEP (if alias then emp else data_at_ shr t_fe r;
        fe_rep (if alias then shr else sha) ma na xa a; fe_rep shb mb nb xb b)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (fe_rep shr 1 false (xa * xb) r; if alias then emp else fe_rep sha ma na xa a;
        fe_rep shb mb nb xb b).

Definition fe_sqr_spec :=
 DECLARE _secp521r1_fe_impl_sqr
 WITH r : val, a : val, shr : share, sha : share, ma : Z, na : bool, xa : Z, alias : bool
 PRE [ tptr t_fe, tptr t_fe ]
   PROP (writable_share shr; readable_share sha; ma <= 8; alias = true -> a = r)
   PARAMS (r; a)
   SEP (if alias then emp else data_at_ shr t_fe r;
        fe_rep (if alias then shr else sha) ma na xa a)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (fe_rep shr 1 false (xa * xa) r; if alias then emp else fe_rep sha ma na xa a).

Definition fe_sqrn_spec :=
 DECLARE _secp521r1_fe_impl_sqrn
 WITH r : val, a : val, shr : share, sha : share, ma : Z, na : bool, xa : Z, k : Z,
      alias : bool
 PRE [ tptr t_fe, tptr t_fe, tint ]
   PROP (writable_share shr; readable_share sha; ma <= 8; 1 <= k <= Int.max_signed;
         alias = true -> a = r)
   PARAMS (r; a; Vint (Int.repr k))
   SEP (if alias then emp else data_at_ shr t_fe r;
        fe_rep (if alias then shr else sha) ma na xa a)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (fe_rep shr 1 false (xa ^ (2 ^ k)) r; if alias then emp else fe_rep sha ma na xa a).

(** r = a^(2^519), which is a square root of a if a is a square, and of -a otherwise. Returns
    whether r^2 = a. *)
Definition fe_sqrt_spec :=
 DECLARE _secp521r1_fe_sqrt
 WITH r : val, a : val, shr : share, sha : share, ma : Z, na : bool, xa : Z
 PRE [ tptr t_fe, tptr t_fe ]
   PROP (writable_share shr; readable_share sha; ma <= 8)
   PARAMS (r; a)
   SEP (data_at_ shr t_fe r; fe_rep sha ma na xa a)
 POST [ tint ]
   PROP ()
   RETURN (bool_int ((fsqrt xa * fsqrt xa) mod p521 =? xa mod p521))
   SEP (fe_rep shr 1 false (fsqrt xa) r; fe_rep sha ma na xa a).

(** r = a^(p-2). r and a can be the same field element. *)
Definition fe_inv_spec :=
 DECLARE _secp521r1_fe_impl_inv
 WITH r : val, a : val, shr : share, sha : share, ma : Z, na : bool, xa : Z, alias : bool,
      gv : globals
 PRE [ tptr t_fe, tptr t_fe ]
   PROP (writable_share shr; readable_share sha; alias = true -> a = r)
   PARAMS (r; a) GLOBALS (gv)
   SEP (if alias then emp else data_at_ shr t_fe r;
        fe_rep (if alias then shr else sha) ma na xa a; modinfo_fe_at gv)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (fe_rep shr 1 true (finv xa) r; if alias then emp else fe_rep sha ma na xa a;
        modinfo_fe_at gv).

(** The same in variable time. The inverse of that variant counts trailing zero bits, with the
    table of secp256k1_ctz64_var_debruijn. *)
Definition fe_inv_var_spec :=
 DECLARE _secp521r1_fe_impl_inv_var
 WITH r : val, a : val, shr : share, sha : share, ma : Z, na : bool, xa : Z, alias : bool,
      gv : globals
 PRE [ tptr t_fe, tptr t_fe ]
   PROP (writable_share shr; readable_share sha; alias = true -> a = r)
   PARAMS (r; a) GLOBALS (gv)
   SEP (if alias then emp else data_at_ shr t_fe r;
        fe_rep (if alias then shr else sha) ma na xa a; modinfo_fe_at gv; ctz64_table_at gv)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (fe_rep shr 1 true (finv xa) r; if alias then emp else fe_rep sha ma na xa a;
        modinfo_fe_at gv; ctz64_table_at gv).

(** r = a/2: a * 2^520, as 2 * 2^520 = 2^521 = 1 (mod p). *)
Definition fe_half_spec :=
 DECLARE _secp521r1_fe_impl_half
 WITH r : val, sh : share, m : Z, n : bool, x : Z
 PRE [ tptr t_fe ]
   PROP (writable_share sh; m <= 31) PARAMS (r) SEP (fe_rep sh m n x r)
 POST [ tvoid ]
   PROP () RETURN () SEP (fe_rep sh (m / 2 + 1) false (x * 2 ^ 520) r).

(** r = flag ? a : r *)
Definition fe_cmov_spec :=
 DECLARE _secp521r1_fe_impl_cmov
 WITH r : val, a : val, shr : share, sha : share, mr : Z, nr : bool, xr : Z,
      ma : Z, na : bool, xa : Z, flag : bool
 PRE [ tptr t_fe, tptr t_fe, tint ]
   PROP (writable_share shr; readable_share sha)
   PARAMS (r; a; bool_int flag)
   SEP (fe_rep shr mr nr xr r; fe_rep sha ma na xa a)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (fe_rep shr (Z.max mr ma) (andb nr na) (if flag then xa else xr) r;
        fe_rep sha ma na xa a).

(** ** Storage *)

Definition fe_to_storage_spec :=
 DECLARE _secp521r1_fe_impl_to_storage
 WITH r : val, a : val, shr : share, sha : share, m : Z, x : Z
 PRE [ tptr t_fe_storage, tptr t_fe ]
   PROP (writable_share shr; readable_share sha)
   PARAMS (r; a)
   SEP (data_at_ shr t_fe_storage r; fe_rep sha m true x a)
 POST [ tvoid ]
   PROP () RETURN () SEP (fe_storage_rep shr x r; fe_rep sha m true x a).

Definition fe_from_storage_spec :=
 DECLARE _secp521r1_fe_impl_from_storage
 WITH r : val, a : val, shr : share, sha : share, x : Z
 PRE [ tptr t_fe, tptr t_fe_storage ]
   PROP (writable_share shr; readable_share sha)
   PARAMS (r; a)
   SEP (data_at_ shr t_fe r; fe_storage_rep sha x a)
 POST [ tvoid ]
   PROP () RETURN () SEP (fe_rep shr 1 true x r; fe_storage_rep sha x a).

Definition fe_storage_cmov_spec :=
 DECLARE _secp521r1_fe_storage_cmov
 WITH r : val, a : val, shr : share, sha : share, xr : Z, xa : Z, flag : bool
 PRE [ tptr t_fe_storage, tptr t_fe_storage, tint ]
   PROP (writable_share shr; readable_share sha)
   PARAMS (r; a; bool_int flag)
   SEP (fe_storage_rep shr xr r; fe_storage_rep sha xa a)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (fe_storage_rep shr (if flag then xa else xr) r; fe_storage_rep sha xa a).

(** ** Functions that do nothing without VERIFY *)

Definition fe_verify_spec :=
 DECLARE _secp521r1_fe_verify
 WITH a : val
 PRE [ tptr t_fe ] PROP () PARAMS (a) SEP ()
 POST [ tvoid ] PROP () RETURN () SEP ().

Definition fe_verify_magnitude_spec :=
 DECLARE _secp521r1_fe_verify_magnitude
 WITH a : val, m : val
 PRE [ tptr t_fe, tint ] PROP () PARAMS (a; m) SEP ()
 POST [ tvoid ] PROP () RETURN () SEP ().

Definition fe_specs : funspecs :=
  [fe_normalize_spec; fe_normalize_weak_spec; fe_normalize_var_spec;
   fe_normalizes_to_zero_spec; fe_normalizes_to_zero_var_spec;
   fe_set_int_spec; fe_copy_spec; fe_is_zero_spec; fe_is_odd_spec; fe_equal_spec;
   fe_cmp_var_spec; fe_set_b66_mod_spec; fe_set_b66_limit_spec; fe_get_b66_spec;
   fe_negate_spec; fe_mul_int_spec; fe_add_spec; fe_mul_spec; fe_sqr_spec; fe_sqrn_spec;
   fe_sqrt_spec; fe_inv_spec; fe_inv_var_spec;
   fe_half_spec; fe_cmov_spec; fe_to_storage_spec; fe_from_storage_spec;
   fe_storage_cmov_spec; fe_verify_spec; fe_verify_magnitude_spec].
