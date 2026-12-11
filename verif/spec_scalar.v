(** Specifications of the secp521r1 scalar functions (src/secp521r1/scalar.h, scalar_impl.h and
    scalar_9x64_impl.h), and of the four functions of int128.h and util.h that only they call.

    A scalar is an integer in [0, n), for the order n of the group ([n521], Sc.v). Its nine
    limbs of 64 bits are determined by it ([sc_limbs]), so [scalar_rep sh x p] names the
    integer itself, not a class modulo n. The functions that work on limbs that need not be
    below n (the comparison with n, the conditional subtraction, the product in 18 limbs, the
    folds of the reduction, the copy and the conditional move) have specifications about
    [sc_at], or about arrays of limbs.

    The files verif_sc*.v prove them. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.conv_b66_lemmas.

(** ** Representation *)

(** A secp521r1_scalar at [p] with the limbs [l], least significant first. *)
Definition sc_at (sh : share) (l : list Z) (p : val) : mpred := data_at sh t_scalar (u64s l) p.

(** A secp521r1_scalar at [p] that holds the scalar [x]. *)
Definition scalar_rep (sh : share) (x : Z) (p : val) : mpred :=
  !! (0 <= x < n521) && sc_at sh (sc_limbs x) p.

(** The constants of the C code: the limbs of n, of 2^521 - n and of n / 2 (rounded down). *)
Definition sc_order_at (gv : globals) : mpred :=
  data_at Ers (tarray tulong 9) (u64s sc_order_limbs) (gv _secp521r1_scalar_order).
Definition sc_order_c_at (gv : globals) : mpred :=
  data_at Ers (tarray tulong 5) (u64s sc_order_c_limbs) (gv _secp521r1_scalar_order_c).
Definition sc_order_half_at (gv : globals) : mpred :=
  data_at Ers (tarray tulong 9) (u64s sc_order_half_limbs) (gv _secp521r1_scalar_order_half).

(** Which of the two arguments [a] and [b] of an operation r = f(a, b) are the scalar that [r]
    points to. (When a and b are the same scalar and r is another one, the caller splits its
    share of that scalar in two.) *)
Inductive sc_alias : Set := AliasNone | AliasA | AliasB | AliasAB.

Definition sc_alias_ok (al : sc_alias) (r a b : val) (xa xb : Z) : Prop :=
  match al with
  | AliasNone => True
  | AliasA => a = r
  | AliasB => b = r
  | AliasAB => a = r /\ b = r /\ xb = xa
  end.

(** The memory of r = f(a, b) before the call, and after it with the result [xr] in r. *)
Definition sc_args (al : sc_alias) (shr sha shb : share) (r a b : val) (xa xb : Z) : mpred :=
  match al with
  | AliasNone => (data_at_ shr t_scalar r * scalar_rep sha xa a * scalar_rep shb xb b)%logic
  | AliasA => (scalar_rep shr xa r * scalar_rep shb xb b)%logic
  | AliasB => (scalar_rep sha xa a * scalar_rep shr xb r)%logic
  | AliasAB => scalar_rep shr xa r
  end.
Definition sc_result (al : sc_alias) (shr sha shb : share) (r a b : val) (xr xa xb : Z)
  : mpred :=
  match al with
  | AliasNone => (scalar_rep shr xr r * scalar_rep sha xa a * scalar_rep shb xb b)%logic
  | AliasA => (scalar_rep shr xr r * scalar_rep shb xb b)%logic
  | AliasB => (scalar_rep sha xa a * scalar_rep shr xr r)%logic
  | AliasAB => scalar_rep shr xr r
  end.

(** ** Functions of int128.h and util.h *)

Definition u128_from_u64_spec :=
 DECLARE _secp256k1_u128_from_u64
 WITH r : val, sh : share, a : Z
 PRE [ tptr t_u128, tulong ]
   PROP (writable_share sh; is_u64 a)
   PARAMS (r; u64 a)
   SEP (data_at_ sh t_u128 r)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (u128_at sh a r).

Definition u128_hi_u64_spec :=
 DECLARE _secp256k1_u128_hi_u64
 WITH a : val, sh : share, c : Z
 PRE [ tptr t_u128 ]
   PROP (readable_share sh)
   PARAMS (a)
   SEP (u128_at sh c a)
 POST [ tulong ]
   PROP () RETURN (u64 (c / 2^64))
   SEP (u128_at sh c a).

(** The 64-bit integer that eight bytes stand for, most significant byte first. *)
Definition read_be64_spec :=
 DECLARE _secp256k1_read_be64
 WITH p : val, sh : share, bs : list Z
 PRE [ tptr tuchar ]
   PROP (readable_share sh; Zlength bs = 8; is_bytes bs)
   PARAMS (p)
   SEP (bytes_at sh bs p)
 POST [ tulong ]
   PROP () RETURN (u64 (be_val bs))
   SEP (bytes_at sh bs p).

Definition write_be64_spec :=
 DECLARE _secp256k1_write_be64
 WITH p : val, sh : share, x : Z
 PRE [ tptr tuchar, tulong ]
   PROP (writable_share sh; is_u64 x)
   PARAMS (p; u64 x)
   SEP (data_at_ sh (tarray tuchar 8) p)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (bytes_at sh (be_bytes 8 x) p).

(** ** Limbs that need not be below n *)

(** Whether the limbs stand for a number that is n or more. *)
Definition scalar_check_overflow_spec :=
 DECLARE _secp521r1_scalar_check_overflow
 WITH a : val, sh : share, l : list Z, gv : globals
 PRE [ tptr t_scalar ]
   PROP (readable_share sh; Zlength l = 9; Forall is_u64 l)
   PARAMS (a) GLOBALS (gv)
   SEP (sc_at sh l a; sc_order_at gv)
 POST [ tint ]
   PROP () RETURN (bool_int (n521 <=? limbs_val l))
   SEP (sc_at sh l a; sc_order_at gv).

(** Subtract n if [overflow] is set, for a number that is then n or more. The result is below
    n only if the number was below 2 n, which the specification does not ask for. *)
Definition scalar_reduce_spec :=
 DECLARE _secp521r1_scalar_reduce
 WITH r : val, sh : share, l : list Z, overflow : bool, gv : globals
 PRE [ tptr t_scalar, tuint ]
   PROP (writable_share sh; Zlength l = 9; Forall is_u64 l;
         overflow = true -> n521 <= limbs_val l)
   PARAMS (r; bool_int overflow) GLOBALS (gv)
   SEP (sc_at sh l r; sc_order_at gv)
 POST [ tint ]
   PROP () RETURN (bool_int overflow)
   SEP (sc_at sh (sc_limbs (limbs_val l - (if overflow then n521 else 0))) r; sc_order_at gv).

(** r = (l mod 2^521) + (l / 2^521) * (2^521 - n), which is congruent to l modulo n. [l] has
    [high] + 9 limbs and stands for a number below 2^(521 + 64 high); r has [out] limbs,
    enough for the result. *)
Definition scalar_fold_spec :=
 DECLARE _secp521r1_scalar_fold
 WITH r : val, l : val, shr : share, shl : share, ll : list Z, high : Z, out : Z, gv : globals
 PRE [ tptr tulong, tptr tulong, tint, tint ]
   PROP (writable_share shr; readable_share shl;
         0 <= high; 9 <= out; high + 4 <= out; out <= Int.max_signed;
         high + 9 <= Int.max_signed;
         Zlength ll = (high + 9)%Z; Forall is_u64 ll;
         limbs_val ll < 2^(521 + 64 * high);
         limbs_val ll mod 2^521 + (limbs_val ll / 2^521) * sc_c < 2^(64 * out))
   PARAMS (r; l; Vint (Int.repr high); Vint (Int.repr out)) GLOBALS (gv)
   SEP (data_at_ shr (tarray tulong out) r; data_at shl (tarray tulong (high + 9)) (u64s ll) l;
        sc_order_c_at gv)
 POST [ tvoid ]
   EX lr : list Z,
   PROP (Zlength lr = out; Forall is_u64 lr;
         limbs_val lr = (limbs_val ll mod 2^521 + (limbs_val ll / 2^521) * sc_c)%Z)
   RETURN ()
   SEP (data_at shr (tarray tulong out) (u64s lr) r;
        data_at shl (tarray tulong (high + 9)) (u64s ll) l; sc_order_c_at gv).

(** r = l mod n, for the 18 limbs of a number below 2^1042 (the product of two scalars is). *)
Definition scalar_reduce_512_spec :=
 DECLARE _secp521r1_scalar_reduce_512
 WITH r : val, l : val, shr : share, shl : share, ll : list Z, gv : globals
 PRE [ tptr t_scalar, tptr tulong ]
   PROP (writable_share shr; readable_share shl; Zlength ll = 18; Forall is_u64 ll;
         limbs_val ll < 2^1042)
   PARAMS (r; l) GLOBALS (gv)
   SEP (data_at_ shr t_scalar r; data_at shl (tarray tulong 18) (u64s ll) l;
        sc_order_at gv; sc_order_c_at gv)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (scalar_rep shr (limbs_val ll mod n521) r; data_at shl (tarray tulong 18) (u64s ll) l;
        sc_order_at gv; sc_order_c_at gv).

(** l = a * b, in 18 limbs. *)
Definition scalar_mul_512_spec :=
 DECLARE _secp521r1_scalar_mul_512
 WITH l : val, a : val, b : val, shl : share, sha : share, shb : share,
      la : list Z, lb : list Z
 PRE [ tptr tulong, tptr t_scalar, tptr t_scalar ]
   PROP (writable_share shl; readable_share sha; readable_share shb;
         Zlength la = 9; Forall is_u64 la; Zlength lb = 9; Forall is_u64 lb)
   PARAMS (l; a; b)
   SEP (data_at_ shl (tarray tulong 18) l; sc_at sha la a; sc_at shb lb b)
 POST [ tvoid ]
   EX ll : list Z,
   PROP (Zlength ll = 18; Forall is_u64 ll; limbs_val ll = (limbs_val la * limbs_val lb)%Z)
   RETURN ()
   SEP (data_at shl (tarray tulong 18) (u64s ll) l; sc_at sha la a; sc_at shb lb b).

(** r = a, for any nine limbs. r and a can be the same scalar ([alias]). *)
Definition scalar_copy_spec :=
 DECLARE _secp521r1_scalar_copy
 WITH r : val, a : val, shr : share, sha : share, l : list Z, alias : bool
 PRE [ tptr t_scalar, tptr t_scalar ]
   PROP (writable_share shr; readable_share sha; Zlength l = 9; Forall is_u64 l;
         alias = true -> a = r)
   PARAMS (r; a)
   SEP (if alias then emp else data_at_ shr t_scalar r;
        sc_at (if alias then shr else sha) l a)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (sc_at shr l r; if alias then emp else sc_at sha l a).

(** r = a if [flag], for any limbs of r and a. *)
Definition scalar_cmov_spec :=
 DECLARE _secp521r1_scalar_cmov
 WITH r : val, a : val, shr : share, sha : share, lr : list Z, la : list Z, flag : bool
 PRE [ tptr t_scalar, tptr t_scalar, tint ]
   PROP (writable_share shr; readable_share sha; Zlength lr = 9; Forall is_u64 lr;
         Zlength la = 9; Forall is_u64 la)
   PARAMS (r; a; bool_int flag)
   SEP (sc_at shr lr r; sc_at sha la a)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (sc_at shr (if flag then la else lr) r; sc_at sha la a).

(** ** Setting and clearing *)

Definition scalar_clear_spec :=
 DECLARE _secp521r1_scalar_clear
 WITH r : val, sh : share
 PRE [ tptr t_scalar ]
   PROP (writable_share sh) PARAMS (r) SEP (data_at_ sh t_scalar r)
 POST [ tvoid ]
   PROP () RETURN () SEP (data_at_ sh t_scalar r).

Definition scalar_set_int_spec :=
 DECLARE _secp521r1_scalar_set_int
 WITH r : val, sh : share, v : Z
 PRE [ tptr t_scalar, tuint ]
   PROP (writable_share sh; 0 <= v <= Int.max_unsigned)
   PARAMS (r; Vint (Int.repr v))
   SEP (data_at_ sh t_scalar r)
 POST [ tvoid ]
   PROP () RETURN () SEP (scalar_rep sh v r).

(** The function does nothing in this build: its body is a VERIFY_CHECK. *)
Definition scalar_verify_spec :=
 DECLARE _secp521r1_scalar_verify
 WITH r : val
 PRE [ tptr t_scalar ]
   PROP () PARAMS (r) SEP ()
 POST [ tvoid ]
   PROP () RETURN () SEP ().

(** ** Bits *)

(** Bits [offset] to [offset] + [count] - 1 of a, which are in one 32-bit part of it. *)
Definition scalar_get_bits_limb32_spec :=
 DECLARE _secp521r1_scalar_get_bits_limb32
 WITH a : val, sh : share, x : Z, offset : Z, count : Z
 PRE [ tptr t_scalar, tuint, tuint ]
   PROP (readable_share sh; 0 <= offset; 1 <= count <= 32; offset + count <= 576;
         (offset + count - 1) / 32 = offset / 32)
   PARAMS (a; Vint (Int.repr offset); Vint (Int.repr count))
   SEP (scalar_rep sh x a)
 POST [ tuint ]
   PROP () RETURN (Vint (Int.repr ((x / 2^offset) mod 2^count)))
   SEP (scalar_rep sh x a).

(** Bits [offset] to [offset] + [count] - 1 of a. *)
Definition scalar_get_bits_var_spec :=
 DECLARE _secp521r1_scalar_get_bits_var
 WITH a : val, sh : share, x : Z, offset : Z, count : Z
 PRE [ tptr t_scalar, tuint, tuint ]
   PROP (readable_share sh; 0 <= offset; 1 <= count <= 32; offset + count <= 576)
   PARAMS (a; Vint (Int.repr offset); Vint (Int.repr count))
   SEP (scalar_rep sh x a)
 POST [ tuint ]
   PROP () RETURN (Vint (Int.repr ((x / 2^offset) mod 2^count)))
   SEP (scalar_rep sh x a).

(** ** Conversion from and to bytes *)

(** r = the number that the 66 bytes stand for (most significant byte first), modulo n. If
    the pointer [ovf] is not null ([has_ovf]), the int that it points to is set to whether the
    number was n or more. *)
Definition scalar_set_b66_spec :=
 DECLARE _secp521r1_scalar_set_b66
 WITH r : val, b66 : val, ovf : val, shr : share, shb : share, sho : share, bs : list Z,
      has_ovf : bool, gv : globals
 PRE [ tptr t_scalar, tptr tuchar, tptr tint ]
   PROP (writable_share shr; readable_share shb; writable_share sho; Zlength bs = 66;
         is_bytes bs; has_ovf = false -> ovf = nullval)
   PARAMS (r; b66; ovf) GLOBALS (gv)
   SEP (data_at_ shr t_scalar r; bytes_at shb bs b66;
        if has_ovf then data_at_ sho tint ovf else emp;
        sc_order_at gv; sc_order_c_at gv)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (scalar_rep shr (be_val bs mod n521) r; bytes_at shb bs b66;
        if has_ovf then data_at sho tint (bool_int (n521 <=? be_val bs)) ovf else emp;
        sc_order_at gv; sc_order_c_at gv).

(** The same, and the result is whether the number is a valid secret key: in [1, n). *)
Definition scalar_set_b66_seckey_spec :=
 DECLARE _secp521r1_scalar_set_b66_seckey
 WITH r : val, b66 : val, shr : share, shb : share, bs : list Z, gv : globals
 PRE [ tptr t_scalar, tptr tuchar ]
   PROP (writable_share shr; readable_share shb; Zlength bs = 66; is_bytes bs)
   PARAMS (r; b66) GLOBALS (gv)
   SEP (data_at_ shr t_scalar r; bytes_at shb bs b66; sc_order_at gv; sc_order_c_at gv)
 POST [ tint ]
   PROP () RETURN (bool_int ((0 <? be_val bs) && (be_val bs <? n521)))
   SEP (scalar_rep shr (be_val bs mod n521) r; bytes_at shb bs b66;
        sc_order_at gv; sc_order_c_at gv).

(** The 66 bytes of a, most significant byte first. *)
Definition scalar_get_b66_spec :=
 DECLARE _secp521r1_scalar_get_b66
 WITH bin : val, a : val, shr : share, sha : share, x : Z
 PRE [ tptr tuchar, tptr t_scalar ]
   PROP (writable_share shr; readable_share sha)
   PARAMS (bin; a)
   SEP (data_at_ shr (tarray tuchar 66) bin; scalar_rep sha x a)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (bytes_at shr (be_bytes 66 x) bin; scalar_rep sha x a).

(** ** Tests *)

Definition scalar_is_zero_spec :=
 DECLARE _secp521r1_scalar_is_zero
 WITH a : val, sh : share, x : Z
 PRE [ tptr t_scalar ]
   PROP (readable_share sh) PARAMS (a) SEP (scalar_rep sh x a)
 POST [ tint ]
   PROP () RETURN (bool_int (x =? 0)) SEP (scalar_rep sh x a).

Definition scalar_eq_spec :=
 DECLARE _secp521r1_scalar_eq
 WITH a : val, b : val, sha : share, shb : share, xa : Z, xb : Z
 PRE [ tptr t_scalar, tptr t_scalar ]
   PROP (readable_share sha; readable_share shb)
   PARAMS (a; b)
   SEP (scalar_rep sha xa a; scalar_rep shb xb b)
 POST [ tint ]
   PROP () RETURN (bool_int (xa =? xb))
   SEP (scalar_rep sha xa a; scalar_rep shb xb b).

(** ** Arithmetic modulo n *)

(** r = a + b modulo n; the result is whether a + b is n or more. *)
Definition scalar_add_spec :=
 DECLARE _secp521r1_scalar_add
 WITH r : val, a : val, b : val, shr : share, sha : share, shb : share, xa : Z, xb : Z,
      al : sc_alias, gv : globals
 PRE [ tptr t_scalar, tptr t_scalar, tptr t_scalar ]
   PROP (writable_share shr; readable_share sha; readable_share shb;
         sc_alias_ok al r a b xa xb)
   PARAMS (r; a; b) GLOBALS (gv)
   SEP (sc_args al shr sha shb r a b xa xb; sc_order_at gv)
 POST [ tint ]
   PROP () RETURN (bool_int (n521 <=? xa + xb))
   SEP (sc_result al shr sha shb r a b ((xa + xb) mod n521) xa xb; sc_order_at gv).

(** r = a * b modulo n. *)
Definition scalar_mul_spec :=
 DECLARE _secp521r1_scalar_mul
 WITH r : val, a : val, b : val, shr : share, sha : share, shb : share, xa : Z, xb : Z,
      al : sc_alias, gv : globals
 PRE [ tptr t_scalar, tptr t_scalar, tptr t_scalar ]
   PROP (writable_share shr; readable_share sha; readable_share shb;
         sc_alias_ok al r a b xa xb)
   PARAMS (r; a; b) GLOBALS (gv)
   SEP (sc_args al shr sha shb r a b xa xb; sc_order_at gv; sc_order_c_at gv)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (sc_result al shr sha shb r a b ((xa * xb) mod n521) xa xb;
        sc_order_at gv; sc_order_c_at gv).

(** r = -a modulo n. r and a can be the same scalar ([alias]). *)
Definition scalar_negate_spec :=
 DECLARE _secp521r1_scalar_negate
 WITH r : val, a : val, shr : share, sha : share, x : Z, alias : bool, gv : globals
 PRE [ tptr t_scalar, tptr t_scalar ]
   PROP (writable_share shr; readable_share sha; alias = true -> a = r)
   PARAMS (r; a) GLOBALS (gv)
   SEP (if alias then emp else data_at_ shr t_scalar r;
        scalar_rep (if alias then shr else sha) x a; sc_order_at gv)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (scalar_rep shr ((- x) mod n521) r; if alias then emp else scalar_rep sha x a;
        sc_order_at gv).

(** r = a / 2 modulo n ([sc_half], Sc.v). r and a can be the same scalar ([alias]). *)
Definition scalar_half_spec :=
 DECLARE _secp521r1_scalar_half
 WITH r : val, a : val, shr : share, sha : share, x : Z, alias : bool, gv : globals
 PRE [ tptr t_scalar, tptr t_scalar ]
   PROP (writable_share shr; readable_share sha; alias = true -> a = r)
   PARAMS (r; a) GLOBALS (gv)
   SEP (if alias then emp else data_at_ shr t_scalar r;
        scalar_rep (if alias then shr else sha) x a; sc_order_half_at gv)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (scalar_rep shr (sc_half x) r; if alias then emp else scalar_rep sha x a;
        sc_order_half_at gv).

(** Which of r1 and r2 is the scalar that k points to. *)
Inductive split_alias : Set := SplitNone | SplitR1 | SplitR2.

(** r1 = k mod 2^261 and r2 = k / 2^261, so that k = r1 + 2^261 r2. *)
Definition scalar_split_261_spec :=
 DECLARE _secp521r1_scalar_split_261
 WITH r1 : val, r2 : val, k : val, sh1 : share, sh2 : share, shk : share, x : Z,
      al : split_alias
 PRE [ tptr t_scalar, tptr t_scalar, tptr t_scalar ]
   PROP (writable_share sh1; writable_share sh2; readable_share shk;
         match al with SplitNone => True | SplitR1 => k = r1 | SplitR2 => k = r2 end)
   PARAMS (r1; r2; k)
   SEP (match al with
        | SplitNone =>
            (data_at_ sh1 t_scalar r1 * data_at_ sh2 t_scalar r2 * scalar_rep shk x k)%logic
        | SplitR1 => (scalar_rep sh1 x r1 * data_at_ sh2 t_scalar r2)%logic
        | SplitR2 => (data_at_ sh1 t_scalar r1 * scalar_rep sh2 x r2)%logic
        end)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (scalar_rep sh1 (x mod 2^261) r1; scalar_rep sh2 (x / 2^261) r2;
        match al with SplitNone => scalar_rep shk x k | _ => emp end).

(** ** The lists *)

Definition sc_helper_specs : funspecs :=
  [u128_from_u64_spec; u128_hi_u64_spec; read_be64_spec; write_be64_spec].

Definition scalar_specs : funspecs :=
  [scalar_check_overflow_spec; scalar_reduce_spec; scalar_fold_spec; scalar_reduce_512_spec;
   scalar_mul_512_spec; scalar_copy_spec; scalar_cmov_spec; scalar_clear_spec;
   scalar_set_int_spec; scalar_verify_spec; scalar_get_bits_limb32_spec;
   scalar_get_bits_var_spec; scalar_set_b66_spec; scalar_set_b66_seckey_spec;
   scalar_get_b66_spec; scalar_is_zero_spec; scalar_eq_spec; scalar_add_spec; scalar_mul_spec;
   scalar_negate_spec; scalar_half_spec; scalar_split_261_spec].
