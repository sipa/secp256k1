(** Specifications of the multiplication and the squarings on arrays of limbs
    (src/secp521r1/field_9x58_int128_impl.h). *)
Require Import fv521.base.

(** secp521r1_fe_mul_inner(r, a, b): r = a * b.

    The limbs of a and b are within the limits of magnitude 8. r can be the array a ([alias]) or
    a separate one. *)
Definition fe_mul_inner_spec :=
 DECLARE _secp521r1_fe_mul_inner
 WITH r : val, a : val, b : val, shr : share, sha : share, shb : share,
      la : list Z, lb : list Z, alias : bool
 PRE [ tptr tulong, tptr tulong, tptr tulong ]
   PROP (writable_share shr; readable_share sha; readable_share shb;
         fe_mag 8 la; fe_mag 8 lb; alias = true -> a = r)
   PARAMS (r; a; b)
   SEP (if alias then emp else data_at_ shr (tarray tulong 9) r;
        data_at (if alias then shr else sha) (tarray tulong 9) (u64s la) a;
        data_at shb (tarray tulong 9) (u64s lb) b)
 POST [ tvoid ]
   EX lr : list Z,
   PROP (fe_mag 1 lr; feq (feval lr) (feval la * feval lb))
   RETURN ()
   SEP (data_at shr (tarray tulong 9) (u64s lr) r;
        if alias then emp else data_at sha (tarray tulong 9) (u64s la) a;
        data_at shb (tarray tulong 9) (u64s lb) b).

(** secp521r1_fe_sqr_inner(r, a): r = a^2, with the limbs of a within the limits of
    magnitude 8. *)
Definition fe_sqr_inner_spec :=
 DECLARE _secp521r1_fe_sqr_inner
 WITH r : val, a : val, shr : share, sha : share, la : list Z, alias : bool
 PRE [ tptr tulong, tptr tulong ]
   PROP (writable_share shr; readable_share sha; fe_mag 8 la; alias = true -> a = r)
   PARAMS (r; a)
   SEP (if alias then emp else data_at_ shr (tarray tulong 9) r;
        data_at (if alias then shr else sha) (tarray tulong 9) (u64s la) a)
 POST [ tvoid ]
   EX lr : list Z,
   PROP (fe_mag 1 lr; feq (feval lr) (feval la * feval la))
   RETURN ()
   SEP (data_at shr (tarray tulong 9) (u64s lr) r;
        if alias then emp else data_at sha (tarray tulong 9) (u64s la) a).

(** secp521r1_fe_sqrn_inner(r, a, n): r = a^(2^n), for n >= 1. *)
Definition fe_sqrn_inner_spec :=
 DECLARE _secp521r1_fe_sqrn_inner
 WITH r : val, a : val, shr : share, sha : share, la : list Z, n : Z, alias : bool
 PRE [ tptr tulong, tptr tulong, tint ]
   PROP (writable_share shr; readable_share sha; fe_mag 8 la; alias = true -> a = r;
         1 <= n <= Int.max_signed)
   PARAMS (r; a; Vint (Int.repr n))
   SEP (if alias then emp else data_at_ shr (tarray tulong 9) r;
        data_at (if alias then shr else sha) (tarray tulong 9) (u64s la) a)
 POST [ tvoid ]
   EX lr : list Z,
   PROP (fe_mag 1 lr; feq (feval lr) (feval la ^ (2 ^ n)))
   RETURN ()
   SEP (data_at shr (tarray tulong 9) (u64s lr) r;
        if alias then emp else data_at sha (tarray tulong 9) (u64s la) a).

Definition fe_inner_specs : funspecs :=
  [fe_mul_inner_spec; fe_sqr_inner_spec; fe_sqrn_inner_spec].
