(** Specifications of the functions of int128.h that the field code calls.

    verif_i128.v proves them. *)
Require Import fv521.base.

Definition u128_mul_spec :=
 DECLARE _secp256k1_u128_mul
 WITH r : val, sh : share, a : Z, b : Z
 PRE [ tptr t_u128, tulong, tulong ]
   PROP (writable_share sh; is_u64 a; is_u64 b)
   PARAMS (r; u64 a; u64 b)
   SEP (data_at_ sh t_u128 r)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (u128_at sh (u128_mul a b) r).

Definition u128_accum_mul_spec :=
 DECLARE _secp256k1_u128_accum_mul
 WITH r : val, sh : share, c : Z, a : Z, b : Z
 PRE [ tptr t_u128, tulong, tulong ]
   PROP (writable_share sh; is_u64 a; is_u64 b)
   PARAMS (r; u64 a; u64 b)
   SEP (u128_at sh c r)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (u128_at sh (u128_accum_mul c a b) r).

Definition u128_accum_u64_spec :=
 DECLARE _secp256k1_u128_accum_u64
 WITH r : val, sh : share, c : Z, a : Z
 PRE [ tptr t_u128, tulong ]
   PROP (writable_share sh; is_u64 a)
   PARAMS (r; u64 a)
   SEP (u128_at sh c r)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (u128_at sh (u128_accum_u64 c a) r).

Definition u128_rshift_spec :=
 DECLARE _secp256k1_u128_rshift
 WITH r : val, sh : share, c : Z, n : Z
 PRE [ tptr t_u128, tuint ]
   PROP (writable_share sh; 0 <= n < 128)
   PARAMS (r; Vint (Int.repr n))
   SEP (u128_at sh c r)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (u128_at sh (u128_rshift c n) r).

Definition u128_to_u64_spec :=
 DECLARE _secp256k1_u128_to_u64
 WITH a : val, sh : share, c : Z
 PRE [ tptr t_u128 ]
   PROP (readable_share sh)
   PARAMS (a)
   SEP (u128_at sh c a)
 POST [ tulong ]
   PROP () RETURN (u64 (u128_to_u64 c))
   SEP (u128_at sh c a).

Definition int128_specs : funspecs :=
  [u128_mul_spec; u128_accum_mul_spec; u128_accum_u64_spec; u128_rshift_spec; u128_to_u64_spec].
