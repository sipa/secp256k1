(** Specification of secp256k1_umul128, which the functions of spec_int128.v call. *)
Require Import fv521.base.

(** The function returns the low 64 bits of [a * b] and stores the high 64 bits in the uint64_t
    that [hi] points to. *)
Definition umul128_spec :=
 DECLARE _secp256k1_umul128
 WITH a : Z, b : Z, hi : val, sh : share
 PRE [ tulong, tulong, tptr tulong ]
   PROP (writable_share sh; is_u64 a; is_u64 b)
   PARAMS (u64 a; u64 b; hi)
   SEP (data_at_ sh tulong hi)
 POST [ tulong ]
   PROP () RETURN (u64 ((a * b) mod 2^64))
   SEP (data_at sh tulong (u64 ((a * b) / 2^64)) hi).
