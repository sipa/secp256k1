(** Specifications of secp521r1_fe_to_signed62 and secp521r1_fe_from_signed62
    (src/secp521r1/field_9x58_impl.h), the two helpers of the inverse that repack the limbs of a
    field element (radix 2^58) into those of the modular inverse (radix 2^62) and back. *)
Require Import fv521.base fv521.spec_modinv fv521.spec_fe.

(** r = a, for a normalized field element a: limbs in [0, 2^62) with the value of a, which is
    below p. *)
Definition fe_to_signed62_spec :=
 DECLARE _secp521r1_fe_to_signed62
 WITH r : val, a : val, shr : share, sha : share, l : list Z
 PRE [ tptr t_signed62, tptr t_fe ]
   PROP (writable_share shr; readable_share sha; fe_norm l)
   PARAMS (r; a)
   SEP (data_at_ shr t_signed62 r; fe_at sha l a)
 POST [ tvoid ]
   EX v : list Z,
   PROP (Zlength v = 9; Forall (fun a => 0 <= a < 2^62) v; signed62_val v = feval l)
   RETURN ()
   SEP (signed62_at shr v r; fe_at sha l a).

(** r = a, for limbs of a in [0, 2^62) with a value in [0, p): a normalized field element with
    the same value. *)
Definition fe_from_signed62_spec :=
 DECLARE _secp521r1_fe_from_signed62
 WITH r : val, a : val, shr : share, sha : share, v : list Z
 PRE [ tptr t_fe, tptr t_signed62 ]
   PROP (writable_share shr; readable_share sha; Zlength v = 9;
         Forall (fun a => 0 <= a < 2^62) v; 0 <= signed62_val v < p521)
   PARAMS (r; a)
   SEP (data_at_ shr t_fe r; signed62_at sha v a)
 POST [ tvoid ]
   EX l : list Z,
   PROP (fe_norm l; feval l = signed62_val v)
   RETURN ()
   SEP (fe_at shr l r; signed62_at sha v a).

Definition signed62_specs : funspecs := [fe_to_signed62_spec; fe_from_signed62_spec].
