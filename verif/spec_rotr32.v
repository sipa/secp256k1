(** Specification of secp256k1_rotr32 (src/util.h): the rotation of a 32-bit word to the
    right. eg_rotr32.v has the function [rotr32] on integers and what it does to the bits. *)
Require Import fv521.base.
Require Export fv521.eg_rotr32.

(** x rotated to the right by [by'] bits, modulo 32. *)
Definition rotr32_spec :=
 DECLARE _secp256k1_rotr32
 WITH x : Z, by' : Z
 PRE [ tuint, tuint ]
   PROP (0 <= x < 2^32; 0 <= by' < 2^32)
   PARAMS (Vint (Int.repr x); Vint (Int.repr by'))
   SEP ()
 POST [ tuint ]
   PROP () RETURN (Vint (Int.repr (rotr32 x by'))) SEP ().

Definition rotr32_specs : funspecs := [rotr32_spec].
