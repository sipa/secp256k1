(** The specification of memcpy that the calls are verified with.

    It is not assumed. What the proofs assume of memcpy is [memcpy_memvals_spec] of
    by_memvals.v (memcpy copies memory values), and by_memvals.v derives [memcpy_spec] from it
    ([memcpy_spec_sub]); a call is verified with [forward_call memcpy_spec_sub witness].

    [memcpy_spec] is stated for memory that holds 64-bit values at any alignment
    ([u64s_bytes_at] of by_bytes.v): the destination holds the same values afterwards, whatever
    its alignment. This covers the copies between arrays of uint64_t
    (secp521r1_fe_impl_normalize) and the copies between a struct of uint64_t and a buffer of
    unsigned char (secp521r1_ge_impl_to_bytes, secp521r1_ge_impl_from_bytes). The two regions
    do not overlap: [shp] is writable and [shq] readable. *)
Require Import fv521.base.
Require Export fv521.by_bytes.

Definition memcpy_spec :=
 DECLARE _memcpy
 WITH p : val, q : val, shp : share, shq : share, ws : list Z
 PRE [ tptr tvoid, tptr tvoid, tulong ]
   PROP (writable_share shp; readable_share shq; 0 < Zlength ws;
         8 * Zlength ws <= Int64.max_unsigned)
   PARAMS (p; q; Vlong (Int64.repr (8 * Zlength ws)))
   SEP (memory_block shp (8 * Zlength ws) p; u64s_bytes_at shq ws q)
 POST [ tptr tvoid ]
   PROP () RETURN (p)
   SEP (u64s_bytes_at shp ws p; u64s_bytes_at shq ws q).

(** The return value is a pointer (the same for the assumed specification:
    [memcpy_memvals_ret_ok] of by_memvals.v). *)
Lemma memcpy_ret_ok : forall (shp shq : share) (ws : list Z) (p q : val),
  u64s_bytes_at shp ws p * (u64s_bytes_at shq ws q * emp) |-- !! is_pointer_or_null p.
Proof.
  intros. sep_apply (u64s_bytes_at_isptr shp ws p). Intros.
  apply prop_right. apply isptr_is_pointer_or_null. assumption.
Qed.

(** ** Copies between arrays of uint64_t

    What the callers that copy an array of uint64_t to another one need before and after the
    call. *)

(** The destination and the source before the call. *)
Lemma memcpy_u64s_pre : forall shp shq ws p q, readable_share shq ->
  data_at_ shp (tarray tulong (Zlength ws)) p * data_at shq (tarray tulong (Zlength ws)) (u64s ws) q
  |-- memory_block shp (8 * Zlength ws) p * u64s_bytes_at shq ws q.
Proof.
  intros. sep_apply (data_at_u64s_bytes_at shq ws q).
  rewrite data_at__memory_block. Intros.
  pose proof (Zlength_nonneg ws).
  replace (sizeof (tarray tulong (Zlength ws))) with (8 * Zlength ws)
    by (simpl; rewrite Z.max_r by lia; lia).
  cancel.
Qed.

(** The destination and the source after the call. *)
Lemma memcpy_u64s_post : forall shp shq ws p q,
  field_compatible (tarray tulong (Zlength ws)) [] p ->
  field_compatible (tarray tulong (Zlength ws)) [] q ->
  u64s_bytes_at shp ws p * u64s_bytes_at shq ws q
  |-- data_at shp (tarray tulong (Zlength ws)) (u64s ws) p *
      data_at shq (tarray tulong (Zlength ws)) (u64s ws) q.
Proof.
  intros. sep_apply (u64s_bytes_at_data_at shp ws p). sep_apply (u64s_bytes_at_data_at shq ws q).
  cancel.
Qed.
