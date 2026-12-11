(** Specifications of secp521r1_fe_impl_get_bounds and of the functions that clear memory. *)
Require Import fv521.base fv521.spec_fe.
Require Export fv521.cl_lemmas.

(** ** secp521r1_fe_impl_get_bounds *)

(** Sets r to the largest limbs of magnitude [m], which are normalized if [m] is 0. *)
Definition fe_get_bounds_spec :=
 DECLARE _secp521r1_fe_impl_get_bounds
 WITH r : val, sh : share, m : Z
 PRE [ tptr t_fe, tint ]
   PROP (writable_share sh; 0 <= m <= 32)
   PARAMS (r; Vint (Int.repr m))
   SEP (data_at_ sh t_fe r)
 POST [ tvoid ]
   PROP (fe_mag m (fe_bounds_limbs m); m = 0 -> fe_norm (fe_bounds_limbs m))
   RETURN ()
   SEP (fe_at sh (fe_bounds_limbs m) r).

(** The result as a field element in the sense of field.h: of magnitude [m], normalized if [m]
    is 0. *)
Lemma fe_bounds_rep : forall sh m r, 0 <= m <= 32 ->
  fe_at sh (fe_bounds_limbs m) r |-- fe_rep sh m (m =? 0) (feval (fe_bounds_limbs m)) r.
Proof.
  intros sh m r Hm. unfold fe_rep. Exists (fe_bounds_limbs m).
  apply andp_right; [apply prop_right | apply derives_refl].
  split; [apply fe_bounds_limbs_mag; assumption|].
  split; [|reflexivity].
  intro H. apply fe_bounds_limbs_norm. apply Z.eqb_eq. assumption.
Qed.

(** ** Clearing memory

    The comment of secp256k1_memclear_explicit says that its callers must not rely on what the
    memory contains afterwards. The specifications say that much and no more: the functions may
    write to the [len] bytes at [ptr], which have to be writable, and to nothing else. *)

(** The proofs assume this specification. The function is a call of memset through a local
    pointer to it, and Verifiable C has no rule for the assignment of memset to that pointer:
    see cl_memzero_note.v. *)
Definition memzero_explicit_spec :=
 DECLARE _secp256k1_memzero_explicit
 WITH ptr : val, len : Z, sh : share
 PRE [ tptr tvoid, tulong ]
   PROP (writable_share sh; 0 <= len <= Ptrofs.max_unsigned)
   PARAMS (ptr; Vlong (Int64.repr len))
   SEP (memory_block sh len ptr)
 POST [ tvoid ]
   PROP () RETURN () SEP (memory_block sh len ptr).

(** The C library function memset, as far as secp256k1_memzero_explicit needs it: it is memory
    safe and returns its first argument. That it writes the bytes is not said. Only
    cl_memzero_note.v uses this specification; it is not an assumption of the theorem of
    all_correct.v. *)
Definition memset_spec :=
 DECLARE _memset
 WITH p : val, c : int, n : Z, sh : share
 PRE [ tptr tvoid, tint, tulong ]
   PROP (writable_share sh; 0 <= n <= Ptrofs.max_unsigned)
   PARAMS (p; Vint c; Vlong (Int64.repr n))
   SEP (memory_block sh n p)
 POST [ tptr tvoid ]
   PROP () RETURN (p) SEP (memory_block sh n p).

Definition memclear_explicit_spec :=
 DECLARE _secp256k1_memclear_explicit
 WITH ptr : val, len : Z, sh : share
 PRE [ tptr tvoid, tulong ]
   PROP (writable_share sh; 0 <= len <= Ptrofs.max_unsigned)
   PARAMS (ptr; Vlong (Int64.repr len))
   SEP (memory_block sh len ptr)
 POST [ tvoid ]
   PROP () RETURN () SEP (memory_block sh len ptr).

Definition fe_clear_spec :=
 DECLARE _secp521r1_fe_clear
 WITH a : val, sh : share
 PRE [ tptr t_fe ]
   PROP (writable_share sh) PARAMS (a) SEP (data_at_ sh t_fe a)
 POST [ tvoid ]
   PROP () RETURN () SEP (data_at_ sh t_fe a).

(** All of the above but [memset_spec]. [memzero_explicit_spec] is assumed, the others are
    proved in verif_cl_bounds.v and verif_cl_clear.v. *)
Definition cl_specs : funspecs :=
  [memzero_explicit_spec; memclear_explicit_spec; fe_get_bounds_spec; fe_clear_spec].
