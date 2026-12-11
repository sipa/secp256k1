(** Specifications of secp521r1_ge_to_bytes and secp521r1_ge_from_bytes (group.h), which copy a
    secp521r1_ge_storage to and from a buffer of unsigned char with memcpy. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.gs_storage.
Require Export fv521.by_bytes.

(** A buffer of 144 unsigned char at [buf] that holds the 18 words of a secp521r1_ge_storage
    for the coordinates [x] and [y]: 9 words whose value is the representative of [x] in [0, p),
    then 9 for [y] (the conditions of [fe_storage_rep]). The words are in the buffer as memcpy
    puts them there ([u64s_bytes_at]): the buffer need not be aligned. *)
Definition ge_bytes_rep (sh : share) (x y : Z) (buf : val) : mpred :=
  EX wx : list Z, EX wy : list Z,
  !! (Zlength wx = 9 /\ Forall is_u64 wx /\ storage_val wx = x mod p521 /\
      Zlength wy = 9 /\ Forall is_u64 wy /\ storage_val wy = y mod p521) &&
  u64s_bytes_at sh (wx ++ wy) buf.

Lemma ge_bytes_rep_intro : forall sh x y wx wy buf,
  Zlength wx = 9 -> Forall is_u64 wx -> storage_val wx = x mod p521 ->
  Zlength wy = 9 -> Forall is_u64 wy -> storage_val wy = y mod p521 ->
  u64s_bytes_at sh (wx ++ wy) buf |-- ge_bytes_rep sh x y buf.
Proof. intros. unfold ge_bytes_rep. Exists wx wy. entailer!. Qed.

(** The buffer is 144 bytes of memory. *)
Lemma ge_bytes_rep_memory_block : forall sh x y buf,
  ge_bytes_rep sh x y buf |-- memory_block sh 144 buf.
Proof.
  intros. unfold ge_bytes_rep. Intros wx wy.
  sep_apply (u64s_bytes_at_memory_block sh (wx ++ wy) buf).
  rewrite Zlength_app. replace (8 * (Zlength wx + Zlength wy)) with 144 by lia.
  apply derives_refl.
Qed.

Lemma ge_bytes_rep_isptr : forall sh x y buf, ge_bytes_rep sh x y buf |-- !! isptr buf.
Proof.
  intros. unfold ge_bytes_rep. Intros wx wy. apply u64s_bytes_at_isptr.
Qed.

#[export] Hint Resolve ge_bytes_rep_isptr : saturate_local.

Lemma ge_bytes_rep_valid_pointer : forall sh x y buf,
  sepalg.nonidentity sh -> ge_bytes_rep sh x y buf |-- valid_pointer buf.
Proof.
  intros. sep_apply ge_bytes_rep_memory_block. apply memory_block_valid_ptr; [assumption | lia].
Qed.
#[export] Hint Resolve ge_bytes_rep_valid_pointer : valid_pointer.

(** ** A secp521r1_ge_storage is such a buffer *)

Lemma fe_storage_compatible : forall p,
  field_compatible t_fe_storage [] p -> field_compatible (tarray tulong 9) [] p.
Proof.
  intros p FC.
  pose proof (field_compatible_nested_field t_fe_storage [StructField _n] p
                ltac:(auto with field_compatible)) as H.
  change (field_compatible (tarray tulong 9) [] (offset_val 0 p)) in H.
  rewrite isptr_offset_val_zero in H by (destruct FC; assumption). exact H.
Qed.

Lemma ge_storage_compatible : forall p, field_compatible t_ge_storage [] p ->
  field_compatible t_fe_storage [] (offset_val 0 p) /\
  field_compatible t_fe_storage [] (offset_val 72 p).
Proof.
  intros p FC. split.
  - exact (field_compatible_nested_field t_ge_storage [StructField _x] p
             ltac:(auto with field_compatible)).
  - exact (field_compatible_nested_field t_ge_storage [StructField _y] p
             ltac:(auto with field_compatible)).
Qed.

(** A secp521r1_fe_storage as its array of words. *)
Lemma fe_storage_array : forall sh (l : list val) p, field_compatible t_fe_storage [] p ->
  data_at sh t_fe_storage l p = data_at sh (tarray tulong 9) l p.
Proof.
  intros sh l p FC.
  unfold_data_at (data_at sh t_fe_storage _ p). rewrite field_at_data_at.
  rewrite field_address_offset by auto with field_compatible.
  change (nested_field_offset t_fe_storage [StructField _n]) with 0.
  rewrite isptr_offset_val_zero by (destruct FC; assumption). reflexivity.
Qed.

Lemma ge_storage_rep_bytes : forall sh x y p, readable_share sh ->
  ge_storage_rep sh x y p |-- ge_bytes_rep sh x y p.
Proof.
  intros sh x y p Hr. unfold ge_storage_rep, fe_storage_rep, ge_bytes_rep.
  Intros wx wy. Exists wx wy.
  assert_PROP (field_compatible t_fe_storage [] (offset_val 0 p)) as FCx by entailer!.
  assert_PROP (field_compatible t_fe_storage [] (offset_val 72 p)) as FCy by entailer!.
  assert (Hp : isptr p) by (destruct FCx as [Hp _]; destruct p; try contradiction; exact I).
  rewrite !fe_storage_array by assumption.
  rewrite u64s_bytes_at_app.
  replace (8 * Zlength wx) with 72 by lia.
  pose proof (data_at_u64s_bytes_at sh wx (offset_val 0 p) Hr) as Hx.
  pose proof (data_at_u64s_bytes_at sh wy (offset_val 72 p) Hr) as Hy.
  replace (Zlength wx) with 9 in Hx by lia. replace (Zlength wy) with 9 in Hy by lia.
  sep_apply Hx. sep_apply Hy.
  rewrite isptr_offset_val_zero by assumption.
  entailer!.
Qed.

Lemma ge_bytes_rep_storage : forall sh x y p, field_compatible t_ge_storage [] p ->
  ge_bytes_rep sh x y p |-- ge_storage_rep sh x y p.
Proof.
  intros sh x y p FC. unfold ge_storage_rep, fe_storage_rep, ge_bytes_rep.
  Intros wx wy. Exists wx wy.
  destruct (ge_storage_compatible p FC) as [FCx FCy].
  assert (Hp : isptr p) by (destruct FC; assumption).
  rewrite !fe_storage_array by assumption.
  rewrite u64s_bytes_at_app.
  replace (8 * Zlength wx) with 72 by lia.
  pose proof (u64s_bytes_at_data_at sh wx (offset_val 0 p)) as Hx.
  pose proof (u64s_bytes_at_data_at sh wy (offset_val 72 p)) as Hy.
  replace (Zlength wx) with 9 in Hx by lia. replace (Zlength wy) with 9 in Hy by lia.
  specialize (Hx (fe_storage_compatible _ FCx)). specialize (Hy (fe_storage_compatible _ FCy)).
  rewrite isptr_offset_val_zero in Hx by assumption.
  sep_apply Hx. sep_apply Hy.
  rewrite isptr_offset_val_zero by assumption.
  entailer!.
Qed.

(** ** Specifications

    As for the other functions of group.h, secp521r1_ge_X and secp521r1_ge_impl_X have the same
    specification. *)

(** The buffer holds the stored form of the coordinates of [a] afterwards. As for
    secp521r1_ge_to_storage, the coordinates are within the limits of group.h. *)
Abbreviation ge_to_bytes_funspec :=
 (WITH buf : val, a : val, shb : share, sha : share, mx : Z, nx : bool, my : Z, ny : bool,
      x : Z, y : Z, inf : bool
 PRE [ tptr tuchar, tptr t_ge ]
   PROP (writable_share shb; readable_share sha; mx <= 4; my <= 3)
   PARAMS (buf; a)
   SEP (memory_block shb 144 buf; ge_rep_m sha mx nx my ny x y inf a)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (ge_bytes_rep shb x y buf; ge_rep_m sha mx nx my ny x y inf a)).
Definition ge_to_bytes_impl_spec := (_secp521r1_ge_impl_to_bytes, ge_to_bytes_funspec).
Definition ge_to_bytes_spec := (_secp521r1_ge_to_bytes, ge_to_bytes_funspec).

(** The result has the coordinates that the buffer holds, normalized, and is not infinity (as
    for secp521r1_ge_from_storage). *)
Abbreviation ge_from_bytes_funspec :=
 (WITH r : val, buf : val, shr : share, shb : share, x : Z, y : Z
 PRE [ tptr t_ge, tptr tuchar ]
   PROP (writable_share shr; readable_share shb)
   PARAMS (r; buf)
   SEP (data_at_ shr t_ge r; ge_bytes_rep shb x y buf)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (ge_rep_m shr 1 true 1 true x y false r; ge_bytes_rep shb x y buf)).
Definition ge_from_bytes_impl_spec := (_secp521r1_ge_impl_from_bytes, ge_from_bytes_funspec).
Definition ge_from_bytes_spec := (_secp521r1_ge_from_bytes, ge_from_bytes_funspec).

Definition by_specs : funspecs :=
  [ge_to_bytes_impl_spec; ge_to_bytes_spec; ge_from_bytes_impl_spec; ge_from_bytes_spec].
