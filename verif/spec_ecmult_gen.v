(** Specifications of the multiplication of the generator in constant time,
    src/secp521r1/ecmult_gen_impl.h, for the default configuration (11 blocks, 6 teeth, spacing
    8).

    The main statement is that of secp521r1_ecmult_gen_gej: for a built context and a scalar
    gn, the result stands for gn G ([pt_mul gn G521] of Ecm.v). The function computes it with
    a signed-digit multi-comb from the table secp521r1_ecmult_gen_prec_table, which is not
    part of the program here (fe_ge.v only declares it): the specifications take what the
    table has to hold as a precondition ([ecmult_gen_table_at]). eg_model.v and eg_comb.v have
    the mathematics. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.fe_lemmas fv521.spec_group.
Require Import fv521.gb_spec fv521.spec_scalar fv521.spec_ecmult.
Require Export fv521.Ecm fv521.eg_model fv521.eg_comb fv521.spec_rotr32.

(** ** The context *)

Definition t_ecmult_gen_ctx : type := Tstruct _secp521r1_ecmult_gen_context noattr.

(** A built generator context at [p]: the member built is 1, as
    secp521r1_ecmult_gen_context_build sets it, and the other members are as
    secp521r1_ecmult_gen_blind leaves them. There is a blinding value b such that
    scalar_offset is the scalar (2^528 - 1)/2 - b modulo n and ge_offset is the point b G,
    which is not infinity ([eg_ctx] of eg_comb.v); and proj_blind is a field element of
    magnitude 1 that is not zero. The predicate does not say which values these are.

    The members scalar_offset, ge_offset and proj_blind are at [offset_val 8 p],
    [offset_val 80 p] and [offset_val 232 p]; the bytes 4 to 7 are padding. *)
Definition ecmult_gen_ctx_at (sh : share) (p : val) : mpred :=
  EX so : Z, EX ox : Z, EX oy : Z, EX pb : Z,
  !! (field_compatible t_ecmult_gen_ctx [] p /\ ~ feq pb 0 /\
      exists b, eg_ctx b so (Aff ox oy)) &&
  (field_at sh t_ecmult_gen_ctx [StructField _built] (Vint (Int.repr 1)) p *
   spacer sh 4 8 p *
   scalar_rep sh so (offset_val 8 p) *
   ge_rep sh ox oy false (offset_val 80 p) *
   fe_rep sh 1 false pb (offset_val 232 p))%logic.

Lemma ecmult_gen_ctx_at_local_facts : forall sh p,
  ecmult_gen_ctx_at sh p |-- !! (isptr p /\ field_compatible t_ecmult_gen_ctx [] p).
Proof.
  intros. unfold ecmult_gen_ctx_at. Intros so ox oy pb. apply prop_right.
  split; [|assumption]. match goal with H : field_compatible _ _ _ |- _ => destruct H as [? _] end.
  assumption.
Qed.
#[export] Hint Resolve ecmult_gen_ctx_at_local_facts : saturate_local.

Lemma ecmult_gen_ctx_at_valid_pointer : forall sh p,
  sepalg.nonidentity sh -> ecmult_gen_ctx_at sh p |-- valid_pointer p.
Proof.
  intros. unfold ecmult_gen_ctx_at. Intros so ox oy pb.
  rewrite (field_at_data_at sh t_ecmult_gen_ctx [StructField _built]).
  rewrite field_address_offset by auto with field_compatible.
  simpl. rewrite isptr_offset_val_zero by (destruct H0; assumption).
  auto with valid_pointer.
Qed.
#[export] Hint Resolve ecmult_gen_ctx_at_valid_pointer : valid_pointer.

(** The members of a secp521r1_ecmult_gen_context, where the predicate has them. *)
Lemma ecmult_gen_ctx_data_split : forall sh (b : val) (so : list val)
    (go : list val * (list val * val)) (pb : list val) p,
  field_compatible t_ecmult_gen_ctx [] p ->
  data_at sh t_ecmult_gen_ctx (b, (so, (go, pb))) p =
  (field_at sh t_ecmult_gen_ctx [StructField _built] b p * spacer sh 4 8 p *
   data_at sh t_scalar so (offset_val 8 p) * data_at sh t_ge go (offset_val 80 p) *
   data_at sh t_fe pb (offset_val 232 p))%logic.
Proof.
  intros.
  unfold_data_at (data_at sh t_ecmult_gen_ctx _ p).
  rewrite (field_at_data_at sh t_ecmult_gen_ctx [StructField _scalar_offset]).
  rewrite (field_at_data_at sh t_ecmult_gen_ctx [StructField _ge_offset]).
  rewrite (field_at_data_at sh t_ecmult_gen_ctx [StructField _proj_blind]).
  rewrite !field_address_offset by auto with field_compatible.
  simpl. rewrite <- !sepcon_assoc. reflexivity.
Qed.

(** ** The constants *)

(** The 352 entries [l] of secp521r1_ecmult_gen_prec_table, row after row (11 rows of 32
    entries): the entry [idx] of the row [blk] is the point [eg_table_pt blk idx] of
    eg_comb.v, which is the multiple [eg_entry blk idx] of G/2. *)
Definition eg_table_ok (l : list (Z * Z)) : Prop :=
  Zlength l = 352 /\
  forall blk idx, 0 <= blk < 11 -> 0 <= idx < 32 ->
    pt_eq (Aff (fst (Znth (32 * blk + idx) l)) (snd (Znth (32 * blk + idx) l)))
          (eg_table_pt blk idx).

(** The table in memory, as an array of 352 stored group elements. *)
Definition ecmult_gen_table_at (gv : globals) : mpred :=
  EX l : list (Z * Z),
  !! eg_table_ok l && ge_storage_array Ers l (gv _secp521r1_ecmult_gen_prec_table).

(** The constants that the functions of this file read: the table, n for the sum of two
    scalars, the field element 1 for the additions, and the modulus of the field for the
    inverse in secp521r1_ecmult_gen_ge. *)
Definition ecmult_gen_consts (gv : globals) : mpred :=
  (ecmult_gen_table_at gv * sc_order_at gv * fe_one_rep gv * modinfo_fe_at gv)%logic.

(** ** The functions of ecmult_gen_impl.h *)

(** The context is built: the result is the member built, which is 1. *)
Definition ecmult_gen_context_is_built_spec :=
 DECLARE _secp521r1_ecmult_gen_context_is_built
 WITH ctx : val, sh : share
 PRE [ tptr t_ecmult_gen_ctx ]
   PROP (readable_share sh) PARAMS (ctx) SEP (ecmult_gen_ctx_at sh ctx)
 POST [ tint ]
   PROP () RETURN (Vint (Int.repr 1)) SEP (ecmult_gen_ctx_at sh ctx).

(** r = x G, in Jacobian coordinates. *)
Definition ecmult_gen_gej_spec :=
 DECLARE _secp521r1_ecmult_gen_gej
 WITH ctx : val, r : val, gn : val, shc : share, shr : share, shn : share, x : Z, gv : globals
 PRE [ tptr t_ecmult_gen_ctx, tptr t_gej, tptr t_scalar ]
   PROP (readable_share shc; writable_share shr; readable_share shn)
   PARAMS (ctx; r; gn) GLOBALS (gv)
   SEP (ecmult_gen_ctx_at shc ctx; data_at_ shr t_gej r; scalar_rep shn x gn;
        ecmult_gen_consts gv)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (ecmult_gen_ctx_at shc ctx; gej_is shr (pt_mul x G521) r; scalar_rep shn x gn;
        ecmult_gen_consts gv).

(** r = x G, in affine coordinates [x'], [y'], which are products (magnitude 1, not
    normalized), as secp521r1_ge_set_gej leaves them. The result is infinity only for the
    scalar 0. *)
Definition ecmult_gen_ge_spec :=
 DECLARE _secp521r1_ecmult_gen_ge
 WITH ctx : val, r : val, a : val, shc : share, shr : share, shn : share, x : Z, gv : globals
 PRE [ tptr t_ecmult_gen_ctx, tptr t_ge, tptr t_scalar ]
   PROP (readable_share shc; writable_share shr; readable_share shn)
   PARAMS (ctx; r; a) GLOBALS (gv)
   SEP (ecmult_gen_ctx_at shc ctx; data_at_ shr t_ge r; scalar_rep shn x a;
        ecmult_gen_consts gv)
 POST [ tvoid ]
   EX x' : Z, EX y' : Z,
   PROP (ge_pt (pt_mul x G521) x' y' (x =? 0))
   RETURN ()
   SEP (ecmult_gen_ctx_at shc ctx; ge_rep_m shr 1 false 1 false x' y' (x =? 0) r;
        scalar_rep shn x a; ecmult_gen_consts gv).

Definition ecmult_gen_specs : funspecs :=
  [ecmult_gen_context_is_built_spec; ecmult_gen_gej_spec; ecmult_gen_ge_spec].
