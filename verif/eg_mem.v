(** Memory in the proof of secp521r1_ecmult_gen_gej: the result r while the function runs, the
    variable adds, and the entries of the table. Nothing is assumed here; the specification
    of memset that the proof uses is [memset_spec] of mem_bytes.v. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.gb_spec.
Require Import fv521.gb_array fv521.spec_scalar fv521.sc_lemmas fv521.spec_ecmult fv521.ecm_lemmas.
Require Import fv521.by_bytes fv521.by_spec fv521.by_uchars fv521.mem_bytes.
Require Import fv521.gs_storage fv521.spec_ecmult_gen fv521.eg_bits fv521.eg_int.

(** r in the round [off] of the outer loop, before the block [blk]: not set while the flag
    first is, then the multiple [eg_acc d off blk] of half the generator. *)
Definition eg_r_at (shr : share) (d off blk : Z) (r : val) : mpred :=
  if eg_first off blk then data_at_ shr t_gej r
  else gej_is shr (pt_mul (eg_acc d off blk) eg_H) r.

(** The variable adds holds a pair of coordinates. *)
Definition ge_storage_any (sh : share) (p : val) : mpred := EX c : Z * Z, ge_storage_at sh c p.

Lemma ge_storage_any_intro : forall sh c p, ge_storage_at sh c p |-- ge_storage_any sh p.
Proof. intros. unfold ge_storage_any. Exists c. apply derives_refl. Qed.

Lemma ge_storage_any_memory_block : forall sh p,
  ge_storage_any sh p |-- memory_block sh 144 p.
Proof.
  intros. unfold ge_storage_any, ge_storage_at. Intros c.
  sep_apply (ge_storage_rep_forget sh (fst c) (snd c) p).
  rewrite data_at__memory_block. Intros. apply derives_refl.
Qed.

(** A secp521r1_ge_storage before memset(&adds, 0, sizeof(adds)), and after it: the stored
    form of the coordinates 0 and 0. *)
Lemma ge_storage_memory_block : forall sh p,
  data_at_ sh t_ge_storage p |-- memory_block sh 144 p.
Proof. intros. rewrite data_at__memory_block. Intros. apply derives_refl. Qed.

Lemma zeros_ge_storage_rep : forall sh p,
  readable_share sh -> field_compatible t_ge_storage [] p ->
  bytes_at sh (Zrepeat 0 144) p |-- ge_storage_rep sh 0 0 p.
Proof.
  intros sh p Hr FC. rewrite bytes_at_Zrepeat by lia.
  sep_apply (zeros_ge_bytes_rep sh p Hr).
  apply ge_bytes_rep_storage. exact FC.
Qed.

(** The entry [k] of a table, and the rest of the table. *)
Lemma eg_table_take : forall (l : list (Z * Z)) p k, isptr p -> 0 <= k < Zlength l ->
  elems 144 (ge_storage_at Ers) l p =
  (ge_storage_rep Ers (fst (Znth k l)) (snd (Znth k l)) (offset_val (144 * k) p) *
   hole 144 (ge_storage_at Ers) k l p)%logic.
Proof.
  intros. rewrite (elems_take 144 (ge_storage_at Ers) l k p) by assumption. reflexivity.
Qed.

(** The arguments of secp521r1_ge_storage_cmov(&adds, &table[block][index], index == abs) as
    the symbolic execution has them: the second one is the entry 32 block + index of the
    table, taken as one array. *)
Lemma eg_cmov_params : forall (a tp : val) blk index abs,
  isptr a -> isptr tp -> 0 <= index < 32 -> 0 <= abs < 32 ->
  [eval_cast (tptr t_ge_storage) (tptr t_ge_storage) a;
   eval_cast (tptr t_ge_storage) (tptr t_ge_storage)
     (offset_val (sizeof (tarray t_ge_storage 32) * blk + sizeof t_ge_storage * index) tp);
   eval_cast tint tint (bool2val (Int.eq (Int.repr index) (Int.repr abs)))] =
  [a; offset_val (144 * (32 * blk + index)) tp; bool_int (index =? abs)].
Proof.
  intros a tp blk index abs Ha Htp Hi Habs.
  change (sizeof (tarray t_ge_storage 32)) with 4608. change (sizeof t_ge_storage) with 144.
  replace (4608 * blk + 144 * index) with (144 * (32 * blk + index)) by lia.
  rewrite (eg_index_eq_int index abs Hi Habs).
  destruct a; try contradiction. destruct tp; try contradiction.
  unfold bool_int. destruct (index =? abs); reflexivity.
Qed.

(** The context and the table, from their parts. *)
Lemma ecmult_gen_ctx_at_intro : forall sh so ox oy pb p,
  field_compatible t_ecmult_gen_ctx [] p -> ~ feq pb 0 ->
  (exists b, eg_ctx b so (Aff ox oy)) ->
  field_at sh t_ecmult_gen_ctx [StructField _built] (Vint (Int.repr 1)) p *
  spacer sh 4 8 p * scalar_rep sh so (offset_val 8 p) *
  ge_rep sh ox oy false (offset_val 80 p) * fe_rep sh 1 false pb (offset_val 232 p)
  |-- ecmult_gen_ctx_at sh p.
Proof.
  intros sh so ox oy pb p FC Hpb Hctx. unfold ecmult_gen_ctx_at.
  Exists so ox oy pb. entailer!.
Qed.

Lemma ecmult_gen_table_at_intro : forall gv (l : list (Z * Z)),
  Zlength l = 352 ->
  (forall blk idx, 0 <= blk < 11 -> 0 <= idx < 32 ->
     pt_eq (Aff (fst (Znth (32 * blk + idx) l)) (snd (Znth (32 * blk + idx) l)))
           (eg_table_pt blk idx)) ->
  field_compatible (tarray t_ge_storage 352) [] (gv _secp521r1_ecmult_gen_prec_table) ->
  elems 144 (ge_storage_at Ers) l (gv _secp521r1_ecmult_gen_prec_table)
  |-- ecmult_gen_table_at gv.
Proof.
  intros gv l Hlen Htab FC. unfold ecmult_gen_table_at, ge_storage_array.
  Exists l. rewrite Hlen. entailer!. split; assumption.
Qed.
