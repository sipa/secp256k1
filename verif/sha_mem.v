(** The memory of a secp256k1_sha256 object in parts: the proofs of secp256k1_sha256_write and
    secp256k1_sha256_finalize pass the eight words and the buffer to other functions. *)
Require Import fv521.base fv521.spec_fe fv521.Sha256 fv521.spec_hash.
Require Import fv521.mem_bytes.

(** An array of bytes in memory has fewer than 2^64 bytes. *)
Lemma bytes_at_length_bound : forall sh bs p,
  bytes_at sh bs p |-- !! (Zlength bs < Ptrofs.modulus).
Proof.
  intros. unfold bytes_at. entailer!.
  destruct H as [Hp [_ [Hs _]]]. destruct p; try contradiction.
  simpl in Hs. pose proof (Zlength_nonneg bs). rewrite Z.max_r in Hs by lia.
  pose proof (Ptrofs.unsigned_range i). lia.
Qed.

(** Two arrays of bytes, one after the other, are one array. *)
Lemma bytes_at_app_join : forall sh a b n p, Zlength a = n ->
  bytes_at sh a p * bytes_at sh b (offset_val n p) |-- bytes_at sh (a ++ b) p.
Proof. intros sh a b n p <-. rewrite bytes_at_app. apply derives_refl. Qed.

(** The first [k] bytes of an array and the bytes after them are the array. *)
Lemma bytes_at_split_join : forall sh bs k p, 0 <= k <= Zlength bs ->
  bytes_at sh (sublist 0 k bs) p * bytes_at sh (sublist k (Zlength bs) bs) (offset_val k p)
  |-- bytes_at sh bs p.
Proof. intros. rewrite <- bytes_at_split by assumption. apply derives_refl. Qed.

(** An array of unsigned char without values is its first [k] elements and the other ones. *)
Lemma uchars_split_at_ : forall sh n k p, 0 <= k <= n ->
  data_at_ sh (tarray tuchar n) p =
  (data_at_ sh (tarray tuchar k) p * data_at_ sh (tarray tuchar (n - k)) (offset_val k p))%logic.
Proof.
  intros sh n k p Hk. rewrite !uchars_memory_block by lia.
  replace n with (k + (n - k)) at 1 by lia. apply memory_block_split_at; lia.
Qed.

(** No bytes, at a pointer, are nothing. *)
Lemma bytes_at_nil : forall sh p, isptr p -> bytes_at sh [] p = emp.
Proof.
  intros sh p Hp. unfold bytes_at. change (Zlength (@nil Z)) with 0. cbn [map].
  rewrite data_at_zero_array_eq by (reflexivity || assumption). reflexivity.
Qed.

(** ** Values of C expressions *)

(** [p + n] for a pointer to unsigned char and a 64-bit [n]. *)
Lemma ptr_add_u64 : forall p n, isptr p -> 0 <= n <= Int64.max_unsigned ->
  force_val (sem_binary_operation' Oadd (tptr tuchar) tulong p (Vlong (Int64.repr n))) =
  offset_val n p.
Proof.
  intros p n Hp Hn. destruct p; try contradiction.
  cbn. unfold Ptrofs.of_int64. rewrite Int64.unsigned_repr by exact Hn.
  rewrite Ptrofs.mul_commut, Ptrofs.mul_one. reflexivity.
Qed.

(** A test of a value that was computed as a truth value. *)
Lemma typed_true_if : forall b : bool,
  typed_true tint (if b then Vtrue else Vfalse) -> b = true.
Proof. intros [|] H; [reflexivity | inversion H]. Qed.

Lemma typed_false_if : forall b : bool,
  typed_false tint (if b then Vtrue else Vfalse) -> b = false.
Proof. intros [|] H; [inversion H | reflexivity]. Qed.

(** ** The members of the object *)

(** The buffer of an object at [p] is at [p + 32]. *)
Lemma sha256_buf_compatible : forall p,
  field_compatible t_sha256 [] p -> field_compatible (tarray tuchar 64) [] (offset_val 32 p).
Proof.
  intros p FC.
  assert (FC' : field_compatible t_sha256 [StructField _buf] p) by auto with field_compatible.
  exact (field_compatible_nested_field t_sha256 [StructField _buf] p FC').
Qed.

(** The object as the array of its eight words, its buffer and its counter. *)
Lemma sha256_obj_eq : forall sh (S B : list val) (C : val) p,
  field_compatible t_sha256 [] p ->
  data_at sh t_sha256 (S, (B, C)) p =
  (data_at sh (tarray tuint 8) S p * data_at sh (tarray tuchar 64) B (offset_val 32 p) *
   field_at sh t_sha256 [StructField _bytes] C p)%logic.
Proof.
  intros sh S B C p FC.
  unfold_data_at (data_at sh t_sha256 _ p).
  rewrite (field_at_data_at sh t_sha256 [StructField _s]).
  rewrite (field_at_data_at sh t_sha256 [StructField _buf]).
  rewrite !field_compatible_field_address by auto with field_compatible.
  simpl nested_field_offset. simpl nested_field_type.
  rewrite isptr_offset_val_zero by (destruct FC; assumption).
  rewrite sepcon_assoc. reflexivity.
Qed.

(** ** A buffer that is filled in part *)

(** An array of [n] unsigned char that starts with the bytes [buf]: the bytes, and memory after
    them. *)
Lemma data_at_bytes_rest : forall sh n (buf : list Z) (rest : list val) q,
  Zlength buf + Zlength rest = n ->
  data_at sh (tarray tuchar n) (map Vint (map Int.repr buf) ++ rest) q
  |-- bytes_at sh buf q * memory_block sh (n - Zlength buf) (offset_val (Zlength buf) q).
Proof.
  intros sh n buf rest q L.
  pose proof (Zlength_nonneg buf); pose proof (Zlength_nonneg rest).
  assert_PROP (field_compatible (tarray tuchar n) [] q) as FC by entailer!.
  rewrite (split2_data_at_Tarray_app (Zlength buf) n sh tuchar _ rest q)
    by (change (reptype tuchar) with val; rewrite ?Zlength_map; lia).
  rewrite arr_field_address0 by (auto; lia).
  replace (sizeof tuchar * Zlength buf) with (Zlength buf) by (simpl; lia).
  unfold bytes_at. cancel.
  eapply derives_trans; [apply data_at_data_at_|].
  rewrite uchars_memory_block by lia. apply derives_refl.
Qed.

(** The other direction: what is after the bytes can be anything. *)
Lemma bytes_rest_data_at : forall sh n (buf : list Z) q,
  Zlength buf <= n -> field_compatible (tarray tuchar n) [] q ->
  bytes_at sh buf q * memory_block sh (n - Zlength buf) (offset_val (Zlength buf) q)
  |-- EX rest : list val, !! (Zlength rest = n - Zlength buf) &&
      data_at sh (tarray tuchar n) (map Vint (map Int.repr buf) ++ rest) q.
Proof.
  intros sh n buf q L FC.
  pose proof (Zlength_nonneg buf).
  Exists (Zrepeat Vundef (n - Zlength buf)).
  rewrite (split2_data_at_Tarray_app (Zlength buf) n sh tuchar _ _ q)
    by (change (reptype tuchar) with val; rewrite ?Zlength_map, ?Zlength_Zrepeat; lia).
  rewrite arr_field_address0 by (auto; lia).
  replace (sizeof tuchar * Zlength buf) with (Zlength buf) by (simpl; lia).
  rewrite <- uchars_memory_block by lia.
  unfold bytes_at. entailer!.
  apply Zlength_Zrepeat. lia.
Qed.

(** A full buffer is as good as an empty one. *)
Lemma bytes_at_flush : forall sh (buf : list Z) q, Zlength buf = 64 ->
  bytes_at sh buf q
  |-- bytes_at sh (@nil Z) q *
      memory_block sh (64 - Zlength (@nil Z)) (offset_val (Zlength (@nil Z)) q).
Proof.
  intros sh buf q L.
  assert_PROP (isptr q) as Hq by entailer!.
  sep_apply (bytes_at_memory_block sh buf q). rewrite L.
  change (Zlength (@nil Z)) with 0. rewrite isptr_offset_val_zero by exact Hq.
  unfold bytes_at. change (Zlength (@nil Z)) with 0. cbn [map].
  rewrite data_at_zero_array_eq by (reflexivity || assumption).
  cancel.
Qed.

(** ** A pointer that is only used when something is there *)

(** [p + c], where [p] can be any value if [c] is 0: the pointer [data] of
    secp256k1_sha256_write after [c] of its bytes. *)
Definition offset_val0 (c : Z) (p : val) : val := if c =? 0 then p else offset_val c p.

Lemma offset_val0_0 : forall p, offset_val0 0 p = p.
Proof. reflexivity. Qed.

Lemma offset_val0_isptr : forall c p, isptr p -> offset_val0 c p = offset_val c p.
Proof.
  intros c p Hp. unfold offset_val0. destruct (Z.eqb_spec c 0) as [->|]; [|reflexivity].
  symmetry. apply isptr_offset_val_zero. exact Hp.
Qed.

Lemma offset_val0_pos : forall c p, c <> 0 -> offset_val0 c p = offset_val c p.
Proof.
  intros c p Hc. unfold offset_val0. destruct (Z.eqb_spec c 0); [contradiction | reflexivity].
Qed.
