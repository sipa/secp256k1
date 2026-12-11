(** secp256k1_ctz64_var_debruijn and secp256k1_ctz64_var (src/util.h) satisfy their
    specifications: the second one as fe_ge.c compiles it, with USE_FORCE_CTZ_DEBRUIJN. *)
Require Import fv521.base fv521.spec_modinv_inner.

(** The index into the table as the symbolic execution has it, for an [x] with [n] trailing
    zero bits: it is [ctz64_index n], and the entry there is [n]. *)
Abbreviation ctz64_idx x :=
  (Ptrofs.unsigned (Ptrofs.of_int64
     (Int64.shru (Int64.repr (Z.land x (- x) * 157587932685088877)) (Int64.repr 58)))).

Lemma ctz64_idx_eq : forall x n, 0 <= n -> (2^n | x) -> Z.odd (x / 2^n) = true ->
  ctz64_idx x = ctz64_index n.
Proof.
  intros x n Hn Hd Ho. rewrite (land_opp_pow2 x n Hn Hd Ho).
  pose proof (ctz64_index_range n) as Hi.
  pose proof (Z.mod_pos_bound (2^n * 157587932685088877) (2^64) ltac:(lia)) as Hm.
  rewrite <- repr64_mod. unfold Int64.shru, Ptrofs.of_int64.
  rewrite !(Int64.unsigned_repr (_ mod _)), (Int64.unsigned_repr 58) by rep_lia.
  rewrite Z.shiftr_div_pow2 by lia.
  change ((2^n * 157587932685088877) mod 2^64 / 2^58) with (ctz64_index n).
  rewrite Int64.unsigned_repr, Ptrofs.unsigned_repr by rep_lia. reflexivity.
Qed.

Lemma ctz64_idx_Znth : forall x n, 0 <= n < 64 -> (2^n | x) -> Z.odd (x / 2^n) = true ->
  Znth (ctz64_idx x) ctz64_table = n.
Proof.
  intros x n Hn Hd Ho. rewrite (ctz64_idx_eq x n) by (assumption || lia).
  pose proof (ctz64_index_range n) as Hi.
  unfold Znth. destruct (Z_lt_dec (ctz64_index n) 0); [lia|].
  apply ctz64_table_index. assumption.
Qed.

Definition Gprog : funspecs := [ctz64_var_debruijn_spec].

Lemma body_ctz64_var_debruijn :
  semax_body Vprog Gprog f_secp256k1_ctz64_var_debruijn ctz64_var_debruijn_spec.
Proof.
  start_function.
  destruct (ctz_exists x ltac:(lia)) as (n & Hn & Hd & Ho).
  assert (Hn64 : 0 <= n < 64) by (pose proof (ctz_lt_64 x n H Hn Hd); lia).
  unfold ctz64_table_at.
  assert (Hr : 0 <= ctz64_idx x < Zlength (map Int.repr ctz64_table)).
  { rewrite (ctz64_idx_eq x n) by (assumption || lia).
    change (Zlength (map Int.repr ctz64_table)) with 64. apply ctz64_index_range. }
  (* debruijn[(uint64_t)((x & -x) * 0x022FDD63CC95386DU) >> 58] *)
  forward.
  { rewrite (ctz64_idx_Znth x n) by assumption. entailer!. simpl. rep_lia. }
  rewrite (ctz64_idx_Znth x n) by assumption.
  forward.
  Exists n. entailer!.
Qed.

Lemma body_ctz64_var : semax_body Vprog Gprog f_secp256k1_ctz64_var ctz64_var_spec.
Proof.
  start_function.
  forward_call (x, gv).
  Intros n.
  forward.
  Exists n. entailer!.
Qed.
