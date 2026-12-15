(** Memory and specifications for secp521r1_sha256_copy, secp521r1_xsha256_finalize and
    secp521r1_nonce_derive: the buffer of a secp256k1_sha256 object that is filled in part,
    the 66 bytes of an output in the three parts that are written one after the other, and
    what [xsha256_out] of spec_schnorr.v is. *)
Require Import fv521.base fv521.spec_fe fv521.spec_hash fv521.mem_bytes fv521.sha_mem.
Require Import fv521.spec_schnorr.
Require fv521.Sha256.
Require Import fv521.sn_lemmas.

(** * The buffer of a secp256k1_sha256 object *)

(** An object without values: eight words, 64 bytes and a counter that hold nothing. *)
Lemma sha256_blank : forall sh p,
  data_at_ sh t_sha256 p =
  data_at sh t_sha256 (Zrepeat Vundef 8, (Zrepeat Vundef 64, Vundef)) p.
Proof. intros. reflexivity. Qed.

(** A buffer without values is memory for [m] bytes, and memory for the other bytes. *)
Lemma buf_blank_split : forall sh m q, 0 <= m <= 64 ->
  data_at sh (tarray tuchar 64) (Zrepeat Vundef 64) q
  |-- memory_block sh m q * memory_block sh (64 - m) (offset_val m q).
Proof.
  intros sh m q Hm.
  sep_apply (data_at_data_at_ sh (tarray tuchar 64) (Zrepeat Vundef 64) q).
  rewrite uchars_memory_block by lia.
  replace 64 with (m + (64 - m)) at 1 by lia.
  rewrite memory_block_split_at by lia. apply derives_refl.
Qed.

(** The [m] bytes [buf] and the memory after them are a buffer that starts with [buf]. *)
Lemma buf_bytes_rest : forall sh (buf : list Z) m q,
  Zlength buf = m -> m <= 64 -> field_compatible (tarray tuchar 64) [] q ->
  bytes_at sh buf q * memory_block sh (64 - m) (offset_val m q)
  |-- EX rest : list val, !! (Zlength rest = 64 - m) &&
      data_at sh (tarray tuchar 64) (map Vint (map Int.repr buf) ++ rest) q.
Proof. intros sh buf m q <- L FC. apply bytes_rest_data_at; assumption. Qed.

(** * An output of 66 bytes *)

(** Memory for 66 bytes is memory for 32 bytes, for 32 more and for 2 more. *)
Lemma uchars66_split : forall sh p,
  data_at_ sh (tarray tuchar 66) p
  |-- data_at_ sh (tarray tuchar 32) p * data_at_ sh (tarray tuchar 32) (offset_val 32 p) *
      memory_block sh 2 (offset_val 64 p).
Proof.
  intros sh p. rewrite (uchars_split_at_ sh 66 32 p) by lia. change (66 - 32) with 34.
  rewrite (uchars_split_at_ sh 34 32 (offset_val 32 p)) by lia.
  rewrite offset_offset_val. change (34 - 32) with 2. change (32 + 32) with 64.
  rewrite (uchars_memory_block sh 2) by lia. cancel.
Qed.

(** [xsha256_out data] is the two digests for the counters 0 and 1 and the first two bytes of
    the digest for the counter 2. *)
Lemma xsha256_out_eq : forall data,
  xsha256_out data =
  Sha256.sha256 (data ++ [0; 0; 0; 0]) ++ Sha256.sha256 (data ++ [0; 0; 0; 1]) ++
  sublist 0 2 (Sha256.sha256 (data ++ [0; 0; 0; 2])).
Proof.
  intro data. cbv beta delta [xsha256_out]. apply sublist66_digests; apply Sha256.sha256_length.
Qed.

(** It is 66 bytes, whatever [data] is. *)
Lemma xsha256_out_length : forall data, Zlength (xsha256_out data) = 66.
Proof.
  intro data. cbv beta delta [xsha256_out]. apply digests66_length; apply Sha256.sha256_length.
Qed.

Lemma xsha256_out_bytes : forall data, is_bytes (xsha256_out data).
Proof.
  intro data. cbv beta delta [xsha256_out is_bytes].
  apply digests66_bytes; apply Sha256.sha256_bytes.
Qed.
