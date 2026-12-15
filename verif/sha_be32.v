(** secp256k1_read_be32 and secp256k1_write_be32 on bytes: the 32-bit integer of four bytes,
    most significant byte first, and the four bytes of a 32-bit integer, on CompCert's machine
    integers. *)
From Stdlib Require Import ZArith List Lia.
Require Import compcert.lib.Integers.
Require Import VST.zlist.sublist.
Require Import fv521.Fe fv521.word_lemmas fv521.conv_b66_lemmas fv521.sca_be64.
Require Import fv521.Sha256 fv521.sha_word.
Import ListNotations.
Local Open Scope Z_scope.

(** The value that secp256k1_read_be32 computes. *)
Lemma read_be32_val : forall b0 b1 b2 b3,
  0 <= b0 < 256 -> 0 <= b1 < 256 -> 0 <= b2 < 256 -> 0 <= b3 < 256 ->
  Int.or
    (Int.or
       (Int.or (Int.shl (Int.repr b0) (Int.repr 24)) (Int.shl (Int.repr b1) (Int.repr 16)))
       (Int.shl (Int.repr b2) (Int.repr 8)))
    (Int.repr b3) =
  Int.repr (be_val [b0; b1; b2; b3]).
Proof.
  intros. rewrite !int_shl by lia. rewrite !int_or. f_equal.
  rewrite (lor_shl_byte b0 b1 16 24) by lia.
  rewrite (lor_shl_byte _ b2 8 16) by lia.
  rewrite lor_shl8_byte by lia.
  unfold be_val. cbn [fold_left]. lia.
Qed.

(** The four bytes of [x], most significant first. *)
Lemma be_bytes_4 : forall x,
  be_bytes 4 x = [(x / 2^24) mod 256; (x / 2^16) mod 256; (x / 2^8) mod 256; x mod 256].
Proof.
  intro x. cbn [be_bytes app].
  rewrite !Z.div_div by lia. reflexivity.
Qed.

(** The byte that [p[j] = x] stores. *)
Lemma write_be32_byte0 : forall x, Int.zero_ext 8 (Int.repr x) = Int.repr (x mod 256).
Proof.
  intro x. rewrite Int.zero_ext_and by lia. change (two_p 8 - 1) with 255.
  rewrite int_and, land_255_r. reflexivity.
Qed.

(** The byte that [p[j] = x >> k] stores. *)
Lemma write_be32_byte : forall x k, 0 <= x < 2 ^ 32 -> 0 <= k < 32 ->
  Int.zero_ext 8 (Int.shru (Int.repr x) (Int.repr k)) = Int.repr ((x / 2^k) mod 256).
Proof.
  intros x k Hx Hk. rewrite int_shru by assumption. rewrite write_be32_byte0.
  rewrite Z.shiftr_div_pow2 by lia. reflexivity.
Qed.
