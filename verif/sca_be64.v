(** secp256k1_read_be64 and secp256k1_write_be64 on bytes: the 64-bit integer of eight bytes,
    most significant byte first, and the eight bytes of a 64-bit integer. *)
From Stdlib Require Import ZArith List Lia Bool.
Require Import VST.zlist.sublist.
Require Import fv521.Word fv521.Fe fv521.word_lemmas fv521.conv_b66_lemmas.
Import ListNotations.
Local Open Scope Z_scope.

(** ** secp256k1_read_be64 *)

(** [(q << 8) | b] for a byte [b]. *)
Lemma lor_shl8_byte : forall q b, 0 <= q -> 0 <= b < 256 ->
  Z.lor (Z.shiftl q 8) b = q * 256 + b.
Proof.
  intros q b Hq Hb. rewrite Z.lor_comm, Z.shiftl_mul_pow2 by lia.
  rewrite (lor_add_disjoint b q 8) by lia. change (2^8) with 256. lia.
Qed.

(** [(q << (k + 8)) | (b << k)] for a byte [b]. *)
Lemma lor_shl_byte : forall q b k k', 0 <= k -> k' = k + 8 -> 0 <= q -> 0 <= b < 256 ->
  Z.lor (Z.shiftl q k') (Z.shiftl b k) = Z.shiftl (q * 256 + b) k.
Proof.
  intros q b k k' Hk -> Hq Hb.
  rewrite <- lor_shl8_byte by assumption.
  rewrite Z.shiftl_lor, Z.shiftl_shiftl by lia.
  rewrite (Z.add_comm 8 k). reflexivity.
Qed.

(** The value that secp256k1_read_be64 computes. *)
Lemma read_be64_val : forall b0 b1 b2 b3 b4 b5 b6 b7,
  0 <= b0 < 256 -> 0 <= b1 < 256 -> 0 <= b2 < 256 -> 0 <= b3 < 256 ->
  0 <= b4 < 256 -> 0 <= b5 < 256 -> 0 <= b6 < 256 -> 0 <= b7 < 256 ->
  Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor (Z.lor
    (Z.shiftl b0 56) (Z.shiftl b1 48)) (Z.shiftl b2 40)) (Z.shiftl b3 32))
    (Z.shiftl b4 24)) (Z.shiftl b5 16)) (Z.shiftl b6 8)) b7 =
  be_val [b0; b1; b2; b3; b4; b5; b6; b7].
Proof.
  intros.
  rewrite (lor_shl_byte b0 b1 48 56) by lia.
  rewrite (lor_shl_byte _ b2 40 48) by lia.
  rewrite (lor_shl_byte _ b3 32 40) by lia.
  rewrite (lor_shl_byte _ b4 24 32) by lia.
  rewrite (lor_shl_byte _ b5 16 24) by lia.
  rewrite (lor_shl_byte _ b6 8 16) by lia.
  rewrite lor_shl8_byte by lia.
  unfold be_val. cbn [fold_left]. lia.
Qed.

(** ** secp256k1_write_be64 *)

(** The eight bytes of [x], most significant first. *)
Lemma be_bytes_8 : forall x,
  be_bytes 8 x =
  [(x / 2^56) mod 256; (x / 2^48) mod 256; (x / 2^40) mod 256; (x / 2^32) mod 256;
   (x / 2^24) mod 256; (x / 2^16) mod 256; (x / 2^8) mod 256; x mod 256].
Proof.
  intro x. cbn [be_bytes app].
  rewrite !Z.div_div by lia. reflexivity.
Qed.
