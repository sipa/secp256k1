(** The byte counter of a secp256k1_sha256 object on CompCert's 64-bit machine integers, and
    the lengths that secp256k1_sha256_write and secp256k1_sha256_finalize compute from it. *)
From Stdlib Require Import ZArith List Lia Znumtheory Bool.
Require Import compcert.lib.Coqlib compcert.lib.Integers.
Require Import VST.zlist.sublist.
Require Import fv521.Fe fv521.conv_b66_lemmas fv521.Sha256.
Import ListNotations.
Local Open Scope Z_scope.

(** [bytes & 0x3F]: the number of bytes in the buffer. *)
Lemma int64_and_63 : forall a,
  Int64.and (Int64.repr a) (Int64.repr 63) = Int64.repr (a mod 64).
Proof.
  intro a. unfold Int64.and. f_equal.
  rewrite Int64.unsigned_repr_eq. change (Int64.unsigned (Int64.repr 63)) with (Z.ones 6).
  rewrite Z.land_ones by lia. change (2 ^ 6) with 64.
  symmetry. apply Zmod_div_mod; try reflexivity.
  exists (Int64.modulus / 64). reflexivity.
Qed.

(** [len >= chunk_len] on 64-bit integers. *)
Lemma int64_ltu_repr : forall a b,
  0 <= a <= Int64.max_unsigned -> 0 <= b <= Int64.max_unsigned ->
  Int64.ltu (Int64.repr a) (Int64.repr b) = (a <? b).
Proof.
  intros a b Ha Hb. unfold Int64.ltu. rewrite !Int64.unsigned_repr by assumption.
  destruct (zlt a b); destruct (Z.ltb_spec a b); try lia; reflexivity.
Qed.

(** A test [if (x)] that fails, for a 64-bit [x]. *)
Lemma int64_repr_zero : forall a,
  0 <= a <= Int64.max_unsigned -> Int64.repr a = Int64.zero -> a = 0.
Proof.
  intros a Ha H. apply (f_equal Int64.unsigned) in H.
  rewrite Int64.unsigned_repr in H by assumption. exact H.
Qed.

(** The test [bufsize && len >= chunk_len] of secp256k1_sha256_write. *)
Lemma write_chunk_true : forall m l,
  (negb (m =? 0) && (64 - m <=? l))%bool = true -> m <> 0 /\ 64 - m <= l.
Proof.
  intros m l H. apply andb_prop in H. destruct H as [H1 H2].
  destruct (Z.eqb_spec m 0); [discriminate|]. apply Z.leb_le in H2. split; assumption.
Qed.

Lemma write_chunk_false : forall m l,
  (negb (m =? 0) && (64 - m <=? l))%bool = false -> m = 0 \/ l < 64 - m.
Proof.
  intros m l H. destruct (Z.eqb_spec m 0); [left; assumption|].
  right. cbn [negb andb] in H. apply Z.leb_gt in H. exact H.
Qed.

(** After [chunk_len = 64 - bufsize] more bytes the buffer is full. *)
Lemma mod64_fill : forall a, (a + (64 - a mod 64)) mod 64 = 0.
Proof.
  intro a. rewrite (Z.div_mod a 64) at 1 by lia.
  replace (64 * (a / 64) + a mod 64 + (64 - a mod 64)) with ((a / 64 + 1) * 64) by lia.
  apply Z_mod_mult.
Qed.

(** [len / 64] on 64-bit integers. *)
Lemma int64_divu_repr : forall a b,
  0 <= a <= Int64.max_unsigned -> 0 <= b <= Int64.max_unsigned ->
  Int64.divu (Int64.repr a) (Int64.repr b) = Int64.repr (a / b).
Proof.
  intros a b Ha Hb. unfold Int64.divu. rewrite !Int64.unsigned_repr by assumption. reflexivity.
Qed.

(** [x % 64] on 64-bit integers. *)
Lemma int64_modu_repr : forall a b,
  0 <= a <= Int64.max_unsigned -> 0 <= b <= Int64.max_unsigned ->
  Int64.modu (Int64.repr a) (Int64.repr b) = Int64.repr (a mod b).
Proof.
  intros a b Ha Hb. unfold Int64.modu. rewrite !Int64.unsigned_repr by assumption. reflexivity.
Qed.

(** ** The lengths of secp256k1_sha256_finalize *)

(** [bytes >> 29] as the uint32_t that secp256k1_write_be32 gets: the upper half of the number
    of bits. *)
Lemma finalize_hi : forall len, 0 <= len <= Int64.max_unsigned ->
  Int64.loword (Int64.shru (Int64.repr len) (Int64.repr 29)) = Int.repr (len / 2 ^ 29).
Proof.
  intros len H. rewrite Int64.shru_div_two_p.
  rewrite (Int64.unsigned_repr len) by assumption.
  change (two_p (Int64.unsigned (Int64.repr 29))) with (2 ^ 29).
  unfold Int64.loword. rewrite Int64.unsigned_repr; [reflexivity|].
  split; [apply Z.div_pos; lia|].
  apply Z.le_trans with len; [|lia]. apply Z.div_le_upper_bound; lia.
Qed.

(** [bytes << 3] as a uint32_t: the lower half of the number of bits. *)
Lemma finalize_lo : forall len, 0 <= len <= Int64.max_unsigned ->
  Int64.loword (Int64.shl (Int64.repr len) (Int64.repr 3)) = Int.repr ((8 * len) mod 2 ^ 32).
Proof.
  intros len H. rewrite Int64.shl_mul_two_p.
  change (two_p (Int64.unsigned (Int64.repr 3))) with 8.
  unfold Int64.loword, Int64.mul.
  rewrite (Int64.unsigned_repr len) by assumption.
  change (Int64.unsigned (Int64.repr 8)) with 8.
  rewrite Int64.unsigned_repr_eq.
  apply Int.eqm_samerepr.
  apply Zbits.eqmod_trans with (len * 8).
  - apply Zbits.eqmod_divides with Int64.modulus.
    + apply Zbits.eqmod_sym, Zbits.eqmod_mod. reflexivity.
    + exists (2 ^ 32). reflexivity.
  - rewrite (Z.mul_comm len 8). apply Zbits.eqmod_mod. reflexivity.
Qed.

(** The number of bytes of padding before the length: one byte 0x80 and then zero bytes up to
    eight bytes before the end of a block. *)
Definition sha256_padlen (len : Z) : Z := 1 + (119 - len mod 64) mod 64.

Lemma sha256_padlen_range : forall len, 1 <= sha256_padlen len <= 64.
Proof.
  intro len. unfold sha256_padlen.
  pose proof (Z.mod_pos_bound (119 - len mod 64) 64 ltac:(lia)). lia.
Qed.

(** [1 + ((119 - (bytes % 64)) % 64)] on 64-bit integers. *)
Lemma finalize_padlen : forall len, 0 <= len <= Int64.max_unsigned ->
  Int64.add (Int64.repr 1)
    (Int64.modu (Int64.sub (Int64.repr 119) (Int64.modu (Int64.repr len) (Int64.repr 64)))
       (Int64.repr 64)) =
  Int64.repr (sha256_padlen len).
Proof.
  intros len H. pose proof (Z.mod_pos_bound len 64 ltac:(lia)) as Hm.
  assert (M : Int64.max_unsigned = 18446744073709551615) by reflexivity.
  rewrite int64_modu_repr by lia.
  rewrite Int64.sub_signed.
  rewrite !Int64.signed_repr by (unfold Int64.min_signed, Int64.max_signed; cbn; lia).
  rewrite int64_modu_repr by lia.
  rewrite Int64.add_unsigned. rewrite !Int64.unsigned_repr.
  - reflexivity.
  - pose proof (Z.mod_pos_bound (119 - len mod 64) 64 ltac:(lia)). lia.
  - lia.
Qed.

(** The padding that secp256k1_sha256_finalize writes, a part of its array [pad] and the eight
    bytes of the number of bits, is the padding of FIPS 180-4. *)
Lemma sha256_pad_eq : forall m,
  sha256_pad m =
  (m ++ sublist 0 (sha256_padlen (Zlength m)) (128 :: Zrepeat 0 63)) ++
  be_bytes 8 (8 * Zlength m).
Proof.
  intro m. unfold sha256_pad, sha256_padlen.
  pose proof (Z.mod_pos_bound (119 - Zlength m mod 64) 64 ltac:(lia)) as Hk.
  rewrite <- app_assoc. f_equal.
  rewrite sublist_0_cons by lia.
  replace (1 + (119 - Zlength m mod 64) mod 64 - 1) with ((119 - Zlength m mod 64) mod 64) by lia.
  rewrite sublist_Zrepeat by lia. rewrite Z.sub_0_r.
  replace ((119 - Zlength m mod 64) mod 64) with ((55 - Zlength m) mod 64).
  - reflexivity.
  - rewrite (Zminus_mod 119), Z.mod_mod by lia. rewrite (Zminus_mod 55). reflexivity.
Qed.
