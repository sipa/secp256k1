(** Properties of the functions of Sha256.v that the proofs of secp256k1_sha256_transform,
    secp256k1_sha256_write and secp256k1_sha256_finalize use: the hash value after blocks that
    are given in parts, the bytes in the buffer, and the padding. *)
From Stdlib Require Import ZArith List Lia.
Require Import VST.zlist.sublist.
Require Import fv521.Fe fv521.conv_b66_lemmas fv521.Sha256 fv521.sha_buffer.
Import ListNotations.
Local Open Scope Z_scope.

(** ** The hash value after blocks *)

(** [n] blocks do not depend on what follows them. *)
Lemma sha256_blocks_n_app_r : forall n H a b, 64 * Z.of_nat n <= Zlength a ->
  sha256_blocks_n n H (a ++ b) = sha256_blocks_n n H a.
Proof.
  induction n as [|n IH]; intros H a b L; cbn [sha256_blocks_n]; [reflexivity|].
  rewrite Zlength_correct in L.
  rewrite List.firstn_app, List.skipn_app.
  replace (64 - length a)%nat with 0%nat by lia.
  change (firstn 0 b) with (@nil Z). change (skipn 0 b) with b. rewrite app_nil_r.
  apply IH. rewrite Zlength_correct, length_skipn. lia.
Qed.

Lemma sha256_blocks_n_add : forall n m H a,
  sha256_blocks_n (n + m) H a =
  sha256_blocks_n m (sha256_blocks_n n H a) (skipn (64 * n) a).
Proof.
  induction n as [|n IH]; intros m H a; [reflexivity|].
  change (sha256_blocks_n (S n + m) H a) with
    (sha256_blocks_n (n + m) (sha256_compress H (firstn 64 a)) (skipn 64 a)).
  change (sha256_blocks_n (S n) H a) with
    (sha256_blocks_n n (sha256_compress H (firstn 64 a)) (skipn 64 a)).
  rewrite IH, skipn_skipn.
  f_equal. f_equal. lia.
Qed.

(** Nothing happens without a complete block. *)
Lemma sha256_blocks_short : forall H b, Zlength b < 64 -> sha256_blocks H b = H.
Proof.
  intros H b L. unfold sha256_blocks.
  rewrite Z.div_small by (pose proof (Zlength_nonneg b); lia). reflexivity.
Qed.

Lemma sha256_blocks_nil : forall H, sha256_blocks H [] = H.
Proof. reflexivity. Qed.

Lemma sha256_blocks_one : forall H b, Zlength b = 64 ->
  sha256_blocks H b = sha256_compress H b.
Proof.
  intros H b L. unfold sha256_blocks. rewrite L. change (Z.to_nat (64 / 64)) with 1%nat.
  cbn [sha256_blocks_n]. rewrite firstn_all2 by (rewrite Zlength_correct in L; lia).
  reflexivity.
Qed.

(** Complete blocks, and then more bytes. *)
Lemma sha256_blocks_app : forall H a b, Zlength a mod 64 = 0 ->
  sha256_blocks H (a ++ b) = sha256_blocks (sha256_blocks H a) b.
Proof.
  intros H a b M. unfold sha256_blocks.
  pose proof (Zlength_nonneg a) as La. pose proof (Zlength_nonneg b) as Lb.
  assert (Ea : Zlength a = 64 * (Zlength a / 64))
    by (pose proof (Z.div_mod (Zlength a) 64 ltac:(lia)); lia).
  assert (Ka : 0 <= Zlength a / 64) by (apply Z.div_pos; lia).
  assert (Kb : 0 <= Zlength b / 64) by (apply Z.div_pos; lia).
  rewrite Zlength_app.
  set (k := Zlength a / 64) in *.
  replace ((Zlength a + Zlength b) / 64) with (k + Zlength b / 64)
    by (rewrite Ea, (Z.mul_comm 64), Z.div_add_l by lia; reflexivity).
  rewrite Z2Nat.inj_add by assumption.
  rewrite sha256_blocks_n_add.
  rewrite sha256_blocks_n_app_r by (rewrite Z2Nat.id by assumption; lia).
  f_equal.
  rewrite List.skipn_app.
  replace (64 * Z.to_nat k)%nat with (length a) by (rewrite Zlength_correct in Ea; lia).
  rewrite skipn_all, Nat.sub_diag. reflexivity.
Qed.

(** One more block. *)
Lemma sha256_blocks_step : forall H bs i, 0 <= i -> 64 * i + 64 <= Zlength bs ->
  sha256_blocks H (sublist 0 (64 * i + 64) bs) =
  sha256_compress (sha256_blocks H (sublist 0 (64 * i) bs))
    (sublist (64 * i) (64 * i + 64) bs).
Proof.
  intros H bs i Hi L.
  rewrite <- (sublist_rejoin 0 (64 * i) (64 * i + 64)) by lia.
  rewrite sha256_blocks_app
    by (rewrite Zlength_sublist by lia; rewrite Z.sub_0_r, Z.mul_comm; apply Z_mod_mult).
  apply sha256_blocks_one. rewrite Zlength_sublist by lia. lia.
Qed.

(** The bytes after the last complete block do not matter. *)
Lemma sha256_blocks_whole : forall H a, sha256_blocks H a = sha256_blocks H (sha256_whole a).
Proof.
  intros H a.
  pose proof (Z.mod_pos_bound (Zlength a) 64 ltac:(lia)).
  rewrite <- (sha256_whole_buffered a) at 1.
  rewrite sha256_blocks_app.
  - apply sha256_blocks_short. rewrite sha256_buffered_length. lia.
  - rewrite sha256_whole_length.
    rewrite Zminus_mod, Z.mod_mod, Z.sub_diag by lia. reflexivity.
Qed.

(** The hash value after more bytes [b], from the one after [a] and the bytes in the buffer. *)
Lemma sha256_blocks_app_buffered : forall H a b,
  sha256_blocks H (a ++ b) = sha256_blocks (sha256_blocks H a) (sha256_buffered a ++ b).
Proof.
  intros H a b.
  rewrite <- (sha256_whole_buffered a) at 1. rewrite <- app_assoc.
  rewrite sha256_blocks_app.
  - rewrite <- sha256_blocks_whole. reflexivity.
  - rewrite sha256_whole_length.
    rewrite Zminus_mod, Z.mod_mod, Z.sub_diag by lia. reflexivity.
Qed.

(** As long as the buffer does not become full, the hash value stays. *)
Lemma sha256_blocks_app_small : forall H a b, Zlength a mod 64 + Zlength b < 64 ->
  sha256_blocks H (a ++ b) = sha256_blocks H a.
Proof.
  intros H a b L. rewrite sha256_blocks_app_buffered.
  apply sha256_blocks_short. rewrite Zlength_app, sha256_buffered_length. exact L.
Qed.

(** ** The bytes in the buffer *)

Lemma sha256_buffered_small : forall a, Zlength a < 64 -> sha256_buffered a = a.
Proof.
  intros a L. unfold sha256_buffered. pose proof (Zlength_nonneg a).
  rewrite Z.mod_small by lia. rewrite Z.sub_diag. apply sublist_same; reflexivity.
Qed.

Lemma sha256_buffered_whole : forall a, Zlength a mod 64 = 0 -> sha256_buffered a = [].
Proof.
  intros a M. unfold sha256_buffered. rewrite M, Z.sub_0_r. apply sublist_nil.
Qed.

(** After complete blocks the buffer holds what the bytes after them leave. *)
Lemma sha256_buffered_app : forall a b, Zlength a mod 64 = 0 ->
  sha256_buffered (a ++ b) = sha256_buffered b.
Proof.
  intros a b M. unfold sha256_buffered.
  pose proof (Zlength_nonneg a) as La. pose proof (Zlength_nonneg b) as Lb.
  pose proof (Z.mod_pos_bound (Zlength b) 64 ltac:(lia)).
  pose proof (Z.mod_le (Zlength b) 64 ltac:(lia) ltac:(lia)).
  rewrite Zlength_app.
  replace ((Zlength a + Zlength b) mod 64) with (Zlength b mod 64)
    by (rewrite Zplus_mod, M, Z.add_0_l, Z.mod_mod by lia; reflexivity).
  rewrite sublist_app2 by lia. f_equal; lia.
Qed.

(** More bytes that do not fill the buffer are added to it. *)
Lemma sha256_buffered_app_small : forall a b, Zlength a mod 64 + Zlength b < 64 ->
  sha256_buffered (a ++ b) = sha256_buffered a ++ b.
Proof.
  intros a b L.
  pose proof (Zlength_nonneg b) as Lb.
  pose proof (Z.mod_pos_bound (Zlength a) 64 ltac:(lia)).
  rewrite <- (sha256_whole_buffered a) at 1. rewrite <- app_assoc.
  rewrite sha256_buffered_app
    by (rewrite sha256_whole_length, Zminus_mod, Z.mod_mod, Z.sub_diag by lia; reflexivity).
  apply sha256_buffered_small. rewrite Zlength_app, sha256_buffered_length. exact L.
Qed.

Lemma sha256_buffered_bytes : forall a,
  Forall (fun b => 0 <= b < 256) a -> Forall (fun b => 0 <= b < 256) (sha256_buffered a).
Proof. intros a Ha. unfold sha256_buffered. apply Forall_sublist. exact Ha. Qed.

(** ** Bytes of an integer, most significant first *)

(** The bytes of [x] are the upper and the lower ones. *)
Lemma be_bytes_app : forall m n x,
  be_bytes (n + m) x = be_bytes n (x / 256 ^ Z.of_nat m) ++ be_bytes m x.
Proof.
  induction m as [|m IH]; intros n x.
  - rewrite Nat.add_0_r. cbn [be_bytes]. rewrite app_nil_r.
    change (256 ^ Z.of_nat 0) with 1. rewrite Z.div_1_r. reflexivity.
  - rewrite Nat.add_succ_r. cbn [be_bytes]. rewrite IH, app_assoc.
    rewrite Z.div_div by lia. rewrite Nat2Z.inj_succ, Z.pow_succ_r by lia. reflexivity.
Qed.

(** [n] bytes only depend on the integer modulo 256^n. *)
Lemma be_bytes_mod : forall n x, be_bytes n (x mod 256 ^ Z.of_nat n) = be_bytes n x.
Proof.
  induction n as [|n IH]; intro x; [reflexivity|].
  cbn [be_bytes]. rewrite Nat2Z.inj_succ, Z.pow_succ_r by lia.
  assert (P : 0 < 256 ^ Z.of_nat n) by (apply Z.pow_pos_nonneg; lia).
  rewrite Z.rem_mul_r by lia.
  f_equal.
  - rewrite (Z.mul_comm 256), Z.div_add by lia.
    rewrite (Z.div_small (x mod 256) 256) by (apply Z.mod_pos_bound; lia).
    rewrite Z.add_0_l. apply IH.
  - rewrite (Z.mul_comm 256), Z_mod_plus_full, Z.mod_mod by lia. reflexivity.
Qed.

(** The eight bytes of the number of bits of [len] < 2^61 bytes, as the two halves that
    secp256k1_sha256_finalize writes. *)
Lemma be_bytes_bits : forall len, 0 <= len ->
  be_bytes 4 (len / 2 ^ 29) ++ be_bytes 4 ((8 * len) mod 2 ^ 32) = be_bytes 8 (8 * len).
Proof.
  intros len H. change 8%nat with (4 + 4)%nat. rewrite be_bytes_app.
  change (2 ^ 32) with (256 ^ Z.of_nat 4).
  rewrite (be_bytes_mod 4 (8 * len)). f_equal. f_equal.
  change (256 ^ Z.of_nat 4) with (8 * 2 ^ 29). rewrite Z.div_mul_cancel_l by lia. reflexivity.
Qed.

(** ** The digest *)

(** The bytes of the first [i + 1] words are those of the first [i] and those of word [i]. *)
Lemma flat_map_sublist_next : forall (f : Z -> list Z) (l : list Z) i,
  0 <= i < Zlength l ->
  flat_map f (sublist 0 (i + 1) l) = flat_map f (sublist 0 i l) ++ f (Znth i l).
Proof.
  intros f l i Hi. rewrite (sublist_split 0 i (i + 1)) by lia.
  rewrite flat_map_app, sublist_len_1 by lia. cbn [flat_map]. rewrite app_nil_r. reflexivity.
Qed.

Lemma Zlength_flat_map_be_bytes_4 : forall l, Zlength (flat_map (be_bytes 4) l) = 4 * Zlength l.
Proof.
  induction l as [|x l IH]; [reflexivity|].
  cbn [flat_map]. rewrite Zlength_app, Zlength_be_bytes, IH, Zlength_cons. lia.
Qed.

(** ** The words that secp256k1_sha256_finalize sets to zero

    After [i] rounds of its loop the first [i] of the [n] words [S] are zero. *)

Lemma Znth_zeroed : forall (S : list Z) n i, Zlength S = n -> 0 <= i < n ->
  Znth i (Zrepeat 0 i ++ sublist i n S) = Znth i S.
Proof.
  intros S n i L Hi.
  rewrite app_Znth2 by (rewrite Zlength_Zrepeat by lia; lia).
  rewrite Zlength_Zrepeat, Z.sub_diag by lia.
  rewrite Znth_sublist by lia. reflexivity.
Qed.

Lemma upd_zeroed : forall (S : list Z) n i, Zlength S = n -> 0 <= i < n ->
  upd_Znth i (Zrepeat 0 i ++ sublist i n S) 0 = Zrepeat 0 (i + 1) ++ sublist (i + 1) n S.
Proof.
  intros S n i L Hi.
  rewrite upd_Znth_app2 by (rewrite Zlength_Zrepeat, Zlength_sublist by lia; lia).
  rewrite Zlength_Zrepeat, Z.sub_diag by lia.
  rewrite (sublist_next i n S) by lia.
  rewrite upd_Znth0.
  rewrite <- (Zrepeat_app i 1 0) by lia. rewrite <- app_assoc. reflexivity.
Qed.
