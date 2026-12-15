(** The bytes that a secp256k1_sha256 object keeps in its buffer: the ones that were written
    after the last complete block of 64 bytes. *)
From Stdlib Require Import ZArith List Lia.
Require Import VST.zlist.sublist.
Import ListNotations.
Local Open Scope Z_scope.

(** The bytes of [data] after its last complete block of 64 bytes. *)
Definition sha256_buffered (data : list Z) : list Z :=
  sublist (Zlength data - Zlength data mod 64) (Zlength data) data.

Lemma sha256_buffered_length : forall data,
  Zlength (sha256_buffered data) = Zlength data mod 64.
Proof.
  intro data. unfold sha256_buffered.
  pose proof (Zlength_nonneg data). pose proof (Z.mod_pos_bound (Zlength data) 64 ltac:(lia)).
  pose proof (Z.mod_le (Zlength data) 64 ltac:(lia) ltac:(lia)).
  rewrite Zlength_sublist by lia. lia.
Qed.

(** The complete blocks of [data]. *)
Definition sha256_whole (data : list Z) : list Z :=
  sublist 0 (Zlength data - Zlength data mod 64) data.

Lemma sha256_whole_length : forall data,
  Zlength (sha256_whole data) = Zlength data - Zlength data mod 64.
Proof.
  intro data. unfold sha256_whole.
  pose proof (Zlength_nonneg data). pose proof (Z.mod_pos_bound (Zlength data) 64 ltac:(lia)).
  pose proof (Z.mod_le (Zlength data) 64 ltac:(lia) ltac:(lia)).
  rewrite Zlength_sublist by lia. lia.
Qed.

Lemma sha256_whole_buffered : forall data, sha256_whole data ++ sha256_buffered data = data.
Proof.
  intro data. unfold sha256_whole, sha256_buffered.
  pose proof (Zlength_nonneg data). pose proof (Z.mod_pos_bound (Zlength data) 64 ltac:(lia)).
  pose proof (Z.mod_le (Zlength data) 64 ltac:(lia) ltac:(lia)).
  rewrite sublist_rejoin by lia. apply sublist_same; reflexivity.
Qed.
