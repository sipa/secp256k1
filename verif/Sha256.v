(** SHA-256, as FIPS 180-4 (Secure Hash Standard) defines it, on byte arrays.

    A byte array is a list of integers in [0, 256), and a word is an integer in [0, 2^32). The
    sections of this file are the sections of the standard that SHA-256 uses, with their
    numbers; the names are the names of the standard where it has one. Messages are whole
    bytes here: the standard hashes strings of bits, and a byte stands for its eight bits, most
    significant first.

    [sha256 m] is the digest of the byte array [m]. The other definitions that the proofs about
    the C code use are [sha256_H0] (the initial hash value), [sha256_compress H block] (the hash
    value after one more block of 64 bytes), [sha256_blocks H bs] (the same for all the blocks
    of [bs], one after the other) and [sha256_pad m] (the padded message). *)
From Stdlib Require Import ZArith List Lia String Ascii.
Require Import VST.zlist.sublist.
Require Import fv521.Fe fv521.conv_b66_lemmas.
Import ListNotations.
Local Open Scope Z_scope.

(** * Operations on words (FIPS 180-4, sections 2.2.2 and 3.2) *)

(** "Addition modulo 2^32." *)
Definition sha256_add (x y : Z) : Z := (x + y) mod 2 ^ 32.

(** "The right shift operation SHR^n(x) = x >> n." *)
Definition SHR (n x : Z) : Z := Z.shiftr x n.

(** "The rotate right (circular right shift) operation ROTR^n(x) = (x >> n) or (x << w - n)",
    with w = 32; the left shift discards the bits that leave the word. *)
Definition ROTR (n x : Z) : Z := Z.lor (Z.shiftr x n) (Z.shiftl x (32 - n) mod 2 ^ 32).

(** * Functions (section 4.1.2)

    The complement of [x] in Ch is that of the integer; the "and" with the word [z] leaves a
    word. *)

Definition Ch (x y z : Z) : Z := Z.lxor (Z.land x y) (Z.land (Z.lnot x) z).
Definition Maj (x y z : Z) : Z := Z.lxor (Z.lxor (Z.land x y) (Z.land x z)) (Z.land y z).
Definition Sigma0 (x : Z) : Z := Z.lxor (Z.lxor (ROTR 2 x) (ROTR 13 x)) (ROTR 22 x).
Definition Sigma1 (x : Z) : Z := Z.lxor (Z.lxor (ROTR 6 x) (ROTR 11 x)) (ROTR 25 x).
Definition sigma0 (x : Z) : Z := Z.lxor (Z.lxor (ROTR 7 x) (ROTR 18 x)) (SHR 3 x).
Definition sigma1 (x : Z) : Z := Z.lxor (Z.lxor (ROTR 17 x) (ROTR 19 x)) (SHR 10 x).

(** * Constants (section 4.2.2): K_0, ..., K_63 *)

Definition sha256_K : list Z :=
  [0x428a2f98; 0x71374491; 0xb5c0fbcf; 0xe9b5dba5; 0x3956c25b; 0x59f111f1; 0x923f82a4; 0xab1c5ed5;
   0xd807aa98; 0x12835b01; 0x243185be; 0x550c7dc3; 0x72be5d74; 0x80deb1fe; 0x9bdc06a7; 0xc19bf174;
   0xe49b69c1; 0xefbe4786; 0x0fc19dc6; 0x240ca1cc; 0x2de92c6f; 0x4a7484aa; 0x5cb0a9dc; 0x76f988da;
   0x983e5152; 0xa831c66d; 0xb00327c8; 0xbf597fc7; 0xc6e00bf3; 0xd5a79147; 0x06ca6351; 0x14292967;
   0x27b70a85; 0x2e1b2138; 0x4d2c6dfc; 0x53380d13; 0x650a7354; 0x766a0abb; 0x81c2c92e; 0x92722c85;
   0xa2bfe8a1; 0xa81a664b; 0xc24b8b70; 0xc76c51a3; 0xd192e819; 0xd6990624; 0xf40e3585; 0x106aa070;
   0x19a4c116; 0x1e376c08; 0x2748774c; 0x34b0bcb5; 0x391c0cb3; 0x4ed8aa4a; 0x5b9cca4f; 0x682e6ff3;
   0x748f82ee; 0x78a5636f; 0x84c87814; 0x8cc70208; 0x90befffa; 0xa4506ceb; 0xbef9a3f7; 0xc67178f2].

(** * Padding the message (section 5.1.1)

    "Append the bit 1 to the end of the message, followed by k zero bits, where k is the
    smallest, non-negative solution to the equation l + 1 + k = 448 mod 512. Then append the
    64-bit block that is equal to the number l expressed using a binary representation", for a
    message of l bits. For a message of whole bytes, the bit 1 and the first seven zero bits
    are the byte 0x80, and the other zero bits are (55 - length) mod 64 bytes. The standard
    defines SHA-256 for messages of less than 2^64 bits, that is, 2^61 bytes; for longer ones
    the length is taken modulo 2^64 here. *)
Definition sha256_pad (m : list Z) : list Z :=
  m ++ [0x80] ++ Zrepeat 0 ((55 - Zlength m) mod 64) ++ be_bytes 8 (8 * Zlength m).

(** * Parsing the message (section 5.2.1)

    "The message and its padding are parsed into N 512-bit blocks. [...] The 512 bits of the
    input block may be expressed as sixteen 32-bit words": [sha256_words 16 block] for a block
    of 64 bytes, each word from four bytes, most significant first (section 3.1). The blocks
    are taken from the padded message one after the other in [sha256_blocks_n] below. *)
Fixpoint sha256_words (n : nat) (bs : list Z) : list Z :=
  match n with
  | O => []
  | S n' => be_val (firstn 4 bs) :: sha256_words n' (skipn 4 bs)
  end.

(** * Initial hash value (section 5.3.3): H_0^(0), ..., H_7^(0) *)

Definition sha256_H0 : list Z :=
  [0x6a09e667; 0xbb67ae85; 0x3c6ef372; 0xa54ff53a; 0x510e527f; 0x9b05688c; 0x1f83d9ab; 0x5be0cd19].

(** * SHA-256 hash computation (section 6.2.2) *)

(** Step 1, "Prepare the message schedule": W_t is the word M_t of the block for t < 16, and
    sigma1(W_(t-2)) + W_(t-7) + sigma0(W_(t-15)) + W_(t-16) for 16 <= t <= 63.
    [sha256_W_next w] is W_t for the list [w] of W_0, ..., W_(t-1), and [sha256_schedule block]
    is the list of W_0, ..., W_63. *)
Definition sha256_W_next (w : list Z) : Z :=
  let t := Zlength w in
  sha256_add (sha256_add (sha256_add (sigma1 (Znth (t - 2) w)) (Znth (t - 7) w))
                         (sigma0 (Znth (t - 15) w)))
             (Znth (t - 16) w).

Fixpoint sha256_W_extend (n : nat) (w : list Z) : list Z :=
  match n with
  | O => w
  | S n' => sha256_W_extend n' (w ++ [sha256_W_next w])
  end.

Definition sha256_schedule (block : list Z) : list Z :=
  sha256_W_extend 48 (sha256_words 16 block).

(** Step 3, one round: the working variables a, ..., h after the round with the constant K_t
    and the word W_t ([kw] is the pair of them). *)
Definition sha256_round (s : list Z) (kw : Z * Z) : list Z :=
  match s with
  | [a; b; c; d; e; f; g; h] =>
      let T1 := sha256_add (sha256_add (sha256_add (sha256_add h (Sigma1 e)) (Ch e f g))
                                       (fst kw)) (snd kw) in
      let T2 := sha256_add (Sigma0 a) (Maj a b c) in
      [sha256_add T1 T2; a; b; c; sha256_add d T1; e; f; g]
  | _ => s
  end.

(** Steps 1 to 4 for one block of 64 bytes: the working variables start as the hash value [H]
    (step 2), go through the 64 rounds (step 3), and are added to [H] word by word (step 4). *)
Definition sha256_compress (H block : list Z) : list Z :=
  map (fun xy => sha256_add (fst xy) (snd xy))
      (combine H (fold_left sha256_round (combine sha256_K (sha256_schedule block)) H)).

(** The hash value after the first [n] blocks of 64 bytes of [bs], starting from [H]. *)
Fixpoint sha256_blocks_n (n : nat) (H bs : list Z) : list Z :=
  match n with
  | O => H
  | S n' => sha256_blocks_n n' (sha256_compress H (firstn 64 bs)) (skipn 64 bs)
  end.

(** The same for all blocks of [bs]. *)
Definition sha256_blocks (H bs : list Z) : list Z :=
  sha256_blocks_n (Z.to_nat (Zlength bs / 64)) H bs.

(** "The resulting 256-bit message digest of the message M is H_0^(N) || ... || H_7^(N)": the
    eight words of the hash value after all blocks of the padded message, four bytes each, most
    significant first. *)
Definition sha256 (m : list Z) : list Z :=
  flat_map (be_bytes 4) (sha256_blocks sha256_H0 (sha256_pad m)).

(** * Lengths and ranges *)

Lemma sha256_add_range : forall x y, 0 <= sha256_add x y < 2 ^ 32.
Proof. intros. unfold sha256_add. apply Z.mod_pos_bound. reflexivity. Qed.

Lemma sha256_round_length : forall s kw, Zlength (sha256_round s kw) = Zlength s.
Proof.
  intros s kw. unfold sha256_round.
  do 9 (destruct s as [|? s]; [reflexivity|]). reflexivity.
Qed.

Lemma sha256_rounds_length : forall l s, Zlength (fold_left sha256_round l s) = Zlength s.
Proof.
  induction l as [|kw l IH]; intro s; cbn [fold_left]; [reflexivity|].
  rewrite IH. apply sha256_round_length.
Qed.

(** A hash value of eight words stays one. *)
Lemma sha256_compress_length : forall H block,
  Zlength (sha256_compress H block) = Zlength H.
Proof.
  intros H block. unfold sha256_compress.
  pose proof (sha256_rounds_length (combine sha256_K (sha256_schedule block)) H) as E.
  rewrite !Zlength_correct in *. rewrite length_map, length_combine. lia.
Qed.

(** The words after a block are words, whatever the hash value before it was. *)
Lemma sha256_compress_range : forall H block,
  Forall (fun w => 0 <= w < 2 ^ 32) (sha256_compress H block).
Proof.
  intros H block. unfold sha256_compress. apply Forall_map. apply Forall_forall.
  intros xy _. apply sha256_add_range.
Qed.

Lemma sha256_blocks_n_length : forall n H bs,
  Zlength (sha256_blocks_n n H bs) = Zlength H.
Proof.
  induction n as [|n IH]; intros H bs; cbn [sha256_blocks_n]; [reflexivity|].
  rewrite IH. apply sha256_compress_length.
Qed.

Lemma sha256_blocks_length : forall H bs, Zlength (sha256_blocks H bs) = Zlength H.
Proof. intros. apply sha256_blocks_n_length. Qed.

Lemma sha256_blocks_n_range : forall n H bs,
  Forall (fun w => 0 <= w < 2 ^ 32) H ->
  Forall (fun w => 0 <= w < 2 ^ 32) (sha256_blocks_n n H bs).
Proof.
  induction n as [|n IH]; intros H bs HH; cbn [sha256_blocks_n]; [exact HH|].
  apply IH. apply sha256_compress_range.
Qed.

Lemma sha256_blocks_range : forall H bs,
  Forall (fun w => 0 <= w < 2 ^ 32) H ->
  Forall (fun w => 0 <= w < 2 ^ 32) (sha256_blocks H bs).
Proof. intros. apply sha256_blocks_n_range. assumption. Qed.

Lemma sha256_H0_length : Zlength sha256_H0 = 8.
Proof. reflexivity. Qed.

Lemma sha256_H0_range : Forall (fun w => 0 <= w < 2 ^ 32) sha256_H0.
Proof. unfold sha256_H0. repeat (apply Forall_cons; [lia|]). apply Forall_nil. Qed.

(** The digest has 32 bytes. *)
Lemma sha256_length : forall m, Zlength (sha256 m) = 32.
Proof.
  intro m. unfold sha256.
  pose proof (sha256_blocks_length sha256_H0 (sha256_pad m)) as L.
  rewrite sha256_H0_length in L.
  remember (sha256_blocks sha256_H0 (sha256_pad m)) as h eqn:Eh. clear Eh.
  do 8 (destruct h as [|? h];
        [exfalso; revert L; clear; intro L; autorewrite with sublist in L; lia|]).
  destruct h; [|exfalso; revert L; clear; intro L; autorewrite with sublist in L;
                pose proof (Zlength_nonneg h); lia].
  cbn [flat_map]. rewrite !Zlength_app, !Zlength_be_bytes. reflexivity.
Qed.

Lemma sha256_bytes : forall m, Forall (fun b => 0 <= b < 256) (sha256 m).
Proof.
  intro m. unfold sha256.
  induction (sha256_blocks sha256_H0 (sha256_pad m)) as [|w l IH]; cbn [flat_map].
  - apply Forall_nil.
  - apply Forall_app. split; [apply be_bytes_range | exact IH].
Qed.

(** * Test vectors

    The messages and digests of the examples of the standard ("SHA-256 Example (One-Block
    Message)", "(Two-Block Message)") and of NIST's test vectors: the empty message, "abc", a
    message of 56 bytes (448 bits) and one of 112 bytes (896 bits), which both are two blocks
    after padding; and TEST4 of RFC 6234, 640 bytes, which is eleven blocks. The digests are
    written as the integer whose 32 bytes, most significant first, they are. *)

(** The bytes of a string of ASCII characters. *)
Definition sha256_ascii (s : string) : list Z :=
  map (fun c => Z.of_nat (nat_of_ascii c)) (list_ascii_of_string s).

Lemma sha256_test_empty :
  be_val (sha256 []) = 0xe3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855.
Proof. vm_compute. reflexivity. Qed.

Lemma sha256_test_abc :
  be_val (sha256 (sha256_ascii "abc")) =
  0xba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad.
Proof. vm_compute. reflexivity. Qed.

Lemma sha256_test_448 :
  be_val (sha256 (sha256_ascii "abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq")) =
  0x248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1.
Proof. vm_compute. reflexivity. Qed.

Lemma sha256_test_896 :
  be_val (sha256
    (sha256_ascii "abcdefghbcdefghicdefghijdefghijkefghijklfghijklmghijklmnhijklmno" ++
     sha256_ascii "ijklmnopjklmnopqklmnopqrlmnopqrsmnopqrstnopqrstu")) =
  0xcf5b16a778af8380036ce59e7b0492370b249b11e8f07a51afac45037afee9d1.
Proof. vm_compute. reflexivity. Qed.

Lemma sha256_test_640 :
  be_val (sha256 (List.concat (repeat (sha256_ascii "01234567") 80))) =
  0x594847328451bdfa85056225462cc1d867d877fb388df0ce35f25ab5562bfbb5.
Proof. vm_compute. reflexivity. Qed.

(** The same four digests as byte arrays. *)
Lemma sha256_test_empty_bytes :
  sha256 [] =
  [0xe3; 0xb0; 0xc4; 0x42; 0x98; 0xfc; 0x1c; 0x14; 0x9a; 0xfb; 0xf4; 0xc8; 0x99; 0x6f; 0xb9; 0x24;
   0x27; 0xae; 0x41; 0xe4; 0x64; 0x9b; 0x93; 0x4c; 0xa4; 0x95; 0x99; 0x1b; 0x78; 0x52; 0xb8; 0x55].
Proof. vm_compute. reflexivity. Qed.

Lemma sha256_test_abc_bytes :
  sha256 [0x61; 0x62; 0x63] =
  [0xba; 0x78; 0x16; 0xbf; 0x8f; 0x01; 0xcf; 0xea; 0x41; 0x41; 0x40; 0xde; 0x5d; 0xae; 0x22; 0x23;
   0xb0; 0x03; 0x61; 0xa3; 0x96; 0x17; 0x7a; 0x9c; 0xb4; 0x10; 0xff; 0x61; 0xf2; 0x00; 0x15; 0xad].
Proof. vm_compute. reflexivity. Qed.
