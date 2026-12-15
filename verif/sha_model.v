(** The compression of one block as secp256k1_sha256_transform_impl computes it, and that this is
    [sha256_compress] of Sha256.v.

    The C function has the 64 rounds written out. It reads the sixteen words of the block in
    the first sixteen rounds, and then keeps the last sixteen words of the message schedule in
    sixteen variables: each round from the seventeenth on computes the next word from them and
    puts it in the place of the oldest. [sha_phase2] is these rounds on a list of the last
    sixteen words, oldest first; [sha256_compress_eq] says that the first sixteen rounds on the
    words of the block followed by [sha_phase2] and the final additions give
    [sha256_compress]. *)
From Stdlib Require Import ZArith List Lia.
Require Import VST.zlist.sublist.
Require Import fv521.Fe fv521.conv_b66_lemmas fv521.Sha256.
Import ListNotations.
Local Open Scope Z_scope.

(** ** One round *)

(** T1 and T2 of a round, as functions of the working variables that they use. *)
Definition sha_T1 (e f g h k w : Z) : Z :=
  sha256_add (sha256_add (sha256_add (sha256_add h (Sigma1 e)) (Ch e f g)) k) w.
Definition sha_T2 (a b c : Z) : Z := sha256_add (Sigma0 a) (Maj a b c).

Lemma sha256_round_eq : forall a b c d e f g h k w,
  sha256_round [a; b; c; d; e; f; g; h] (k, w) =
  [sha256_add (sha_T1 e f g h k w) (sha_T2 a b c); a; b; c;
   sha256_add d (sha_T1 e f g h k w); e; f; g].
Proof. reflexivity. Qed.

(** The rounds with the words of the block, one at a time. *)
Lemma sha_phase1_step : forall a b c d e f g h k w kws,
  fold_left sha256_round ((k, w) :: kws) [a; b; c; d; e; f; g; h] =
  fold_left sha256_round kws
    [sha256_add (sha_T1 e f g h k w) (sha_T2 a b c); a; b; c;
     sha256_add d (sha_T1 e f g h k w); e; f; g].
Proof. reflexivity. Qed.

(** ** The rounds after the sixteenth *)

(** The next word of the message schedule, from the words 16, 15, 7 and 2 places before it. *)
Definition sha_wnext (w0 w1 w9 w14 : Z) : Z :=
  sha256_add (sha256_add (sha256_add (sigma1 w14) w9) (sigma0 w1)) w0.

(** The same from the list of the last sixteen words. *)
Definition sha_win_next (win : list Z) : Z :=
  sha_wnext (Znth 0 win) (Znth 1 win) (Znth 9 win) (Znth 14 win).

(** The rounds with the constants [ks], from the working variables [s] and the last sixteen
    words [win] of the message schedule. *)
Fixpoint sha_phase2 (ks : list Z) (s win : list Z) : list Z :=
  match ks with
  | [] => s
  | k :: ks' =>
      let w := sha_win_next win in
      sha_phase2 ks' (sha256_round s (k, w)) (sublist 1 16 win ++ [w])
  end.

(** One of these rounds, in two steps: the new word, and the round with it. *)
Definition sha_phase2_with (k : Z) (ks : list Z) (s win' : list Z) (w : Z) : list Z :=
  sha_phase2 ks (sha256_round s (k, w)) (win' ++ [w]).

Lemma sha_phase2_step : forall k ks s w0 w1 w2 w3 w4 w5 w6 w7 w8 w9 w10 w11 w12 w13 w14 w15,
  sha_phase2 (k :: ks) s [w0; w1; w2; w3; w4; w5; w6; w7; w8; w9; w10; w11; w12; w13; w14; w15] =
  sha_phase2_with k ks s [w1; w2; w3; w4; w5; w6; w7; w8; w9; w10; w11; w12; w13; w14; w15]
    (sha_wnext w0 w1 w9 w14).
Proof. reflexivity. Qed.

Lemma sha_phase2_with_eq : forall k ks a b c d e f g h
    w1 w2 w3 w4 w5 w6 w7 w8 w9 w10 w11 w12 w13 w14 w15 w,
  sha_phase2_with k ks [a; b; c; d; e; f; g; h]
    [w1; w2; w3; w4; w5; w6; w7; w8; w9; w10; w11; w12; w13; w14; w15] w =
  sha_phase2 ks
    [sha256_add (sha_T1 e f g h k w) (sha_T2 a b c); a; b; c;
     sha256_add d (sha_T1 e f g h k w); e; f; g]
    [w1; w2; w3; w4; w5; w6; w7; w8; w9; w10; w11; w12; w13; w14; w15; w].
Proof. reflexivity. Qed.

(** ** The words of a block *)

Lemma sha256_words_skipn : forall n j bs,
  sha256_words n (skipn (4 * j) bs) =
  map (fun i => be_val (skipn (4 * i) (firstn (4 * i + 4) bs))) (seq j n).
Proof.
  induction n as [|n IH]; intros j bs; [reflexivity|].
  cbn [sha256_words seq map]. f_equal.
  - rewrite firstn_skipn_comm. reflexivity.
  - rewrite skipn_skipn. replace (4 * j + 4)%nat with (4 * S j)%nat by lia. apply IH.
Qed.

(** The sixteen words of a block. *)
Lemma sha256_words_16 : forall bs,
  sha256_words 16 bs =
  [be_val (sublist 0 4 bs); be_val (sublist 4 8 bs); be_val (sublist 8 12 bs);
   be_val (sublist 12 16 bs); be_val (sublist 16 20 bs); be_val (sublist 20 24 bs);
   be_val (sublist 24 28 bs); be_val (sublist 28 32 bs); be_val (sublist 32 36 bs);
   be_val (sublist 36 40 bs); be_val (sublist 40 44 bs); be_val (sublist 44 48 bs);
   be_val (sublist 48 52 bs); be_val (sublist 52 56 bs); be_val (sublist 56 60 bs);
   be_val (sublist 60 64 bs)].
Proof.
  intro bs. pose proof (sha256_words_skipn 16 0 bs) as E.
  change (skipn (4 * 0) bs) with bs in E. rewrite E. reflexivity.
Qed.

Lemma sha256_words_length : forall n bs, Zlength (sha256_words n bs) = Z.of_nat n.
Proof.
  induction n as [|n IH]; intro bs; cbn [sha256_words]; [reflexivity|].
  rewrite Zlength_cons, IH. lia.
Qed.

(** A word of a block is a word. *)
Lemma be_val_4_range : forall bs lo, Forall (fun b => 0 <= b < 256) bs ->
  0 <= lo -> lo + 4 <= Zlength bs ->
  0 <= be_val (sublist lo (lo + 4) bs) < 2 ^ 32.
Proof.
  intros bs lo H Hlo Hhi.
  pose proof (be_val_range (sublist lo (lo + 4) bs) (Forall_sublist _ _ _ _ H)) as R.
  rewrite Zlength_sublist in R by lia. replace (lo + 4 - lo) with 4 in R by lia. exact R.
Qed.

(** ** The message schedule, sixteen words at a time *)

(** The words that [sha256_W_extend n w] appends to [w]. *)
Fixpoint sha_W_new (n : nat) (w : list Z) : list Z :=
  match n with
  | O => []
  | S n' => sha256_W_next w :: sha_W_new n' (w ++ [sha256_W_next w])
  end.

Lemma sha256_W_extend_eq : forall n w, sha256_W_extend n w = w ++ sha_W_new n w.
Proof.
  induction n as [|n IH]; intro w; cbn [sha256_W_extend sha_W_new].
  - symmetry. apply app_nil_r.
  - rewrite IH, <- app_assoc. reflexivity.
Qed.

(** The next word only depends on the last sixteen. *)
Lemma sha256_W_next_win : forall w, 16 <= Zlength w ->
  sha256_W_next w = sha_win_next (sublist (Zlength w - 16) (Zlength w) w).
Proof.
  intros w L. unfold sha256_W_next, sha_win_next, sha_wnext. cbv zeta.
  rewrite !Znth_sublist by lia.
  replace (14 + (Zlength w - 16)) with (Zlength w - 2) by lia.
  replace (9 + (Zlength w - 16)) with (Zlength w - 7) by lia.
  replace (1 + (Zlength w - 16)) with (Zlength w - 15) by lia.
  replace (0 + (Zlength w - 16)) with (Zlength w - 16) by lia.
  reflexivity.
Qed.

(** The last sixteen words after one more word. *)
Lemma sha_win_app : forall (w : list Z) (x : Z), 16 <= Zlength w ->
  sublist (Zlength (w ++ [x]) - 16) (Zlength (w ++ [x])) (w ++ [x]) =
  sublist 1 16 (sublist (Zlength w - 16) (Zlength w) w) ++ [x].
Proof.
  intros w x L. rewrite Zlength_app, Zlength_cons, Zlength_nil.
  rewrite sublist_sublist by lia.
  rewrite (sublist_app' (Zlength w + Z.succ 0 - 16) (Zlength w + Z.succ 0) w [x]) by
    (rewrite ?Zlength_cons, ?Zlength_nil; lia).
  replace (Zlength w + Z.succ 0 - 16) with (1 + (Zlength w - 16)) by lia.
  replace (16 + (Zlength w - 16)) with (Zlength w) by lia.
  replace (Zlength w + Z.succ 0 - Zlength w) with 1 by lia.
  reflexivity.
Qed.

(** The rounds with the new words of the message schedule are [sha_phase2]. *)
Lemma sha_rounds_phase2 : forall n ks w s, (length ks <= n)%nat -> 16 <= Zlength w ->
  fold_left sha256_round (combine ks (sha_W_new n w)) s =
  sha_phase2 ks s (sublist (Zlength w - 16) (Zlength w) w).
Proof.
  induction n as [|n IH]; intros ks w s Hks L.
  - destruct ks; [reflexivity | cbn in Hks; lia].
  - destruct ks as [|k ks]; [reflexivity|].
    cbn [sha_W_new combine fold_left sha_phase2].
    rewrite IH by (cbn [length] in Hks; rewrite ?Zlength_app, ?Zlength_cons, ?Zlength_nil; lia).
    rewrite sha_win_app by exact L.
    rewrite <- sha256_W_next_win by exact L. reflexivity.
Qed.

Lemma combine_app_same : forall (A B : Type) (l1 l2 : list A) (m1 m2 : list B),
  length l1 = length m1 ->
  combine (l1 ++ l2) (m1 ++ m2) = combine l1 m1 ++ combine l2 m2.
Proof.
  induction l1 as [|x l1 IH]; intros l2 m1 m2 H; destruct m1 as [|y m1]; try discriminate H.
  - reflexivity.
  - cbn [app combine]. f_equal. apply IH. injection H as H. exact H.
Qed.

(** The sums of the words of [H] and of [s], modulo 2^32. *)
Definition sha_add_words (H s : list Z) : list Z :=
  map (fun xy => sha256_add (fst xy) (snd xy)) (combine H s).

Lemma sha_add_words_eq : forall h0 h1 h2 h3 h4 h5 h6 h7 a b c d e f g h,
  sha_add_words [h0; h1; h2; h3; h4; h5; h6; h7] [a; b; c; d; e; f; g; h] =
  [sha256_add h0 a; sha256_add h1 b; sha256_add h2 c; sha256_add h3 d;
   sha256_add h4 e; sha256_add h5 f; sha256_add h6 g; sha256_add h7 h].
Proof. reflexivity. Qed.

(** The hash value after one block, with the 64 rounds as the C code does them. *)
Theorem sha256_compress_eq : forall H block,
  sha256_compress H block =
  sha_add_words H
    (sha_phase2 (skipn 16 sha256_K)
       (fold_left sha256_round (combine (firstn 16 sha256_K) (sha256_words 16 block)) H)
       (sha256_words 16 block)).
Proof.
  intros H block. unfold sha_add_words, sha256_compress, sha256_schedule.
  rewrite sha256_W_extend_eq.
  pose proof (sha256_words_length 16 block) as L.
  rewrite <- (firstn_skipn 16 sha256_K) at 1.
  rewrite combine_app_same by (rewrite Zlength_correct in L; rewrite length_firstn; cbn; lia).
  rewrite fold_left_app.
  rewrite (sha_rounds_phase2 48) by (cbn; lia).
  rewrite L. change (Z.of_nat 16 - 16) with 0. change (Z.of_nat 16) with 16.
  rewrite sublist_same by lia. reflexivity.
Qed.

(** ** Sums modulo 2^32 in another order *)

Lemma sha256_add_comm : forall x y, sha256_add x y = sha256_add y x.
Proof. intros. unfold sha256_add. rewrite Z.add_comm. reflexivity. Qed.

(** [w0 + s1 + w9 + s0], as the last two rounds of the C code have it. *)
Lemma sha_wnext_assoc : forall w0 s1 w9 s0,
  sha256_add (sha256_add (sha256_add w0 s1) w9) s0 =
  sha256_add (sha256_add (sha256_add s1 w9) s0) w0.
Proof.
  intros. unfold sha256_add.
  rewrite (Zplus_mod_idemp_l (w0 + s1) w9), (Zplus_mod_idemp_l (w0 + s1 + w9) s0).
  rewrite (Zplus_mod_idemp_l (s1 + w9) s0), (Zplus_mod_idemp_l (s1 + w9 + s0) w0).
  replace (w0 + s1 + w9 + s0) with (s1 + w9 + s0 + w0) by lia. reflexivity.
Qed.
