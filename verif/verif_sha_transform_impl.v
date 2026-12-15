(** secp256k1_sha256_transform_impl satisfies its specification: it replaces the eight words of
    the state by [sha256_compress] of them and the block.

    The function is 64 rounds, each a use of the macro Round. The proof keeps the equation [HR]
    of sha_model.v, "the result is the rounds that are left, from the working variables and the
    words that the C variables hold now", and executes one round at a time: the values that the
    C code computes are brought into the form of the functions of Sha256.v (sha_word.v), the
    equation is advanced by one round, and the new working variables and the new word are
    replaced by variables of Rocq. After the last round the equation says what the C variables
    hold. *)
Require Import fv521.base fv521.spec_fe fv521.Sha256 fv521.spec_hash.
Require Import fv521.conv_base fv521.sha_model fv521.sha_word fv521.sha_base.

Definition Gprog : funspecs := [read_be32_spec].

(** Removes the variables for 32-bit words that nothing uses any more. *)
Ltac clear_unused :=
  repeat match goal with
  | H : 0 <= ?x < 2 ^ 32 |- _ => is_var x; clear H; clear x
  end.

(** The statements of the macro Round once the word [w] is there:
    t1 = h + Sigma1(e) + Ch(e, f, g) + k + w; t2 = Sigma0(a) + Maj(a, b, c); d += t1;
    h = t1 + t2. *)
Ltac round_exec a b c e f g h k w :=
  forward; rewrite (int_T1 e f g h k _ w) by (assumption || reflexivity);
  forward; rewrite (int_T2 a b c) by assumption;
  forward; forward; rewrite !int_add.

(** Replaces the two working variables that a round computes by variables. *)
Ltac round_abstract a b c d e f g h k w :=
  pose proof (sha256_add_range (sha_T1 e f g h k w) (sha_T2 a b c));
  pose proof (sha256_add_range d (sha_T1 e f g h k w));
  let x := fresh "x" in let y := fresh "y" in
  let Ex := fresh in let Ey := fresh in
  remember (sha256_add (sha_T1 e f g h k w) (sha_T2 a b c)) as x eqn:Ex in *; clear Ex;
  remember (sha256_add d (sha_T1 e f g h k w)) as y eqn:Ey in *; clear Ey;
  clear_unused.

(** One of the first sixteen rounds, which reads its word from the block. *)
Ltac round_read HR FCb Bb shb block buf :=
  lazymatch type of HR with
  | context [fold_left sha256_round ((?k, be_val (sublist ?lo ?hi block)) :: _)
               [?a; ?b; ?c; ?d; ?e; ?f; ?g; ?h]] =>
    eapply semax_do_while0;
    [ abbreviate_semax;
      rewrite (bytes_at_split3 shb block buf lo hi FCb) by lia;
      Intros;
      forward_call (offset_val lo buf, shb, sublist lo hi block);
      [ split; [rewrite Zlength_sublist by lia; lia | apply Forall_sublist; exact Bb] | ];
      forward;
      round_exec a b c e f g h k (be_val (sublist lo hi block));
      sep_apply (bytes_at_join3 shb block buf lo hi FCb ltac:(lia) ltac:(lia) ltac:(lia));
      apply semax_break_do_while0
    | abbreviate_semax; deadvars!;
      pose proof (be_val_4_word block lo hi Bb ltac:(lia) ltac:(lia) ltac:(lia));
      rewrite sha_phase1_step in HR;
      let v := fresh "w" in let Ev := fresh in
      remember (be_val (sublist lo hi block)) as v eqn:Ev in *; clear Ev;
      round_abstract a b c d e f g h k v ]
  end.

(** What follows a round of the other 48: the equation advances, and the new word and the new
    working variables become variables. *)
Ltac round_done HR a b c d e f g h k w0 w1 w9 w14 :=
  abbreviate_semax; try deadvars!;
  pose proof (sha_wnext_range w0 w1 w9 w14);
  rewrite sha_phase2_step in HR;
  let v := fresh "w" in let Ev := fresh in
  remember (sha_wnext w0 w1 w9 w14) as v eqn:Ev in *; clear Ev;
  rewrite sha_phase2_with_eq in HR;
  round_abstract a b c d e f g h k v.

(** A round that computes its word and assigns it: w0 += sigma1(w14) + w9 + sigma0(w1). *)
Ltac round_next HR :=
  lazymatch type of HR with
  | context [sha_phase2 (?k :: _) [?a; ?b; ?c; ?d; ?e; ?f; ?g; ?h]
               [?w0; ?w1; _; _; _; _; _; _; _; ?w9; _; _; _; _; ?w14; _]] =>
    eapply semax_do_while0;
    [ abbreviate_semax;
      forward; rewrite (int_wnext w0 w1 w9 w14) by assumption;
      forward;
      round_exec a b c e f g h k (sha_wnext w0 w1 w9 w14);
      apply semax_break_do_while0
    | round_done HR a b c d e f g h k w0 w1 w9 w14 ]
  end.

(** One of the last two rounds, which compute their word inside t1 and do not assign it. *)
Ltac round_last HR :=
  lazymatch type of HR with
  | context [sha_phase2 (?k :: _) [?a; ?b; ?c; ?d; ?e; ?f; ?g; ?h]
               [?w0; ?w1; _; _; _; _; _; _; _; ?w9; _; _; _; _; ?w14; _]] =>
    eapply semax_do_while0;
    [ abbreviate_semax;
      forward; rewrite (int_wnext_last w0 w1 w9 w14) by assumption;
      rewrite (int_T1 e f g h k _ (sha_wnext w0 w1 w9 w14)) by (assumption || reflexivity);
      forward; rewrite (int_T2 a b c) by assumption;
      forward; forward; rewrite !int_add;
      apply semax_break_do_while0
    | round_done HR a b c d e f g h k w0 w1 w9 w14 ]
  end.

Lemma body_sha256_transform_impl :
  semax_body Vprog Gprog f_secp256k1_sha256_transform_impl sha256_transform_impl_spec.
Proof.
  start_function.
  rename H0 into LH, H1 into RH, H2 into Bb, H3 into Lb.
  sha_destruct8 H. unfold is_word32 in RH. split_Forall.
  unfold u32s. cbn [map].
  assert_PROP (field_compatible (tarray tuchar (Zlength block)) [] buf) as FCb
    by (unfold bytes_at; entailer!).
  (* The result, as the rounds from the initial working variables and the words of the block. *)
  match type of LH with Zlength ?hh = 8 =>
    pose proof (sha256_compress_eq hh block) as HR end.
  rewrite sha256_words_16 in HR.
  cbv [firstn skipn sha256_K combine] in HR.
  (* a = s[0], ..., h = s[7] *)
  do 8 forward.
  norm_znth.
  (* The rounds. *)
  do 16 (round_read HR FCb Bb shb block buf).
  cbv [fold_left] in HR.
  do 46 (round_next HR).
  do 2 (round_last HR).
  cbv [sha_phase2] in HR. rewrite sha_add_words_eq in HR.
  (* s[0] += a, ..., s[7] += h *)
  do 8 (forward; forward; simpl_upd).
  rewrite !int_add.
  rewrite HR. unfold u32s. cbn [map].
  entailer!.
Qed.
