(** secp256k1_sha256_transform, the compression function of the library, satisfies the
    specification of compression functions: it replaces the eight words of the state by the
    hash value after the [n] blocks. *)
Require Import fv521.base fv521.spec_fe fv521.Sha256 fv521.spec_hash.
Require Import fv521.conv_base fv521.sha_lemmas fv521.sha_base fv521.sha_mem.

Definition Gprog : funspecs := [sha256_transform_impl_spec].

Lemma body_sha256_transform :
  semax_body Vprog Gprog f_secp256k1_sha256_transform sha256_transform_spec.
Proof.
  start_function.
  rename H0 into LH, H1 into RH, H2 into Bb, H3 into Lb, H4 into Hn.
  assert_PROP (field_compatible (tarray tuchar (Zlength bs)) [] blocks64) as FCb
    by (unfold bytes_at; entailer!).
  assert_PROP (Zlength bs < Ptrofs.modulus) as Hsz
    by (sep_apply (bytes_at_length_bound shb bs blocks64); entailer!).
  (* After [i] blocks. *)
  forward_loop (EX i : Z,
    PROP (0 <= i <= n)
    LOCAL (temp _state state; temp _blocks64 (offset_val (64 * i) blocks64);
           temp _n_blocks (Vlong (Int64.repr (n - i))))
    SEP (data_at shs (tarray tuint 8) (u32s (sha256_blocks H (sublist 0 (64 * i) bs))) state;
         bytes_at shb bs blocks64))
  break: (PROP () LOCAL ()
    SEP (data_at shs (tarray tuint 8) (u32s (sha256_blocks H bs)) state;
         bytes_at shb bs blocks64)).
  - Exists 0. entailer!.
  - Intros i. forward. forward.
    forward_if (PROP (i < n)
      LOCAL (temp _state state; temp _blocks64 (offset_val (64 * i) blocks64);
             temp _n_blocks (Vlong (Int64.repr (n - i - 1))))
      SEP (data_at shs (tarray tuint 8) (u32s (sha256_blocks H (sublist 0 (64 * i) bs))) state;
           bytes_at shb bs blocks64)).
    + forward. entailer!.
    + (* n_blocks was 0: all blocks are done. *)
      forward.
      apply (f_equal Int64.unsigned) in H1.
      rewrite Int64.unsigned_repr in H1 by rep_lia.
      change (Int64.unsigned Int64.zero) with 0 in H1.
      assert (i = n) by lia. subst i.
      rewrite sublist_same by lia. entailer!.
    + (* Block [i]. *)
      Intros. abbreviate_semax.
      rewrite (bytes_at_split3 shb bs blocks64 (64 * i) (64 * i + 64) FCb) by lia. Intros.
      forward_call (state, offset_val (64 * i) blocks64, shs, shb,
                    sha256_blocks H (sublist 0 (64 * i) bs),
                    sublist (64 * i) (64 * i + 64) bs).
      { rewrite sha256_blocks_length, Zlength_sublist by lia.
        repeat split; try assumption; try lia.
        - apply sha256_blocks_range. exact RH.
        - apply Forall_sublist. exact Bb. }
      forward.
      Exists (i + 1).
      rewrite <- sha256_blocks_step by lia.
      sep_apply (bytes_at_join3 shb bs blocks64 (64 * i) (64 * i + 64) FCb
                   ltac:(lia) ltac:(lia) ltac:(lia)).
      replace (64 * (i + 1)) with (64 * i + 64) by lia.
      entailer!.
      replace (n - (i + 1)) with (n - i - 1) by lia. reflexivity.
  - entailer!.
Qed.
