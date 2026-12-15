(** Arrays of unsigned char in memory, for the proofs of verif_sb_*.v: an array whose first
    element was assigned, an array that is put together from two, and the array of the
    initializer [= {0}]. *)
Require Import fv521.base fv521.spec_fe fv521.mem_bytes fv521.sb_int.

(** Two arrays of bytes, one after the other, are one array. *)
Lemma bytes_at_cat : forall sh a b n p, Zlength a = n ->
  bytes_at sh a p * bytes_at sh b (offset_val n p) |-- bytes_at sh (a ++ b) p.
Proof. intros sh a b n p <-. rewrite bytes_at_app. apply derives_refl. Qed.

(** An array of the bytes [bs] after the assignment of the byte [v] to its first element. *)
Lemma bytes_at_upd0 : forall sh bs v n p, Zlength bs = n -> 0 < n ->
  data_at sh (tarray tuchar n) (upd_Znth 0 (map Vint (map Int.repr bs)) (Vint (Int.repr v))) p =
  bytes_at sh (upd_Znth 0 bs v) p.
Proof.
  intros sh bs v n p Hl Hn. rewrite !upd_Znth_map. symmetry. apply bytes_at_eq.
  rewrite upd_Znth_Zlength by lia. exact Hl.
Qed.

(** An array of 66 unsigned char without values after the assignment of the byte [v] to its
    first element: that byte, and 65 bytes of memory after it. *)
Lemma uchars66_first : forall sh v p,
  data_at sh (tarray tuchar 66)
    (upd_Znth 0 (default_val (tarray tuchar 66)) (Vint (Int.repr v))) p
  |-- bytes_at sh [v] p * memory_block sh 65 (offset_val 1 p).
Proof.
  intros sh v p.
  assert_PROP (field_compatible (tarray tuchar 66) [] p) as FC by entailer!.
  rewrite (split2_data_at_Tarray sh tuchar 66 1
             (upd_Znth 0 (default_val (tarray tuchar 66)) (Vint (Int.repr v)))
             (upd_Znth 0 (default_val (tarray tuchar 66)) (Vint (Int.repr v)))
             [Vint (Int.repr v)] (Zrepeat Vundef 65) p);
    [ | lia | apply Z.le_refl | reflexivity | reflexivity | reflexivity ].
  assert (E : field_address0 (Tarray tuchar 66 noattr) [ArraySubsc 1] p = offset_val 1 p)
    by (apply (arr_field_address0 tuchar 66 p 1 FC); lia).
  rewrite E.
  change (data_at sh (Tarray tuchar (66 - 1) noattr) (Zrepeat Vundef 65) (offset_val 1 p))
    with (data_at_ sh (tarray tuchar 65) (offset_val 1 p)).
  rewrite (uchars_memory_block sh 65 (offset_val 1 p)) by lia.
  apply derives_refl.
Qed.

(** The array of the initializer [= {0}], which Clight has as one assignment for each
    element: the assignment to the element [k] after those to the [k] elements before it,
    with [m] elements that have no value yet. *)
Lemma init_zero_step : forall k k' m m', 0 <= k -> 0 < m -> k' = k + 1 -> m' = m - 1 ->
  upd_Znth k (Zrepeat (Vint (Int.repr 0)) k ++ Zrepeat Vundef m)
    (Vint (Int.zero_ext 8 (Int.repr 0))) =
  Zrepeat (Vint (Int.repr 0)) k' ++ Zrepeat Vundef m'.
Proof.
  intros k k' m m' Hk Hm -> ->. rewrite (zero_ext8_small 0) by lia.
  list_solve.
Qed.

(** The symbolic execution of one of these assignments. *)
Ltac init_zero_step :=
  forward;
  lazymatch goal with
  | |- context [upd_Znth ?k (Zrepeat ?z ?k ++ Zrepeat Vundef ?m) _] =>
      let k' := eval compute in (k + 1) in
      let m' := eval compute in (m - 1) in
      rewrite (init_zero_step k k' m m') by lia
  end.
