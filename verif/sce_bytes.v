(** Parts of an array of bytes, for the calls of secp256k1_read_be64 and secp256k1_write_be64 on
    eight bytes of 66, and lists of limbs that are written from the first limb on. *)
Require Import fv521.base fv521.spec_fe fv521.spec_scalar.

(** An array of bytes as three arrays. *)
Lemma data_at_bytes_app3 : forall sh n n1 n2 (v1 v2 v3 : list val) p,
  field_compatible (tarray tuchar n) [] p ->
  Zlength v1 = n1 -> Zlength v2 = n2 -> Zlength v3 = n - n1 - n2 ->
  data_at sh (tarray tuchar n) (v1 ++ v2 ++ v3) p =
  (data_at sh (tarray tuchar n1) v1 p *
   data_at sh (tarray tuchar n2) v2 (offset_val n1 p) *
   data_at sh (tarray tuchar (n - n1 - n2)) v3 (offset_val (n1 + n2) p))%logic.
Proof.
  intros sh n n1 n2 v1 v2 v3 p FC H1 H2 H3.
  pose proof (Zlength_nonneg v1). pose proof (Zlength_nonneg v2). pose proof (Zlength_nonneg v3).
  assert (E1 : field_address0 (tarray tuchar n) [ArraySubsc n1] p = offset_val n1 p).
  { rewrite arr_field_address0 by (auto; lia). f_equal. simpl. lia. }
  assert (FC2 : field_compatible (tarray tuchar (n - n1)) [] (offset_val n1 p)).
  { rewrite <- E1. apply (field_compatible_Tarray_split tuchar n1 n p ltac:(lia)). exact FC. }
  assert (E2 : field_address0 (tarray tuchar (n - n1)) [ArraySubsc n2] (offset_val n1 p) =
               offset_val (n1 + n2) p).
  { rewrite arr_field_address0 by (auto; lia). rewrite offset_offset_val. f_equal. simpl. lia. }
  rewrite (split2_data_at_Tarray_app n1 n sh tuchar v1 (v2 ++ v3) p)
    by (change (reptype tuchar) with val; rewrite ?Zlength_app; lia).
  rewrite E1.
  rewrite (split2_data_at_Tarray_app n2 (n - n1) sh tuchar v2 v3 (offset_val n1 p))
    by (change (reptype tuchar) with val; lia).
  rewrite E2. rewrite sepcon_assoc. reflexivity.
Qed.

(** Bytes as the eight bytes from byte [lo] on, and the bytes before and after them. *)
Lemma bytes_at_split8 : forall sh bs p lo,
  field_compatible (tarray tuchar (Zlength bs)) [] p -> 0 <= lo -> lo + 8 <= Zlength bs ->
  bytes_at sh bs p =
  (bytes_at sh (sublist 0 lo bs) p * bytes_at sh (sublist lo (lo + 8) bs) (offset_val lo p) *
   bytes_at sh (sublist (lo + 8) (Zlength bs) bs) (offset_val (lo + 8) p))%logic.
Proof.
  intros sh bs p lo FC H1 H2. unfold bytes_at.
  rewrite !Zlength_sublist by lia.
  replace (lo - 0) with lo by lia. replace (lo + 8 - lo) with 8 by lia.
  replace (Zlength bs - (lo + 8)) with (Zlength bs - lo - 8) by lia.
  rewrite <- (data_at_bytes_app3 sh (Zlength bs) lo 8) by
    (auto; rewrite !Zlength_map, Zlength_sublist by lia; lia).
  f_equal.
  rewrite <- !map_app. rewrite !sublist_rejoin by lia. rewrite sublist_same by lia. reflexivity.
Qed.

Lemma bytes_at_join8 : forall sh bs p lo,
  field_compatible (tarray tuchar (Zlength bs)) [] p -> 0 <= lo -> lo + 8 <= Zlength bs ->
  bytes_at sh (sublist 0 lo bs) p * bytes_at sh (sublist lo (lo + 8) bs) (offset_val lo p) *
  bytes_at sh (sublist (lo + 8) (Zlength bs) bs) (offset_val (lo + 8) p)
  |-- bytes_at sh bs p.
Proof. intros. rewrite <- bytes_at_split8 by assumption. apply derives_refl. Qed.

(** Writing limb [i] after the limbs before it. *)
Lemma upd_Znth_next_limb : forall (l : list Z) i n, 0 <= i < n -> n <= Zlength l ->
  upd_Znth i (map Vlong (map Int64.repr (sublist 0 i l)) ++ Zrepeat Vundef (n - i))
    (Vlong (Int64.repr (Znth i l))) =
  map Vlong (map Int64.repr (sublist 0 (i + 1) l)) ++ Zrepeat Vundef (n - (i + 1)).
Proof.
  intros l i n Hi Hn.
  replace (Zrepeat Vundef (n - i)) with (Vundef :: Zrepeat Vundef (n - (i + 1))).
  - rewrite upd_Znth_char by (rewrite !Zlength_map, Zlength_sublist by lia; lia).
    rewrite (sublist_split 0 i (i + 1)), sublist_len_1 by lia.
    rewrite !map_app, <- app_assoc. reflexivity.
  - change (Vundef :: Zrepeat Vundef (n - (i + 1))) with ([Vundef] ++ Zrepeat Vundef (n - (i + 1))).
    change [Vundef] with (Zrepeat Vundef 1). rewrite Zrepeat_app by lia. f_equal. lia.
Qed.

(** The limbs of a scalar in the form that the symbolic execution leaves them. *)
Lemma sc_at_fold : forall sh l p,
  data_at sh t_scalar (map Vlong (map Int64.repr l)) p = sc_at sh l p.
Proof. reflexivity. Qed.

(** ** secp521r1_scalar_get_b66 *)

Lemma Z_mod_modulus_u64 : forall x, is_u64 x -> Int64.Z_mod_modulus x = x.
Proof.
  intros x H. rewrite Int64.Z_mod_modulus_eq. change Int64.modulus with (2^64).
  apply Z.mod_small. exact H.
Qed.

(** The 66 bytes when the bytes from byte [lo] on are written: the two bytes [pre], bytes that
    are not written yet, and bytes of [B]. *)
Definition b66_partial (pre : list val) (B : list Z) (lo : Z) : list val :=
  pre ++ Zrepeat Vundef (lo - 2) ++ map Vint (map Int.repr (sublist lo 66 B)).

Lemma b66_partial_init : forall (v0 v1 : val) B,
  upd_Znth 1 (upd_Znth 0 (Zrepeat (default_val tuchar) 66) v0) v1 = b66_partial [v0; v1] B 66.
Proof. intros. unfold b66_partial. rewrite sublist_nil. reflexivity. Qed.

Lemma b66_partial_final : forall B, Zlength B = 66 ->
  b66_partial (map Vint (map Int.repr (sublist 0 2 B))) B 2 = map Vint (map Int.repr B).
Proof.
  intros B L. unfold b66_partial. change (Zrepeat Vundef (2 - 2)) with (@nil val).
  cbn [app]. rewrite <- !map_app, sublist_rejoin, sublist_same by lia. reflexivity.
Qed.

(** The eight bytes from byte [lo] on, for the call of secp256k1_write_be64. *)
Lemma b66_write_split : forall sh (pre : list val) (B : list Z) lo p,
  field_compatible (tarray tuchar 66) [] p ->
  Zlength pre = 2 -> 2 <= lo -> lo + 8 <= 66 -> Zlength B = 66 ->
  data_at sh (tarray tuchar 66) (b66_partial pre B (lo + 8)) p =
  (data_at sh (tarray tuchar lo) (pre ++ Zrepeat Vundef (lo - 2)) p *
   data_at_ sh (tarray tuchar 8) (offset_val lo p) *
   data_at sh (tarray tuchar (66 - lo - 8))
     (map Vint (map Int.repr (sublist (lo + 8) 66 B))) (offset_val (lo + 8) p))%logic.
Proof.
  intros sh pre B lo p FC Hpre H1 H2 HB. unfold b66_partial.
  replace (Zrepeat Vundef (lo + 8 - 2)) with (Zrepeat Vundef (lo - 2) ++ Zrepeat Vundef 8)
    by (rewrite Zrepeat_app by lia; f_equal; lia).
  rewrite <- app_assoc, (app_assoc pre).
  rewrite (data_at_bytes_app3 sh 66 lo 8)
    by (auto; rewrite ?Zlength_app, ?Zlength_Zrepeat, ?Zlength_map, ?Zlength_sublist by lia; lia).
  rewrite data_at__tarray. reflexivity.
Qed.

Lemma b66_write_join : forall sh (pre : list val) (B : list Z) lo p,
  field_compatible (tarray tuchar 66) [] p ->
  Zlength pre = 2 -> 2 <= lo -> lo + 8 <= 66 -> Zlength B = 66 ->
  data_at sh (tarray tuchar lo) (pre ++ Zrepeat Vundef (lo - 2)) p *
  bytes_at sh (sublist lo (lo + 8) B) (offset_val lo p) *
  data_at sh (tarray tuchar (66 - lo - 8))
    (map Vint (map Int.repr (sublist (lo + 8) 66 B))) (offset_val (lo + 8) p)
  |-- data_at sh (tarray tuchar 66) (b66_partial pre B lo) p.
Proof.
  intros sh pre B lo p FC Hpre H1 H2 HB. unfold b66_partial, bytes_at.
  rewrite Zlength_sublist by lia. replace (lo + 8 - lo) with 8 by lia.
  rewrite (sublist_split lo (lo + 8) 66 B) by lia. rewrite !map_app, (app_assoc pre).
  rewrite (data_at_bytes_app3 sh 66 lo 8)
    by (auto; rewrite ?Zlength_app, ?Zlength_Zrepeat, ?Zlength_map, ?Zlength_sublist by lia; lia).
  apply derives_refl.
Qed.
