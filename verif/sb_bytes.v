(** What the functions of src/modules/secp521r1/main_impl.h that put encodings together and
    take them apart compute, on lists of bytes: secp521r1_scalar_set_b32,
    secp521r1_seckey_parse, secp521r1_seckey_serialize, secp521r1_point_parse_x,
    secp521r1_schnorrsig_serialize and secp521r1_schnorrsig_parse.

    An encoding starts with a header byte, which says what is encoded and holds the bits
    that do not fit into the bytes after it: bit 520 of the X coordinate of a point and the
    parity of its Y coordinate, and bit 520 of a scalar. The 65 bytes of the low 520 bits
    follow, for a signature those of its point and then those of its scalar. The C code tests
    the header byte with a mask, takes its bits apart and puts them together (sb_int.v has
    the operations of C for that), and copies the other bytes. The lemmas state the arrays
    that it builds in terms of point_to_bytes, scalar_to_bytes and sig_to_bytes of the signature
    scheme (Schnorr.v) and of the numbers that point_from_bytes, scalar_from_bytes_checked and
    sig_from_bytes read. *)
From Stdlib Require Import ZArith List Lia Bool.
Require Import VST.zlist.sublist.
Require Import fv521.Fe fv521.Sc fv521.conv_b66_lemmas fv521.Schnorr fv521.sp_bytes.
Require Import fv521.sp_point fv521.sp_enc fv521.sp_verify.
Import ListNotations.
Local Open Scope Z_scope.

(** ** The tests of the header byte *)

(** A property of bytes holds if it holds for each of the 256 bytes. *)
Lemma byte_cases : forall f : Z -> bool,
  forallb f (map Z.of_nat (seq 0 256)) = true -> forall h, 0 <= h < 256 -> f h = true.
Proof.
  intros f H h Hh. rewrite forallb_forall in H. apply H.
  apply in_map_iff. exists (Z.to_nat h). split; [lia | apply in_seq; lia].
Qed.

(** [(h & 0xFC) == 8]: the header byte of a point, which is in the range 8..11. *)
Lemma hdr_point : forall h, 0 <= h < 256 ->
  (Z.land h 252 =? 8) = (8 <=? h) && (h <=? 11).
Proof.
  intros h Hh.
  apply eqb_prop.
  exact (byte_cases (fun h => eqb (Z.land h 252 =? 8) ((8 <=? h) && (h <=? 11))) eq_refl h Hh).
Qed.

(** [(h & 0xF8) == 24]: the header byte of a signature, which is in the range 24..31. *)
Lemma hdr_sig : forall h, 0 <= h < 256 ->
  (Z.land h 248 =? 24) = (24 <=? h) && (h <=? 31).
Proof.
  intros h Hh.
  apply eqb_prop.
  exact (byte_cases (fun h => eqb (Z.land h 248 =? 24) ((24 <=? h) && (h <=? 31))) eq_refl h Hh).
Qed.

(** [(h & 0xFB) == 16]: the header byte of a scalar, which is 16 or 20. *)
Lemma hdr_scalar : forall h, 0 <= h < 256 ->
  (Z.land h 251 =? 16) = (h =? 16) || (h =? 20).
Proof.
  intros h Hh.
  apply eqb_prop.
  exact (byte_cases (fun h => eqb (Z.land h 251 =? 16) ((h =? 16) || (h =? 20))) eq_refl h Hh).
Qed.

(** ** An array of 66 bytes with another first byte *)

Lemma upd0_cons : forall (l : list Z) v, Zlength l = 66 ->
  upd_Znth 0 l v = v :: sublist 1 66 l.
Proof.
  intros l v Hl. rewrite (bytes66_split l Hl) at 1. apply upd_Znth0.
Qed.

Lemma Zlength_tail65 : forall l : list Z, Zlength l = 66 -> Zlength (sublist 1 66 l) = 65.
Proof. intros l Hl. rewrite Zlength_sublist; lia. Qed.

Lemma Zlength_upd0 : forall (l : list Z) v, Zlength l = 66 -> Zlength (upd_Znth 0 l v) = 66.
Proof.
  intros l v Hl. rewrite upd0_cons by exact Hl. rewrite Zlength_cons, Zlength_tail65 by exact Hl.
  reflexivity.
Qed.

(** The 65 bytes after the first are the encoding of the number that they stand for. *)
Lemma bytes65_tail : forall l, Zlength l = 66 -> bytes_ok l ->
  be_bytes 65 (int (sublist 1 66 l)) = sublist 1 66 l.
Proof.
  intros l Hl Hb.
  exact (bytes_int 65 (sublist 1 66 l) (Zlength_tail65 l Hl) (Forall_sublist _ 1 66 l Hb)).
Qed.

(** A bit [b] in front of 65 bytes [t]: an array of 66 bytes, which stands for the number
    of 521 bits with the top bit [b] and the low 520 bits that [t] stands for. *)
Lemma top_bit_bytes : forall b t, 0 <= b < 2 -> Zlength t = 65 -> bytes_ok t ->
  Zlength (b :: t) = 66 /\ bytes_ok (b :: t) /\ int (b :: t) = 2 ^ 520 * b + int t.
Proof.
  intros b t Hb Hl Ht. split; [rewrite Zlength_cons, Hl; reflexivity | split].
  - apply Forall_cons; [lia | exact Ht].
  - apply int_cons65. exact Hl.
Qed.

(** ** secp521r1_scalar_set_b32: 34 zero bytes in front of 32 bytes *)

Lemma int_zeros : forall n, int (Zrepeat 0 n) = 0.
Proof.
  intro n. unfold Zrepeat. induction (Z.to_nat n) as [|k IH]; [reflexivity|].
  cbn [repeat]. rewrite int_cons, IH. lia.
Qed.

(** Zero bytes in front do not change the number. *)
Lemma int_zeros_app : forall n l, int (Zrepeat 0 n ++ l) = int l.
Proof. intros n l. rewrite int_app, int_zeros. lia. Qed.

(** 32 bytes stand for a number below 2^256, which is below n. *)
Lemma int32_lt_n : forall l, Zlength l = 32 -> bytes_ok l -> 0 <= int l < n521.
Proof.
  intros l Hl Hb. pose proof (int_range l Hb) as H. rewrite Hl in H.
  change (8 * 32) with 256 in H. pose proof n521_range as Hn.
  assert (2 ^ 256 < 2 ^ 520) by (apply Z.pow_lt_mono_r; lia). lia.
Qed.

(** The number that secp521r1_scalar_set_b66 makes of the buffer of secp521r1_scalar_set_b32:
    it is not reduced. *)
Lemma set_b32_value : forall bs, Zlength bs = 32 -> bytes_ok bs ->
  int (Zrepeat 0 34 ++ bs) mod n521 = int bs.
Proof.
  intros bs Hl Hb. rewrite int_zeros_app. apply Z.mod_small. apply int32_lt_n; assumption.
Qed.

Lemma set_b32_bytes : forall bs, Zlength bs = 32 -> bytes_ok bs ->
  Zlength (Zrepeat 0 34 ++ bs) = 66 /\ bytes_ok (Zrepeat 0 34 ++ bs).
Proof.
  intros bs Hl Hb. split.
  - rewrite Zlength_app, Zlength_Zrepeat, Hl by lia. reflexivity.
  - apply Forall_app. split; [|exact Hb]. apply Forall_repeat. lia.
Qed.

(** ** secp521r1_seckey_serialize: scalar_to_bytes(s) from the 66 bytes of s *)

(** The 66 bytes of a number below n, as secp521r1_scalar_get_b66 writes them, stand for
    that number. *)
Lemma scalar_be_bytes : forall s, 0 <= s < n521 ->
  Zlength (be_bytes 66 s) = 66 /\ bytes_ok (be_bytes 66 s) /\ int (be_bytes 66 s) = s.
Proof.
  intros s Hs. split; [apply Zlength_be_bytes | split; [apply be_bytes_range|]].
  pose proof n521_range as Hn.
  apply (int_bytes 66 s); [lia|]. change (8 * 66) with 528.
  assert (2 ^ 521 < 2 ^ 528) by (apply Z.pow_lt_mono_r; lia). lia.
Qed.

(** The 66 bytes of a number s below n: the first is floor(s / 2^520), which is 0 or 1, and
    the other 65 stand for s mod 2^520. *)
Lemma scalar_bytes_parts : forall bb s, Zlength bb = 66 -> bytes_ok bb -> int bb = s ->
  0 <= s < n521 ->
  Znth 0 bb = s / 2 ^ 520 /\ 0 <= Znth 0 bb < 2 /\ int (sublist 1 66 bb) = s mod 2 ^ 520.
Proof.
  intros bb s Hl Hb E Hs. destruct (int66_parts bb Hl Hb) as (E1 & H0 & H1).
  rewrite E in E1. pose proof n521_range as Hn.
  assert (Hq : Znth 0 bb = s / 2 ^ 520)
    by (apply Z.div_unique with (int (sublist 1 66 bb)); lia).
  assert (Hr : int (sublist 1 66 bb) = s mod 2 ^ 520)
    by (apply Z.mod_unique with (Znth 0 bb); lia).
  split; [exact Hq | split; [|exact Hr]].
  change (2 ^ 521) with (2 * 2 ^ 520) in Hn. nia.
Qed.

(** scalar_to_bytes(s) is the 66 bytes of s with the first byte b, which is its top bit, replaced
    by the header byte 16 + 4 b. *)
Lemma scalar_to_bytes_bytes : forall bb s, Zlength bb = 66 -> bytes_ok bb -> int bb = s ->
  0 <= s < n521 ->
  scalar_to_bytes s = (16 + 4 * Znth 0 bb) :: sublist 1 66 bb.
Proof.
  intros bb s Hl Hb E Hs. destruct (scalar_bytes_parts bb s Hl Hb E Hs) as (Eq & _ & Em).
  pose proof n521_range as Hn.
  rewrite scalar_to_bytes_cons by lia. rewrite <- Eq, <- Em. f_equal.
  exact (bytes65_tail bb Hl Hb).
Qed.

(** The array after [seckey66[0] = 16 + (seckey66[0] << 2)]. *)
Lemma seckey_serialize_bytes : forall bb s, Zlength bb = 66 -> bytes_ok bb -> int bb = s ->
  0 <= s < n521 ->
  upd_Znth 0 bb (16 + 4 * Znth 0 bb) = scalar_to_bytes s.
Proof.
  intros bb s Hl Hb E Hs. rewrite upd0_cons by exact Hl. symmetry.
  apply scalar_to_bytes_bytes; assumption.
Qed.

(** ** secp521r1_seckey_parse: scalar_from_bytes_nonzero_checked *)

(** The buffer that the C code makes of the 66 bytes of a secret key: bit 2 of the header
    byte in front of the other 65 bytes. It stands for the number that is the s of
    scalar_from_bytes_checked if the header byte is 16 or 20. *)
Lemma seckey_buf : forall sk, Zlength sk = 66 -> bytes_ok sk ->
  Zlength ((Znth 0 sk / 4) mod 2 :: sublist 1 66 sk) = 66 /\
  bytes_ok ((Znth 0 sk / 4) mod 2 :: sublist 1 66 sk) /\
  int ((Znth 0 sk / 4) mod 2 :: sublist 1 66 sk) =
  2 ^ 520 * ((Znth 0 sk / 4) mod 2) + int (sublist 1 66 sk).
Proof.
  intros sk Hl Hb. apply top_bit_bytes.
  - apply Z.mod_pos_bound. lia.
  - apply Zlength_tail65. exact Hl.
  - apply Forall_sublist. exact Hb.
Qed.

(** PubKey of the document succeeds for 66 bytes exactly if the three tests of the C code
    do: the header byte without its bit 2 is 16, and the number of the buffer is neither 0
    nor n or more. *)
Lemma PubKey_is_some : forall sk, Zlength sk = 66 -> bytes_ok sk ->
  match PubKey sk with Some _ => true | None => false end =
  (Z.land (Znth 0 sk) 251 =? 16) &&
  ((0 <? 2 ^ 520 * ((Znth 0 sk / 4) mod 2) + int (sublist 1 66 sk)) &&
   (2 ^ 520 * ((Znth 0 sk / 4) mod 2) + int (sublist 1 66 sk) <? n521)).
Proof.
  intros sk Hl Hb.
  assert (H0 : 0 <= Znth 0 sk < 256) by exact (@Forall_Znth Z _ _ sk 0 ltac:(lia) Hb).
  pose proof (int_tail65_range sk Hl Hb) as Ht.
  pose proof (Z.mod_pos_bound (Znth 0 sk / 4) 2 ltac:(lia)) as Hm.
  set (v := 2 ^ 520 * ((Znth 0 sk / 4) mod 2) + int (sublist 1 66 sk)).
  assert (Hv : 0 <= v) by (unfold v; lia).
  (* scalar_from_bytes_checked, with the test of the header byte as the C code has it *)
  assert (D : scalar_from_bytes_checked sk =
              if (Z.land (Znth 0 sk) 251 =? 16) && (v <? n521) then Some v else None).
  { rewrite scalar_from_bytes_checked_eq by lia. rewrite (hdr_scalar _ H0). unfold v.
    destruct (Z.eqb_spec (Znth 0 sk) 16) as [E16|N16].
    - rewrite E16. change ((16 - 16) / 4) with 0. change ((16 / 4) mod 2) with 0.
      cbn [negb andb orb].
      destruct (Z.leb_spec n521 (2 ^ 520 * 0 + int (sublist 1 66 sk))),
               (Z.ltb_spec (2 ^ 520 * 0 + int (sublist 1 66 sk)) n521); try lia; reflexivity.
    - destruct (Z.eqb_spec (Znth 0 sk) 20) as [E20|N20]; [|reflexivity].
      rewrite E20. change ((20 - 16) / 4) with 1. change ((20 / 4) mod 2) with 1.
      cbn [negb andb orb].
      destruct (Z.leb_spec n521 (2 ^ 520 * 1 + int (sublist 1 66 sk))),
               (Z.ltb_spec (2 ^ 520 * 1 + int (sublist 1 66 sk)) n521); try lia; reflexivity. }
  rewrite PubKey_unfold. rewrite D.
  destruct (Z.land (Znth 0 sk) 251 =? 16); [|reflexivity]. cbn [andb].
  destruct (Z.ltb_spec v n521); [|rewrite andb_false_r; reflexivity].
  destruct (Z.eqb_spec v 0), (Z.ltb_spec 0 v); try lia; reflexivity.
Qed.

(** ** secp521r1_point_parse_x: the first steps of point_from_bytes *)

(** The buffer that the C code makes of the 66 bytes of a point: the bytes with the header
    byte reduced to its lowest bit. It stands for the X coordinate that point_from_bytes reads. *)
Lemma parse_x_buf : forall bs, Zlength bs = 66 -> bytes_ok bs ->
  Zlength (upd_Znth 0 bs (Znth 0 bs mod 2)) = 66 /\
  bytes_ok (upd_Znth 0 bs (Znth 0 bs mod 2)) /\
  int (upd_Znth 0 bs (Znth 0 bs mod 2)) = enc_x bs.
Proof.
  intros bs Hl Hb. rewrite upd0_cons by exact Hl. apply top_bit_bytes.
  - apply Z.mod_pos_bound. lia.
  - apply Zlength_tail65. exact Hl.
  - apply Forall_sublist. exact Hb.
Qed.

(** ** secp521r1_schnorrsig_serialize: sig_to_bytes(R, s) from point_to_bytes(R) and s *)

(** "bytes(1, int(point_to_bytes(R)[0:1]) + int(scalar_to_bytes(s)[0:1])) || point_to_bytes(R)[1:66]
    || scalar_to_bytes(s)[1:66]" is point_to_bytes(R) with 16 and four times the first byte of the
    66 bytes of s added to its header byte, and then the other 65 bytes of s. *)
Lemma sig_bytes_parts : forall r66 bb s,
  Zlength r66 = 66 -> bytes_ok r66 -> 8 <= Znth 0 r66 <= 11 ->
  Zlength bb = 66 -> bytes_ok bb -> int bb = s -> 0 <= s < n521 ->
  bytes 1 (int (sublist 0 1 r66) + int (sublist 0 1 (scalar_to_bytes s)))
    ++ sublist 1 66 r66 ++ sublist 1 66 (scalar_to_bytes s) =
  upd_Znth 0 r66 (Znth 0 r66 + 16 + 4 * Znth 0 bb) ++ sublist 1 66 bb.
Proof.
  intros r66 bb s Hlr Hbr Hh Hlb Hbb E Hs.
  destruct (scalar_bytes_parts bb s Hlb Hbb E Hs) as (_ & Hq & _).
  rewrite (scalar_to_bytes_bytes bb s Hlb Hbb E Hs).
  rewrite (int_header r66) by lia.
  rewrite int_header by (rewrite Zlength_cons, Zlength_tail65 by exact Hlb; lia).
  rewrite Znth_0_cons, sublist_1_cons.
  rewrite (sublist_same 0 (66 - 1)) by (rewrite ?Zlength_tail65 by exact Hlb; reflexivity).
  rewrite bytes1 by lia. rewrite upd0_cons by exact Hlr.
  cbn [app]. f_equal. lia.
Qed.

(** ** secp521r1_schnorrsig_parse: the parts of a signature of 131 bytes *)

(** The first 66 bytes are an array of 66 bytes with the same first byte. *)
Lemma sig_head : forall sig, Zlength sig = 131 -> bytes_ok sig ->
  Zlength (sublist 0 66 sig) = 66 /\ bytes_ok (sublist 0 66 sig) /\
  Znth 0 (sublist 0 66 sig) = Znth 0 sig.
Proof.
  intros sig Hl Hb. split; [rewrite Zlength_sublist; lia | split].
  - apply Forall_sublist. exact Hb.
  - rewrite Znth_sublist by lia. reflexivity.
Qed.

(** The array after [r66[0] &= 11]: "bytes(1, h & 11) || x[1:66]" for the signature x. *)
Lemma sig_parse_r66 : forall sig, Zlength sig = 131 ->
  upd_Znth 0 (sublist 0 66 sig) (Z.land (Znth 0 sig) 11) = sig_r66 sig.
Proof.
  intros sig Hl. rewrite upd0_cons by (rewrite Zlength_sublist; lia).
  rewrite sublist_sublist by lia. reflexivity.
Qed.

(** For a header byte in the range 24..31, the header byte of that array is the one of a
    point: secp521r1_point_parse_x does not fail for the header byte. *)
Lemma sig_parse_r66_hdr : forall sig, Zlength sig = 131 -> bytes_ok sig ->
  24 <= Znth 0 sig <= 31 ->
  (8 <=? Znth 0 (sig_r66 sig)) && (Znth 0 (sig_r66 sig) <=? 11) = true.
Proof.
  intros sig Hl Hb Hh. destruct (sig_r66_ok sig Hl Hb Hh) as (_ & _ & H).
  apply andb_true_intro. split; apply Z.leb_le; lia.
Qed.

(** The buffer that the C code makes for s: bit 2 of the header byte in front of the last
    65 bytes of the signature. It stands for the s of the signature. *)
Lemma sig_parse_s : forall sig, Zlength sig = 131 -> bytes_ok sig ->
  Zlength ((Znth 0 sig / 4) mod 2 :: sublist 66 131 sig) = 66 /\
  bytes_ok ((Znth 0 sig / 4) mod 2 :: sublist 66 131 sig) /\
  int ((Znth 0 sig / 4) mod 2 :: sublist 66 131 sig) = sig_s sig.
Proof.
  intros sig Hl Hb. apply top_bit_bytes.
  - apply Z.mod_pos_bound. lia.
  - rewrite Zlength_sublist; lia.
  - apply Forall_sublist. exact Hb.
Qed.
