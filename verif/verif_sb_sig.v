(** secp521r1_schnorrsig_serialize and secp521r1_schnorrsig_parse
    (src/modules/secp521r1/main_impl.h) satisfy their specifications: sig_to_bytes of the document,
    and the parts of a signature with the checks of sig_from_bytes that need no square root. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_group fv521.spec_scalar.
Require Import fv521.sc_lemmas fv521.conv_b66_lemmas fv521.conv_base.
Require Import fv521.spec_libc fv521.by_memvals fv521.mem_bytes fv521.spec_schnorr.
Require Import fv521.sb_int fv521.sb_bytes fv521.sb_mem.
Require fv521.Schnorr fv521.sp_enc.

Definition Gprog : funspecs :=
  [memcpy_memvals_spec; point_parse_x_spec; scalar_get_b66_spec; scalar_set_b66_spec].

(** ** secp521r1_schnorrsig_serialize *)

(** [sig_bytes] is point_to_bytes(R) with 16 and four times the first byte of the 66 bytes [bb]
    of s added to its header byte, and then the other 65 bytes of s. The number of [bb] is
    written [Schnorr.int bb], as [scalar_be_bytes] of sb_bytes.v has it for the bytes that
    secp521r1_scalar_get_b66 writes. *)
Lemma sig_bytes_upd : forall r66 bb s,
  Zlength r66 = 66 -> is_bytes r66 -> 8 <= Znth 0 r66 <= 11 ->
  Zlength bb = 66 -> is_bytes bb -> Schnorr.int bb = s -> 0 <= s < n521 ->
  sig_bytes r66 s = upd_Znth 0 r66 (Znth 0 r66 + 16 + 4 * Znth 0 bb) ++ sublist 1 66 bb.
Proof. exact sig_bytes_parts. Qed.

(** ** secp521r1_schnorrsig_parse *)

(** The array that the C code makes of the first 66 bytes of a signature is [sig_r66]. For a
    header byte in the range 24..31 it is 66 bytes. *)
Lemma sig_r66_upd : forall sig, Zlength sig = 131 ->
  upd_Znth 0 (sublist 0 66 sig) (Z.land (Znth 0 sig) 11) = sig_r66 sig.
Proof. exact sig_parse_r66. Qed.

Lemma sig_r66_bytes : forall sig, Zlength sig = 131 -> is_bytes sig -> 24 <= Znth 0 sig <= 31 ->
  Zlength (sig_r66 sig) = 66 /\ is_bytes (sig_r66 sig).
Proof.
  intros sig Hl Hb Hh. destruct (sp_enc.sig_r66_ok sig Hl Hb Hh) as (L & B & _).
  split; [exact L | exact B].
Qed.

(** The buffer that the C code makes of bit 2 of the header byte and the last 65 bytes of a
    signature is 66 bytes, which stand for [sig_s]. *)
Lemma sig_s_buf : forall sig, Zlength sig = 131 -> is_bytes sig ->
  Zlength ((Znth 0 sig / 4) mod 2 :: sublist 66 131 sig) = 66 /\
  is_bytes ((Znth 0 sig / 4) mod 2 :: sublist 66 131 sig) /\
  be_val ((Znth 0 sig / 4) mod 2 :: sublist 66 131 sig) = sig_s sig.
Proof. exact sig_parse_s. Qed.

(** The checks of [sig_ok] in the order of the C code: the test of the header byte with a
    mask, the checks of secp521r1_point_parse_x on [sig_r66], and s below n. *)
Lemma sig_ok_bytes : forall sig, Zlength sig = 131 -> is_bytes sig ->
  sig_ok sig =
  andb (andb (Z.land (Znth 0 sig) 248 =? 24) (px_ok (sig_r66 sig))) (sig_s sig <? n521).
Proof.
  intros sig Hl Hb. unfold sig_ok, px_ok.
  rewrite (hdr_sig (Znth 0 sig)) by (apply is_bytes_Znth; [exact Hb | lia]).
  destruct (Z.leb_spec 24 (Znth 0 sig)) as [H24|]; [|reflexivity].
  destruct (Z.leb_spec (Znth 0 sig) 31) as [H31|]; [|reflexivity].
  pose proof (sig_parse_r66_hdr sig Hl Hb (conj H24 H31)) as E.
  change (andb (8 <=? Znth 0 (sig_r66 sig)) (Znth 0 (sig_r66 sig) <=? 11) = true) in E.
  rewrite E. reflexivity.
Qed.

(** The encodings stay folded: they are lists that are defined by recursion on a number of
    bytes. *)
#[local] Opaque Schnorr.bytes Schnorr.scalar_to_bytes sig_bytes.

Lemma body_schnorrsig_serialize :
  semax_body Vprog Gprog f_secp521r1_schnorrsig_serialize schnorrsig_serialize_spec.
Proof.
  start_function.
  rename H into Hl, H0 into Hb, H1 into Hh.
  pose proof (is_bytes_Znth r66 0 Hb ltac:(lia)) as H0.
  assert_PROP (0 <= s < n521) as Hs by entailer!.
  forward_call (v_buf, sp, Tsh, shs, s).
  (* The 66 bytes of s, as a list [bb] of which only its length, its range and its number
     are known: with [be_bytes 66 s], which is defined by recursion on the number 66, in the
     precondition, forward_call does not come back. The list is generalized, and not
     forgotten with [forget]: that tactic keeps [bb := be_bytes 66 s] in the proof term,
     and where a hypothesis about [bb] is used in a form that is convertible and not
     identical ([be_val bb] for [Schnorr.int bb]), Qed computes with the 66 bytes and does
     not come back either. *)
  destruct (scalar_be_bytes s Hs) as (Hlb & Hbb & Hvb).
  revert Hlb Hbb Hvb. generalize (be_bytes 66 s). intros bb Hlb Hbb Hvb.
  destruct (scalar_bytes_parts bb s Hlb Hbb Hvb Hs) as (_ & Hb01 & _).
  pose proof (is_bytes_Znth bb 0 Hbb ltac:(lia)) as H1.
  (* memcpy(sig131, r66, 66) *)
  rewrite (uchars_memory_block sho 131 sig131) by lia.
  change (memory_block sho 131 sig131) with (memory_block sho (66 + 65) sig131).
  rewrite (memory_block_split_at sho 66 65 sig131) by lia.
  Intros.
  forward_call memcpy_bytes_sub (sig131, r, sho, shr, r66).
  { rewrite Hl. entailer!. }
  { rewrite Hl. cancel. }
  (* sig131[0] |= 16 | (buf[0] << 2) *)
  rewrite (bytes_at_eq sho r66 66 sig131 Hl), (bytes_at_eq Tsh bb 66 v_buf Hlb).
  fwd_byte. fwd_byte.
  forward.
  rewrite byte_or_16_shl_2 by lia.
  rewrite (bytes_at_upd0 sho r66 _ 66 sig131 Hl ltac:(lia)).
  (* memcpy(sig131 + 66, buf + 1, 65) *)
  rewrite <- (bytes_at_eq Tsh bb 66 v_buf Hlb).
  rewrite (bytes_at_split Tsh bb 1 v_buf) by lia. rewrite Hlb.
  pose proof (Zlength_tail65 bb Hlb) as Hl65.
  forward_call memcpy_bytes_sub
    (offset_val 66 sig131, offset_val 1 v_buf, sho, Tsh, sublist 1 66 bb).
  { rewrite Hl65. entailer!. }
  { rewrite Hl65. cancel. }
  { apply is_bytes_sublist. exact Hbb. }
  (* The two parts of sig131 are the signature; the local array is memory again. *)
  sep_apply (bytes_at_cat sho (upd_Znth 0 r66 (Znth 0 r66 + 16 + 4 * Znth 0 bb))
               (sublist 1 66 bb) 66 sig131 (Zlength_upd0 r66 _ Hl)).
  rewrite <- (sig_bytes_upd r66 bb s Hl Hb Hh Hlb Hbb Hvb Hs).
  sep_apply (bytes_at_cat Tsh (sublist 0 1 bb) (sublist 1 66 bb) 1 v_buf
               ltac:(rewrite Zlength_sublist; lia)).
  sep_apply (bytes_at_data_at_ Tsh (sublist 0 1 bb ++ sublist 1 66 bb) v_buf).
  rewrite Zlength_app, !Zlength_sublist by lia. change (1 - 0 + (66 - 1)) with 66.
  entailer!.
Qed.

Lemma body_schnorrsig_parse :
  semax_body Vprog Gprog f_secp521r1_schnorrsig_parse schnorrsig_parse_spec.
Proof.
  start_function.
  rename H into Hl, H0 into Hb.
  pose proof (is_bytes_Znth sig 0 Hb ltac:(lia)) as H0.
  destruct (sig_head sig Hl Hb) as (Hl66 & Hb66 & Hz).
  pose proof (sig_ok_bytes sig Hl Hb) as Hok.
  rewrite (bytes_at_eq shi sig 131 sig131 Hl).
  fwd_byte.
  forward_if.
  { (* (sig131[0] & 0xF8) != 24 *)
    rewrite byte_and_eq_iff in H by lia.
    replace (Z.land (Znth 0 sig) 248 =? 24) with false in Hok
      by (symmetry; apply Z.eqb_neq; exact H).
    cbn [andb] in Hok.
    forward.
    rewrite Hok, (bytes_at_eq shi sig 131 sig131 Hl).
    entailer!. }
  rewrite byte_and_eq_iff in H by lia.
  assert (Hh : 24 <= Znth 0 sig <= 31).
  { apply Z.eqb_eq in H. rewrite (hdr_sig _ H0) in H. apply andb_prop in H.
    destruct H as [Ha Hc]. apply Z.leb_le in Ha, Hc. lia. }
  replace (Z.land (Znth 0 sig) 248 =? 24) with true in Hok
    by (symmetry; apply Z.eqb_eq; exact H).
  cbn [andb] in Hok.
  (* memcpy(r66, sig131, 66) *)
  rewrite <- (bytes_at_eq shi sig 131 sig131 Hl).
  rewrite (bytes_at_split shi sig 66 sig131) by lia. rewrite Hl.
  rewrite (uchars_memory_block sho 66 r66) by lia.
  forward_call memcpy_bytes_sub (r66, sig131, sho, shi, sublist 0 66 sig).
  { rewrite Hl66. entailer!. }
  { rewrite Hl66. cancel. }
  (* r66[0] &= 11 *)
  rewrite (bytes_at_eq sho (sublist 0 66 sig) 66 r66 Hl66).
  assert (H1 : 0 <= Znth 0 (sublist 0 66 sig) < 256) by (rewrite Hz; exact H0).
  fwd_byte.
  forward.
  rewrite Hz, byte_and_mask by lia.
  rewrite (bytes_at_upd0 sho (sublist 0 66 sig) _ 66 r66 Hl66 ltac:(lia)).
  rewrite (sig_r66_upd sig Hl).
  destruct (sig_r66_bytes sig Hl Hb Hh) as (Hlr & Hbr).
  (* secp521r1_point_parse_x(rx, ry_odd, r66) *)
  forward_call (rx, ry_odd, r66, shx, shy, sho, sig_r66 sig).
  destruct (px_ok (sig_r66 sig)) eqn:Hpx; cbn [andb] in Hok.
  2: { (* the X coordinate is not below p *)
    forward_if;
      [|match goal with H : Int.repr 0 <> Int.zero |- _ => exfalso; apply H; reflexivity end].
    sep_apply (bytes_at_data_at_ sho (sig_r66 sig) r66). rewrite Hlr.
    forward.
    rewrite Hok, (bytes_at_split shi sig 66 sig131) by lia. rewrite Hl.
    entailer!. }
  forward_if; [discriminate|].
  Intros.
  (* buf[0] = (sig131[0] >> 2) & 1 *)
  rewrite (bytes_at_eq shi (sublist 0 66 sig) 66 sig131 Hl66).
  fwd_byte.
  forward.
  rewrite Hz, byte_bit_2 by exact H0.
  sep_apply (uchars66_first Tsh ((Znth 0 sig / 4) mod 2) v_buf).
  rewrite <- (bytes_at_eq shi (sublist 0 66 sig) 66 sig131 Hl66).
  (* memcpy(buf + 1, sig131 + 66, 65) *)
  assert (Hl65 : Zlength (sublist 66 131 sig) = 65) by (rewrite Zlength_sublist; lia).
  forward_call memcpy_bytes_sub
    (offset_val 1 v_buf, offset_val 66 sig131, Tsh, shi, sublist 66 131 sig).
  { rewrite Hl65. entailer!. }
  { rewrite Hl65. cancel. }
  { apply is_bytes_sublist. exact Hb. }
  sep_apply (bytes_at_cat Tsh [(Znth 0 sig / 4) mod 2] (sublist 66 131 sig) 1 v_buf eq_refl).
  change ([(Znth 0 sig / 4) mod 2] ++ sublist 66 131 sig)
    with ((Znth 0 sig / 4) mod 2 :: sublist 66 131 sig).
  destruct (sig_s_buf sig Hl Hb) as (Hls & Hbs & Hsv).
  set (sb := (Znth 0 sig / 4) mod 2 :: sublist 66 131 sig) in *.
  (* secp521r1_scalar_set_b66(s, buf, &overflow) *)
  forward_call (sp, v_buf, v_overflow, shs, Tsh, Tsh, sb, true, gv).
  rewrite Hsv.
  sep_apply (bytes_at_data_at_ Tsh sb v_buf). rewrite Hls.
  (* return !overflow *)
  destruct (n521 <=? sig_s sig) eqn:Hov.
  - (* s is not below n *)
    replace (sig_s sig <? n521) with false in Hok
      by (symmetry; apply Z.ltb_ge; apply Z.leb_le; exact Hov).
    forward.
    sep_apply (bytes_at_data_at_ sho (sig_r66 sig) r66). rewrite Hlr.
    sep_apply (fe_rep_forget shx 1 true (enc_x (sig_r66 sig)) rx).
    sep_apply (scalar_rep_data_at_ shs (sig_s sig mod n521) sp).
    forward.
    rewrite Hok, (bytes_at_split shi sig 66 sig131) by lia. rewrite Hl.
    entailer!.
  - replace (sig_s sig <? n521) with true in Hok
      by (symmetry; apply Z.ltb_lt; apply Z.leb_gt; exact Hov).
    assert (Hs0 : 0 <= sig_s sig).
    { rewrite <- Hsv. apply be_val_range. exact Hbs. }
    rewrite (Z.mod_small (sig_s sig) n521) by (apply Z.leb_gt in Hov; lia).
    forward.
    forward.
    rewrite Hok, (bytes_at_split shi sig 66 sig131) by lia. rewrite Hl.
    entailer!.
Qed.
