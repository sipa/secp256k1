(** secp521r1_point_serialize and secp521r1_point_parse_x (src/modules/secp521r1/main_impl.h)
    satisfy their specifications: point_to_bytes of the document, and the first steps of
    point_from_bytes. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.conv_base.
Require Import fv521.spec_libc fv521.by_memvals fv521.mem_bytes fv521.spec_schnorr.
Require Import fv521.sb_int fv521.sb_bytes fv521.sb_point fv521.sb_mem.
Require fv521.Schnorr.

(** The encodings stay folded: they are lists that are defined by recursion on a number of
    bytes. *)
#[local] Opaque Schnorr.bytes Schnorr.point_to_bytes.

Definition Gprog : funspecs :=
  [memcpy_memvals_spec; fe_get_b66_spec; fe_is_odd_spec; fe_set_b66_limit_spec].

Lemma body_point_serialize :
  semax_body Vprog Gprog f_secp521r1_point_serialize point_serialize_spec.
Proof.
  start_function.
  unfold ge_rep_m. Intros.
  forward_call (out, offset_val 0 ge, sho, shg, mx, x).
  Intros bs. rename H into Hl, H0 into Hb, H1 into Hv.
  forward_call (offset_val 72 ge, shg, my, y).
  (* out66[0] |= 8 | (odd << 1) *)
  pose proof (is_bytes_Znth bs 0 Hb ltac:(lia)) as H0.
  destruct (point_serialize_bytes bs x y (Z.odd (y mod p521)) Hl Hb Hv eq_refl) as [H01 Hpt].
  unfold bytes_at. rewrite Hl.
  fwd_byte.
  forward.
  rewrite byte_or_8_shl_1 by first [exact H01 | destruct (Z.odd (y mod p521)); lia].
  rewrite (bytes_at_upd0 sho bs _ 66 out Hl ltac:(lia)), Hpt.
  unfold ge_rep_m.
  entailer!.
Qed.

(** The two checks of [px_ok] as the C code makes them: the test of the header byte with a
    mask, and the X coordinate below p. *)
Lemma px_ok_bytes : forall bs, Zlength bs = 66 -> is_bytes bs ->
  px_ok bs = andb (Z.land (Znth 0 bs) 252 =? 8) (enc_x bs <? p521).
Proof.
  intros bs Hl Hb. unfold px_ok.
  rewrite (hdr_point (Znth 0 bs)) by (apply is_bytes_Znth; [exact Hb | lia]). reflexivity.
Qed.

(** The buffer of the C code, which is the bytes with the header byte reduced to its lowest
    bit, stands for the X coordinate [enc_x]. *)
Lemma parse_x_buf_val : forall bs, Zlength bs = 66 -> is_bytes bs ->
  Zlength (upd_Znth 0 bs (Znth 0 bs mod 2)) = 66 /\
  is_bytes (upd_Znth 0 bs (Znth 0 bs mod 2)) /\
  be_val (upd_Znth 0 bs (Znth 0 bs mod 2)) = enc_x bs.
Proof. exact parse_x_buf. Qed.

Lemma body_point_parse_x :
  semax_body Vprog Gprog f_secp521r1_point_parse_x point_parse_x_spec.
Proof.
  start_function.
  rename H into Hl, H0 into Hb.
  pose proof (is_bytes_Znth bs 0 Hb ltac:(lia)) as H0.
  pose proof (px_ok_bytes bs Hl Hb) as Hok.
  unfold bytes_at at 1. rewrite Hl.
  fwd_byte.
  forward_if.
  { (* (in66[0] & 0xFC) != 8 *)
    rewrite byte_and_eq_iff in H by lia.
    replace (Z.land (Znth 0 bs) 252 =? 8) with false in Hok by (symmetry; apply Z.eqb_neq; exact H).
    cbn [andb] in Hok.
    forward.
    rewrite Hok. unfold bytes_at. rewrite Hl.
    entailer!. }
  rewrite byte_and_eq_iff in H by lia.
  replace (Z.land (Znth 0 bs) 252 =? 8) with true in Hok by (symmetry; apply Z.eqb_eq; exact H).
  cbn [andb] in Hok.
  (* memcpy(buf, in66, 66) *)
  rewrite <- (bytes_at_eq shi bs 66 in66 Hl).
  rewrite (uchars_memory_block Tsh 66 v_buf) by lia.
  forward_call memcpy_bytes_sub (v_buf, in66, Tsh, shi, bs).
  { rewrite Hl. entailer!. }
  { rewrite Hl. cancel. }
  (* buf[0] &= 1; *y_odd = (in66[0] >> 1) & 1 *)
  unfold bytes_at. rewrite Hl.
  fwd_byte.
  forward.
  fwd_byte.
  forward.
  rewrite byte_and_1, byte_bit_1 by exact H0.
  change ((Znth 0 bs / 2) mod 2) with (enc_par bs).
  rewrite (bytes_at_upd0 Tsh bs _ 66 v_buf Hl ltac:(lia)).
  destruct (parse_x_buf_val bs Hl Hb) as (Hl' & Hb' & Hx).
  set (bs' := upd_Znth 0 bs (Znth 0 bs mod 2)) in *.
  forward_call (x, v_buf, shx, Tsh, bs').
  sep_apply (bytes_at_data_at_ Tsh bs' v_buf). rewrite Hl'.
  rewrite <- (bytes_at_eq shi bs 66 in66 Hl).
  rewrite Hx.
  destruct (enc_x bs <? p521) eqn:Hlt.
  - forward.
    rewrite Hok.
    entailer!.
  - sep_apply (fe_rep_forget shx 1 true (enc_x bs) x).
    forward.
    rewrite Hok.
    entailer!.
Qed.
