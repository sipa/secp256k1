(** secp521r1_seckey_parse and secp521r1_seckey_serialize (src/modules/secp521r1/main_impl.h)
    satisfy their specifications: scalar_from_bytes_nonzero_checked of the document, and
    scalar_to_bytes. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_scalar.
Require Import fv521.sc_lemmas fv521.conv_b66_lemmas fv521.conv_base.
Require Import fv521.spec_libc fv521.by_memvals fv521.mem_bytes fv521.cl_spec.
Require Import fv521.spec_schnorr.
Require Import fv521.sb_int fv521.sb_bytes fv521.sb_mem.
Require fv521.Schnorr.

Definition Gprog : funspecs :=
  [memcpy_memvals_spec; scalar_get_b66_spec; scalar_set_b66_seckey_spec;
   memclear_explicit_spec].

(** ** secp521r1_seckey_parse *)

(** The buffer that the C code makes of bit 2 of the header byte and the other 65 bytes of a
    secret key is 66 bytes, which stand for [seckey_val]. *)
Lemma seckey_buf_val : forall sk, Zlength sk = 66 -> is_bytes sk ->
  Zlength ((Znth 0 sk / 4) mod 2 :: sublist 1 66 sk) = 66 /\
  is_bytes ((Znth 0 sk / 4) mod 2 :: sublist 1 66 sk) /\
  be_val ((Znth 0 sk / 4) mod 2 :: sublist 1 66 sk) = seckey_val sk.
Proof. exact seckey_buf. Qed.

(** PubKey of the document succeeds exactly if the tests of the C code do: the test of the
    header byte with a mask, and the test of secp521r1_scalar_set_b66_seckey on the number
    of the buffer. *)
Lemma PubKey_tests : forall sk, Zlength sk = 66 -> is_bytes sk ->
  is_some (Schnorr.PubKey sk) =
  andb (Z.land (Znth 0 sk) 251 =? 16) (andb (0 <? seckey_val sk) (seckey_val sk <? n521)).
Proof. exact PubKey_is_some. Qed.

(** The encodings stay folded: they are lists that are defined by recursion on a number of
    bytes. PubKey, which has one in it, stays folded too. *)
#[local] Opaque Schnorr.bytes Schnorr.scalar_to_bytes Schnorr.PubKey.

Lemma body_seckey_parse :
  semax_body Vprog Gprog f_secp521r1_seckey_parse seckey_parse_spec.
Proof.
  start_function.
  rename H into Hl, H0 into Hb.
  pose proof (is_bytes_Znth sk 0 Hb ltac:(lia)) as H0.
  (* ret = (seckey66[0] & 0xFB) == 16 *)
  rewrite (bytes_at_eq shk sk 66 seckey Hl).
  fwd_byte.
  forward.
  rewrite byte_and_eq by lia.
  (* buf[0] = (seckey66[0] >> 2) & 1 *)
  fwd_byte.
  forward.
  rewrite byte_bit_2 by exact H0.
  sep_apply (uchars66_first Tsh ((Znth 0 sk / 4) mod 2) v_buf).
  (* memcpy(buf + 1, seckey66 + 1, 65) *)
  rewrite <- (bytes_at_eq shk sk 66 seckey Hl).
  rewrite (bytes_at_split shk sk 1 seckey) by lia. rewrite Hl.
  pose proof (Zlength_tail65 sk Hl) as Hl65.
  forward_call memcpy_bytes_sub
    (offset_val 1 v_buf, offset_val 1 seckey, Tsh, shk, sublist 1 66 sk).
  { rewrite Hl65. entailer!. }
  { rewrite Hl65. cancel. }
  { apply is_bytes_sublist. exact Hb. }
  sep_apply (bytes_at_cat Tsh [(Znth 0 sk / 4) mod 2] (sublist 1 66 sk) 1 v_buf eq_refl).
  change ([(Znth 0 sk / 4) mod 2] ++ sublist 1 66 sk)
    with ((Znth 0 sk / 4) mod 2 :: sublist 1 66 sk).
  destruct (seckey_buf_val sk Hl Hb) as (Hlb & Hbb & Hv).
  set (buf := (Znth 0 sk / 4) mod 2 :: sublist 1 66 sk) in *.
  (* ret &= secp521r1_scalar_set_b66_seckey(r, buf) *)
  forward_call (r, v_buf, shr, Tsh, buf, gv).
  forward.
  rewrite bool_and, Hv.
  (* secp256k1_memclear_explicit(buf, sizeof(buf)) *)
  sep_apply (bytes_at_memory_block Tsh buf v_buf). rewrite Hlb.
  forward_call (v_buf, 66, Tsh).
  rewrite <- (uchars_memory_block Tsh 66 v_buf) by lia.
  forward.
  rewrite <- (PubKey_tests sk Hl Hb), (bytes_at_split shk sk 1 seckey) by lia. rewrite Hl.
  entailer!.
Qed.

(** ** secp521r1_seckey_serialize *)

Lemma body_seckey_serialize :
  semax_body Vprog Gprog f_secp521r1_seckey_serialize seckey_serialize_spec.
Proof.
  start_function.
  assert_PROP (0 <= d < n521) as Hd by entailer!.
  forward_call (seckey, sk, sho, shs, d).
  (* The 66 bytes of d, as a list [bb] of which only its length, its range and its number
     are known: [be_bytes 66 d] is defined by recursion on the number 66. (The list is
     generalized, and not forgotten with [forget], which keeps [bb := be_bytes 66 d] in the
     proof term for Qed to compute with.) *)
  destruct (scalar_be_bytes d Hd) as (Hlb & Hbb & Hvb).
  revert Hlb Hbb Hvb. generalize (be_bytes 66 d). intros bb Hlb Hbb Hvb.
  pose proof (seckey_serialize_bytes bb d Hlb Hbb Hvb Hd) as Henc.
  destruct (scalar_bytes_parts bb d Hlb Hbb Hvb Hd) as (_ & Hb01 & _).
  pose proof (is_bytes_Znth bb 0 Hbb ltac:(lia)) as H1.
  (* seckey66[0] = 16 + (seckey66[0] << 2) *)
  rewrite (bytes_at_eq sho bb 66 seckey Hlb).
  fwd_byte.
  forward.
  { (* the addition does not overflow *)
    entailer!. rewrite byte_shl_2_signed by lia. rep_lia. }
  rewrite byte_add_16_shl_2 by exact Hb01.
  rewrite (bytes_at_upd0 sho bb _ 66 seckey Hlb ltac:(lia)), Henc.
  entailer!.
Qed.
