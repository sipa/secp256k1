(** Specifications of the SHA256 functions (src/hash.h, src/hash_impl.h) and of
    secp256k1_read_be32 and secp256k1_write_be32 (src/util.h).

    SHA256 itself is [sha256] of Sha256.v, the function of FIPS 180-4 on byte arrays. A
    secp256k1_sha256 object is described by the bytes that were written to it so far
    ([sha256_at]); secp256k1_sha256_finalize gives the digest of these bytes.

    The functions that hash take a secp256k1_hash_ctx, which has a pointer to the function that
    does the compression of blocks. [hash_ctx_at] says that this pointer is to a function that
    satisfies [sha256_compression_funspec], whatever function it is; the function of the
    library, secp256k1_sha256_transform, is proved to satisfy it. *)
Require Import fv521.base fv521.spec_fe fv521.Sha256.
Require Import fv521.conv_b66_lemmas.
Require Export fv521.sha_buffer.

Definition t_sha256 : type := Tstruct _secp256k1_sha256 noattr.
Definition t_hash_ctx : type := Tstruct _secp256k1_hash_ctx noattr.

(** [is_word32 x]: [x] is the value of a uint32_t. *)
Definition is_word32 (x : Z) : Prop := 0 <= x < 2 ^ 32.

(** An array of uint32_t with the values [ws]. *)
Definition u32s (ws : list Z) : list val := map Vint (map Int.repr ws).

(** ** Byte arrays that can be empty *)

(** The byte array [bs] at [p], where [p] can be any value, also a null pointer, if the array is
    empty: secp256k1_sha256_write does not use its argument [data] when [len] is 0, and callers
    pass a null pointer for an empty message. *)
Definition bytes_at0 (sh : share) (bs : list Z) (p : val) : mpred :=
  if Zlength bs =? 0 then emp else bytes_at sh bs p.

Lemma bytes_at0_nil : forall sh p, bytes_at0 sh [] p = emp.
Proof. reflexivity. Qed.

(** For an array that is not empty the two predicates are the same. *)
Lemma bytes_at0_eq : forall sh bs p, Zlength bs <> 0 -> bytes_at0 sh bs p = bytes_at sh bs p.
Proof.
  intros sh bs p H. unfold bytes_at0.
  destruct (Zlength bs =? 0) eqn:E; [apply Z.eqb_eq in E; contradiction | reflexivity].
Qed.

Lemma bytes_at0_bytes_at : forall sh bs p, Zlength bs <> 0 ->
  bytes_at0 sh bs p |-- bytes_at sh bs p.
Proof. intros. rewrite bytes_at0_eq by assumption. apply derives_refl. Qed.

(** An array at a pointer is in particular an array that can be empty. *)
Lemma bytes_at_bytes_at0 : forall sh bs p, bytes_at sh bs p |-- bytes_at0 sh bs p.
Proof.
  intros sh bs p. unfold bytes_at0.
  destruct (Zlength bs =? 0) eqn:E; [|apply derives_refl].
  apply Z.eqb_eq in E. unfold bytes_at. rewrite E.
  destruct bs; [|rewrite Zlength_cons in E; pose proof (Zlength_nonneg bs); lia].
  cbn [map]. assert_PROP (isptr p) as Hp by entailer!.
  rewrite data_at_zero_array_eq by (reflexivity || assumption).
  apply derives_refl.
Qed.

(** ** The secp256k1_sha256 object *)

(** The secp256k1_sha256 object at [p] is in the state that secp256k1_sha256_initialize followed
    by writes of, in total, the bytes [data] leaves: the eight words are the hash value after
    the complete blocks of [data] ([sha256_blocks] ignores what follows the last complete
    block), the buffer starts with the bytes after them ([sha256_buffered] of sha_buffer.v), and
    the counter is the number of bytes.
    The rest of the buffer is arbitrary and can be uninitialized. *)
Definition sha256_at (sh : share) (data : list Z) (p : val) : mpred :=
  EX rest : list val,
  !! (is_bytes data /\ Zlength rest = 64 - Zlength data mod 64) &&
  data_at sh t_sha256
    (u32s (sha256_blocks sha256_H0 data),
     (map Vint (map Int.repr (sha256_buffered data)) ++ rest,
      Vlong (Int64.repr (Zlength data)))) p.

Lemma sha256_at_data_at_ : forall sh data p, sha256_at sh data p |-- data_at_ sh t_sha256 p.
Proof. intros. unfold sha256_at. Intros rest. cancel. Qed.

Lemma sha256_at_local_facts : forall sh data p,
  sha256_at sh data p |-- !! (isptr p /\ is_bytes data).
Proof. intros. unfold sha256_at. Intros rest. entailer!. Qed.
#[export] Hint Resolve sha256_at_local_facts : saturate_local.

Lemma sha256_at_valid_pointer : forall sh data p,
  sepalg.nonidentity sh -> sha256_at sh data p |-- valid_pointer p.
Proof. intros. unfold sha256_at. Intros rest. auto with valid_pointer. Qed.
#[export] Hint Resolve sha256_at_valid_pointer : valid_pointer.

(** ** The compression function *)

(** What a function of the type secp256k1_sha256_compression_function has to do
    (include/secp256k1.h: it "processes one or more contiguous 64-byte message blocks and updates
    the internal SHA256 state accordingly"): the eight words at [state] are replaced by the hash
    value after the [n] blocks of 64 bytes at [blocks64], one after the other. *)
Definition sha256_compression_funspec : funspec :=
 WITH state : val, blocks64 : val, shs : share, shb : share, H : list Z, bs : list Z, n : Z
 PRE [ tptr tuint, tptr tuchar, tulong ]
   PROP (writable_share shs; readable_share shb; Zlength H = 8; Forall is_word32 H;
         is_bytes bs; (Zlength bs = 64 * n)%Z; 1 <= n)
   PARAMS (state; blocks64; Vlong (Int64.repr n))
   SEP (data_at shs (tarray tuint 8) (u32s H) state; bytes_at shb bs blocks64)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (data_at shs (tarray tuint 8) (u32s (sha256_blocks H bs)) state;
        bytes_at shb bs blocks64).

(** The compression function of the library. *)
Definition sha256_transform_spec := (_secp256k1_sha256_transform, sha256_compression_funspec).

(** One block. *)
Definition sha256_transform_impl_spec :=
 DECLARE _secp256k1_sha256_transform_impl
 WITH s : val, buf : val, shs : share, shb : share, H : list Z, block : list Z
 PRE [ tptr tuint, tptr tuchar ]
   PROP (writable_share shs; readable_share shb; Zlength H = 8; Forall is_word32 H;
         is_bytes block; Zlength block = 64)
   PARAMS (s; buf)
   SEP (data_at shs (tarray tuint 8) (u32s H) s; bytes_at shb block buf)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (data_at shs (tarray tuint 8) (u32s (sha256_compress H block)) s;
        bytes_at shb block buf).

(** ** The hash context *)

(** A secp256k1_hash_ctx at [p]: its field fn_sha256_compression is a pointer to a function that
    satisfies [sha256_compression_funspec]. The functions below give it back as it was, so a
    caller can use it for any number of calls. *)
Definition hash_ctx_at (sh : share) (p : val) : mpred :=
  EX f : val, data_at sh t_hash_ctx f p * func_ptr' sha256_compression_funspec f.

(** How to get it: from the object and the fact that its pointer is to such a function. *)
Lemma hash_ctx_at_intro : forall sh f p,
  data_at sh t_hash_ctx f p * func_ptr' sha256_compression_funspec f |-- hash_ctx_at sh p.
Proof. intros. unfold hash_ctx_at. Exists f. apply derives_refl. Qed.

Lemma hash_ctx_at_isptr : forall sh p, hash_ctx_at sh p |-- !! isptr p.
Proof. intros. unfold hash_ctx_at. Intros f. entailer!. Qed.
#[export] Hint Resolve hash_ctx_at_isptr : saturate_local.

Lemma hash_ctx_at_valid_pointer : forall sh p,
  sepalg.nonidentity sh -> hash_ctx_at sh p |-- valid_pointer p.
Proof.
  intros. unfold hash_ctx_at. Intros f.
  sep_apply (func_ptr'_emp sha256_compression_funspec f). auto with valid_pointer.
Qed.
#[export] Hint Resolve hash_ctx_at_valid_pointer : valid_pointer.

(** ** Constants *)

(** The global constants that the hash functions read: the array [pad] of
    secp256k1_sha256_finalize, which is the byte 0x80 and 63 zero bytes. *)
Definition sha256_pad_bytes : list Z := 0x80 :: Zrepeat 0 63.

Definition hash_consts (gv : globals) : mpred :=
  data_at Ers (tarray tuchar 64) (map Vint (map Int.repr sha256_pad_bytes)) (gv _pad).

(** ** Big-endian words (util.h) *)

(** The 32-bit integer that four bytes stand for, most significant byte first. *)
Definition read_be32_spec :=
 DECLARE _secp256k1_read_be32
 WITH p : val, sh : share, bs : list Z
 PRE [ tptr tuchar ]
   PROP (readable_share sh; Zlength bs = 4; is_bytes bs)
   PARAMS (p)
   SEP (bytes_at sh bs p)
 POST [ tuint ]
   PROP () RETURN (Vint (Int.repr (be_val bs)))
   SEP (bytes_at sh bs p).

Definition write_be32_spec :=
 DECLARE _secp256k1_write_be32
 WITH p : val, sh : share, x : Z
 PRE [ tptr tuchar, tuint ]
   PROP (writable_share sh; is_word32 x)
   PARAMS (p; Vint (Int.repr x))
   SEP (data_at_ sh (tarray tuchar 4) p)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (bytes_at sh (be_bytes 4 x) p).

(** ** SHA256 (hash.h) *)

Definition sha256_initialize_spec :=
 DECLARE _secp256k1_sha256_initialize
 WITH hash : val, shh : share
 PRE [ tptr t_sha256 ]
   PROP (writable_share shh) PARAMS (hash) SEP (data_at_ shh t_sha256 hash)
 POST [ tvoid ]
   PROP () RETURN () SEP (sha256_at shh [] hash).

(** The object for a state that was computed before: it is afterwards as if [data], a whole
    number of blocks, had been written to it, if [state] holds the eight words of the state
    after these blocks and [bytes] is their length (the function checks with VERIFY_CHECK
    that this is a multiple of 64). *)
Definition sha256_initialize_midstate_spec :=
 DECLARE _secp256k1_sha256_initialize_midstate
 WITH hash : val, state : val, shh : share, shs : share, data : list Z
 PRE [ tptr t_sha256, tulong, tptr tuint ]
   PROP (writable_share shh; readable_share shs; is_bytes data; Zlength data mod 64 = 0)
   PARAMS (hash; Vlong (Int64.repr (Zlength data)); state)
   SEP (data_at_ shh t_sha256 hash;
        data_at shs (tarray tuint 8) (u32s (sha256_blocks sha256_H0 data)) state)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (sha256_at shh data hash;
        data_at shs (tarray tuint 8) (u32s (sha256_blocks sha256_H0 data)) state).

(** Appends the bytes [bs] to what was written so far. [data] can be any value if there are no
    bytes. The counter of the bytes, a 64-bit integer, does not overflow (the function checks
    this with VERIFY_CHECK); secp256k1_sha256_finalize is what asks for less than 2^61 bytes,
    which is what SHA256 is defined for, and it writes up to 72 bytes itself before that. *)
Definition sha256_write_spec :=
 DECLARE _secp256k1_sha256_write
 WITH hash_ctx : val, hash : val, data : val, shc : share, shh : share, shd : share,
      old : list Z, bs : list Z
 PRE [ tptr t_hash_ctx, tptr t_sha256, tptr tuchar, tulong ]
   PROP (readable_share shc; writable_share shh; readable_share shd; is_bytes bs;
         (Zlength old + Zlength bs < 2 ^ 64)%Z)
   PARAMS (hash_ctx; hash; data; Vlong (Int64.repr (Zlength bs)))
   SEP (hash_ctx_at shc hash_ctx; sha256_at shh old hash; bytes_at0 shd bs data)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (hash_ctx_at shc hash_ctx; sha256_at shh (old ++ bs) hash; bytes_at0 shd bs data).

(** Writes the digest of the bytes that were written. The object cannot be used afterwards
    without another secp256k1_sha256_initialize. *)
Definition sha256_finalize_spec :=
 DECLARE _secp256k1_sha256_finalize
 WITH hash_ctx : val, hash : val, out32 : val, shc : share, shh : share, sho : share,
      data : list Z, gv : globals
 PRE [ tptr t_hash_ctx, tptr t_sha256, tptr tuchar ]
   PROP (readable_share shc; writable_share shh; writable_share sho; Zlength data < 2 ^ 61)
   PARAMS (hash_ctx; hash; out32) GLOBALS (gv)
   SEP (hash_ctx_at shc hash_ctx; sha256_at shh data hash;
        data_at_ sho (tarray tuchar 32) out32; hash_consts gv)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (hash_ctx_at shc hash_ctx; data_at_ shh t_sha256 hash;
        bytes_at sho (sha256 data) out32; hash_consts gv).

(** "Initializes a sha256 struct and writes the 64 byte string SHA256(tag)||SHA256(tag) into
    it." [tagp] can be any value if the tag is empty. *)
Definition sha256_initialize_tagged_spec :=
 DECLARE _secp256k1_sha256_initialize_tagged
 WITH hash_ctx : val, hash : val, tagp : val, shc : share, shh : share, sht : share,
      tag : list Z, gv : globals
 PRE [ tptr t_hash_ctx, tptr t_sha256, tptr tuchar, tulong ]
   PROP (readable_share shc; writable_share shh; readable_share sht; is_bytes tag;
         Zlength tag < 2 ^ 61)
   PARAMS (hash_ctx; hash; tagp; Vlong (Int64.repr (Zlength tag))) GLOBALS (gv)
   SEP (hash_ctx_at shc hash_ctx; data_at_ shh t_sha256 hash; bytes_at0 sht tag tagp;
        hash_consts gv)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (hash_ctx_at shc hash_ctx; sha256_at shh (sha256 tag ++ sha256 tag) hash;
        bytes_at0 sht tag tagp; hash_consts gv).

(** The function may write to the object, and nothing is said about what it holds afterwards
    (see cl_spec.v). *)
Definition sha256_clear_spec :=
 DECLARE _secp256k1_sha256_clear
 WITH hash : val, shh : share
 PRE [ tptr t_sha256 ]
   PROP (writable_share shh) PARAMS (hash) SEP (data_at_ shh t_sha256 hash)
 POST [ tvoid ]
   PROP () RETURN () SEP (data_at_ shh t_sha256 hash).

Definition hash_specs : funspecs :=
  [read_be32_spec; write_be32_spec; sha256_transform_impl_spec; sha256_transform_spec;
   sha256_initialize_spec; sha256_initialize_midstate_spec; sha256_write_spec;
   sha256_finalize_spec; sha256_initialize_tagged_spec; sha256_clear_spec].
