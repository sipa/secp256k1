(** Specifications of the functions of src/modules/secp521r1/main_impl.h: public keys,
    keypairs and Schnorr signatures (include/secp256k1_secp521r1.h).

    The functions of the interface are specified with the algorithms of the BIP draft
    "Schnorr Signatures for secp521r1" (the document) as Schnorr.v has them, for the SHA256
    of Sha256.v:

    - secp521r1_ec_seckey_verify returns whether PubKey succeeds;
    - secp521r1_keypair_create, secp521r1_keypair_pub and secp521r1_ec_pubkey_serialize
      together compute PubKey;
    - secp521r1_ec_pubkey_parse computes point_from_bytes, and secp521r1_ec_pubkey_serialize
      point_to_bytes;
    - secp521r1_keypair_sec gives scalar_to_bytes(d);
    - secp521r1_schnorrsig_sign computes Sign;
    - secp521r1_schnorrsig_verify computes Verify, for the public key that
      secp521r1_ec_pubkey_parse made of pk.

    The names of Schnorr.v and Sha256.v are written with the name of their file here
    ([Schnorr.Verify], [Sha256.sha256]): [Schnorr.int] is not the type [int] of CompCert.

    The specifications are for valid arguments: pointers that are not NULL (other than the
    two that the header allows to be NULL), a context of the library (for
    secp521r1_keypair_create and secp521r1_schnorrsig_sign one that is not
    secp256k1_context_static: its generator multiplication context is built), public key and
    keypair objects that the functions of the library have filled in, and for
    secp521r1_schnorrsig_sign a message of fewer than 2^32 - 132 bytes. For such arguments the
    argument checks of the C code (ARG_CHECK) never fail, and the illegal-argument callback is
    not called. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.fe_lemmas fv521.spec_group.
Require Import fv521.spec_scalar fv521.by_spec fv521.spec_ecmult.
Require Import fv521.spec_hash fv521.spec_ecmult_gen fv521.mem_bytes.
Require Export fv521.curve fv521.Ecm.
Require fv521.Sha256 fv521.Schnorr.
From Stdlib Require String.

Local Open Scope Z_scope.

(** * Mathematics *)

(** [true] for [Some _]. *)
Definition is_some {A : Type} (o : option A) : bool :=
  match o with Some _ => true | None => false end.

(** The value of an optional argument: [dflt] if it is absent. *)
Definition opt_list (o : option (list Z)) (dflt : list Z) : list Z :=
  match o with Some l => l | None => dflt end.

(** An optional argument, if present, is [n] bytes. *)
Definition opt_len (o : option (list Z)) (n : Z) : Prop :=
  match o with Some l => Zlength l = n /\ Forall (fun b => 0 <= b < 256) l | None => True end.

(** The tags, as bytes. *)
Definition tag_aux : list Z := Schnorr.utf8 "secp521r1-schnorr/aux"%string.
Definition tag_nonce : list Z := Schnorr.utf8 "secp521r1-schnorr/nonce"%string.
Definition tag_challenge : list Z := Schnorr.utf8 "secp521r1-schnorr/challenge"%string.

(** The C code does not hash the tags. It has the SHA256 states after the first block of the
    three tagged hashes, the 64 bytes SHA256(tag) || SHA256(tag), as constants: the arrays
    midstate_aux, midstate_nonce and midstate_challenge of main_impl.h. These are their
    values, and they are these states ([midstate_aux_eq] and the two lemmas after it, which
    compute SHA256 as Sha256.v defines it). *)
Definition midstate_aux : list Z :=
  [0x824dede1; 0x9f3353d1; 0x1500ffd9; 0x14b00ed8; 0x430138a1; 0x7d3e6128; 0x83914cb7; 0xb6e1a997].
Definition midstate_nonce : list Z :=
  [0x04c6f763; 0x959e1aeb; 0x9dc34240; 0x21a2f1ef; 0xd48b9f8c; 0x96d03ff2; 0x0ef3d270; 0x02291f28].
Definition midstate_challenge : list Z :=
  [0x852e172a; 0x95774b7a; 0xca729fec; 0x0ce062d7; 0x9adb2e49; 0x73bb1cab; 0xfb11f478; 0xa54fee22].

Lemma midstate_aux_eq :
  Sha256.sha256_blocks Sha256.sha256_H0 (Sha256.sha256 tag_aux ++ Sha256.sha256 tag_aux)
  = midstate_aux.
Proof. vm_compute. reflexivity. Qed.

Lemma midstate_nonce_eq :
  Sha256.sha256_blocks Sha256.sha256_H0 (Sha256.sha256 tag_nonce ++ Sha256.sha256 tag_nonce)
  = midstate_nonce.
Proof. vm_compute. reflexivity. Qed.

Lemma midstate_challenge_eq :
  Sha256.sha256_blocks Sha256.sha256_H0 (Sha256.sha256 tag_challenge ++ Sha256.sha256 tag_challenge)
  = midstate_challenge.
Proof. vm_compute. reflexivity. Qed.

(** The tagged hash for a tag that is given as bytes: [Schnorr.hash Sha256.sha256 name x] is
    [tagged (Schnorr.utf8 name) x]. *)
Definition tagged (tag x : list Z) : list Z :=
  Sha256.sha256 (Sha256.sha256 tag ++ Sha256.sha256 tag ++ x).

Lemma hash_tagged : forall name x,
  Schnorr.hash Sha256.sha256 name x = tagged (Schnorr.utf8 name) x.
Proof. intros. cbv beta delta [Schnorr.hash tagged]. apply eq_refl. Qed.

(** What secp521r1_xsha256_finalize computes from the bytes [data] that were written to a
    SHA256 state: the first 66 bytes of the hashes of [data] followed by the four bytes of
    the counters 0, 1 and 2. *)
Definition xsha256_out (data : list Z) : list Z :=
  sublist 0 66 (Sha256.sha256 (data ++ [0; 0; 0; 0]) ++ Sha256.sha256 (data ++ [0; 0; 0; 1]) ++
                Sha256.sha256 (data ++ [0; 0; 0; 2])).

(** xSHA256 of the document for an output of 66 bytes and a tag that is given as bytes:
    [Schnorr.xSHA256 Sha256.sha256 name x 66] is [xsha256_66 (Schnorr.utf8 name) x]. What is
    hashed before each counter is the two digests of the tag and the z of the document, which
    is the length of [x] in four bytes and [x]. *)
Definition xsha256_66 (tag x : list Z) : list Z :=
  xsha256_out (Sha256.sha256 tag ++ Sha256.sha256 tag ++ Schnorr.bytes 4 (Zlength x) ++ x).

Lemma xSHA256_xsha256_66 : forall name x,
  Schnorr.xSHA256 Sha256.sha256 name x 66 = xsha256_66 (Schnorr.utf8 name) x.
Proof.
  intros name x. unfold Schnorr.xSHA256, xsha256_66, xsha256_out, Schnorr.hash.
  change (Z.to_nat ((66 + 31) / 32)) with 3%nat.
  cbn [seq map List.concat].
  change (Schnorr.bytes 4 (Z.of_nat 0)) with [0; 0; 0; 0].
  change (Schnorr.bytes 4 (Z.of_nat 1)) with [0; 0; 0; 1].
  change (Schnorr.bytes 4 (Z.of_nat 2)) with [0; 0; 0; 2].
  rewrite app_nil_r, <- !app_assoc. reflexivity.
Qed.

(** What secp521r1_nonce_derive hashes: the 66 bytes rand of which the nonce of the document
    is made, for any 66 bytes [key66] in the place of bytes(66, d) and any 66 bytes [pk66]
    in the place of point_to_bytes(P). *)
Definition nonce_rand (key66 a pk66 m : list Z) : list Z :=
  xsha256_66 tag_nonce (Schnorr.xor_bytes key66 (xsha256_66 tag_aux (a ++ pk66)) ++ pk66 ++ m).

(** The nonce of the document's Sign is the number that these bytes stand for, modulo
    2^521. *)
Lemma default_nonce_rand : forall d m a,
  Schnorr.default_nonce Sha256.sha256 d m a =
  Schnorr.int (nonce_rand (Schnorr.bytes 66 d) a (Schnorr.point_to_bytes (pt_mul d G521)) m)
  mod 2 ^ 521.
Proof.
  intros. unfold Schnorr.default_nonce, nonce_rand. cbv zeta.
  rewrite !xSHA256_xsha256_66. reflexivity.
Qed.

(** The number that secp521r1_seckey_parse reads from the 66 bytes of a secret key, whatever
    the other bits of the header byte are: bit 2 of the header byte is its top bit, above the
    other 65 bytes. For the header bytes 16 and 20 this is the s of
    scalar_from_bytes_checked. *)
Definition seckey_val (sk : list Z) : Z :=
  2 ^ 520 * ((Znth 0 sk / 4) mod 2) + Schnorr.int (sublist 1 66 sk).

(** The d of a secret key for which PubKey of the document succeeds:
    scalar_from_bytes_nonzero_checked(sk), which is scalar_from_bytes_checked(sk) then. *)
Definition seckey_d (sk : list Z) : Z :=
  match Schnorr.scalar_from_bytes_checked sk with Some d => d | None => 0 end.

(** What 66 bytes with the header byte h of a point encode, as point_from_bytes of the
    document reads them: the X coordinate int(bytes(1, h & 1) || x[1:66]), which is
    2^520 (h mod 2) + int(x[1:66]), and the parity (h >> 1) & 1 of the Y coordinate, which is
    floor(h / 2) mod 2. *)
Definition enc_x (x : list Z) : Z := 2 ^ 520 * (Znth 0 x mod 2) + Schnorr.int (sublist 1 66 x).
Definition enc_par (x : list Z) : Z := (Znth 0 x / 2) mod 2.

(** The checks of point_from_bytes before the square root: the header byte is in the range
    8..11, and the X coordinate is below p. *)
Definition px_ok (x : list Z) : bool :=
  andb (andb (8 <=? Znth 0 x) (Znth 0 x <=? 11)) (enc_x x <? p521).

(** The parts of a signature of 131 bytes, as sig_from_bytes of the document takes it apart:
    the 66 bytes bytes(1, h & 11) || sig[1:66], which are point_to_bytes(R), and the s of
    scalar_from_bytes_checked(bytes(1, h & 20) || sig[66:131]). *)
Definition sig_r66 (sig : list Z) : list Z := Z.land (Znth 0 sig) 11 :: sublist 1 66 sig.
Definition sig_s (sig : list Z) : Z :=
  2 ^ 520 * ((Znth 0 sig / 4) mod 2) + Schnorr.int (sublist 66 131 sig).

(** The checks of sig_from_bytes that do not need a square root: the header byte is in the
    range 24..31, the X coordinate of R is below p, and s < n. *)
Definition sig_ok (sig : list Z) : bool :=
  andb (andb (andb (24 <=? Znth 0 sig) (Znth 0 sig <=? 31)) (enc_x (sig_r66 sig) <? p521))
       (sig_s sig <? n521).

(** sig_to_bytes of the document, for point_to_bytes(R) = [r66]: [Schnorr.sig_to_bytes R s]
    is [sig_bytes (Schnorr.point_to_bytes R) s]. *)
Definition sig_bytes (r66 : list Z) (s : Z) : list Z :=
  Schnorr.bytes 1 (Schnorr.int (sublist 0 1 r66) +
                   Schnorr.int (sublist 0 1 (Schnorr.scalar_to_bytes s)))
  ++ sublist 1 66 r66 ++ sublist 1 66 (Schnorr.scalar_to_bytes s).

Lemma sig_to_bytes_sig_bytes : forall R s,
  Schnorr.sig_to_bytes R s = sig_bytes (Schnorr.point_to_bytes R) s.
Proof. intros. cbv beta delta [Schnorr.sig_to_bytes sig_bytes]. apply eq_refl. Qed.

(** * Memory *)

Definition t_ctx : type := Tstruct _secp256k1_context_struct noattr.
Definition t_pubkey : type := Tstruct _secp521r1_pubkey noattr.
Definition t_keypair : type := Tstruct _secp521r1_keypair noattr.

(** A context object at [ctx], as far as the functions of this module read it, other than
    the two that multiply the generator: the flag for the constant-time tests, and the hash
    context with a SHA256 compression function. secp256k1_context_static is such a context
    too. The other members (the context of secp256k1 and the two callbacks) are not accessed
    for valid arguments, and are not part of this. *)
Definition ctx_base_at (sh : share) (ctx : val) : mpred :=
  EX dc : Z,
  !! field_compatible t_ctx [] ctx &&
  (field_at sh t_ctx [StructField _declassify] (Vint (Int.repr dc)) ctx *
   hash_ctx_at sh (field_address t_ctx [StructField _hash_ctx] ctx))%logic.

(** A context that is not secp256k1_context_static ("not secp256k1_context_static" in the
    header): its generator multiplication context is built as well. *)
Definition ctx_at (sh : share) (ctx : val) : mpred :=
  (ctx_base_at sh ctx *
   ecmult_gen_ctx_at sh (field_address t_ctx [StructField _secp521r1_ecmult_gen_ctx] ctx))%logic.

(** A secp521r1_pubkey at [p] that holds the point [P]: a point of the curve other than
    infinity, in the form of secp521r1_ge_to_bytes ([ge_bytes_rep] of by_spec.v). *)
Definition pubkey_at (sh : share) (P : point) (p : val) : mpred :=
  EX x : Z, EX y : Z,
  !! (pt_eq P (Aff x y) /\ on_curve P) && ge_bytes_rep sh x y p.

(** A secp521r1_keypair at [p] for the secret key [d]: the 66 bytes scalar_to_bytes(d), and
    the public key d G. *)
Definition keypair_at (sh : share) (d : Z) (p : val) : mpred :=
  !! (0 < d < n521) &&
  (bytes_at sh (Schnorr.scalar_to_bytes d) p *
   pubkey_at sh (pt_mul d G521) (offset_val 66 p))%logic.

(** The secp521r1_keypair that secp521r1_keypair_create leaves for an invalid secret key: 66
    zero bytes, which are not the encoding of a secret key, and the stored form of the
    coordinates (0, 0), which are not those of a point.
    (That form is 144 zero bytes; the predicate of by_spec.v says it as 18 words of value 0.) *)
Definition keypair_zero (sh : share) (p : val) : mpred :=
  (bytes_at sh (Zrepeat 0 66) p * ge_bytes_rep sh 0 0 (offset_val 66 p))%logic.

(** An argument that the header allows to be NULL: [None] is NULL. *)
Definition opt_bytes_at (sh : share) (o : option (list Z)) (p : val) : mpred :=
  match o with
  | Some bs => bytes_at sh bs p
  | None => !! (p = nullval) && emp
  end.

(** The message [m] at [p]. For the empty message the header says "Can only be NULL if
    msglen is 0", and the C code compares the pointer with NULL and does nothing else with it.
    C defines that comparison for NULL and for pointers into objects or just past them, so
    the empty message is NULL, or a pointer to a byte of memory (whatever it holds), or a
    pointer just past one. *)
Definition msg_at (sh : share) (m : list Z) (p : val) : mpred :=
  if Zlength m =? 0
  then (!! (p = nullval) && emp) || memory_block sh 1 p || memory_block sh 1 (offset_val (-1) p)
  else bytes_at sh m p.

(** [msg_at] is the bytes for a function that takes a pointer and a length
    ([bytes_at0] of spec_hash.v), and what remains. *)
Definition msg_frame (sh : share) (m : list Z) (p : val) : mpred :=
  if Zlength m =? 0 then msg_at sh m p else emp.

Lemma msg_at_split : forall sh m p,
  msg_at sh m p = (msg_frame sh m p * bytes_at0 sh m p)%logic.
Proof.
  intros. unfold msg_frame, msg_at, bytes_at0.
  destruct (Zlength m =? 0); [rewrite sepcon_emp | rewrite emp_sepcon]; reflexivity.
Qed.

(** The pointer of a message can be compared with NULL: it is NULL, or it points into an
    object or just past one ([weak_valid_pointer]). *)
Lemma msg_at_weak_valid_pointer : forall sh m p,
  sepalg.nonidentity sh -> msg_at sh m p |-- weak_valid_pointer p.
Proof.
  intros sh m p Hsh. unfold msg_at.
  destruct (Zlength m =? 0) eqn:E.
  - repeat apply orp_left.
    + Intros. subst p. apply valid_pointer_weak'. apply valid_pointer_null.
    + apply valid_pointer_weak'. apply memory_block_valid_ptr; [exact Hsh | lia].
    + assert_PROP (isptr (offset_val (-1) p)) as Hp by entailer!.
      destruct p; try contradiction.
      eapply derives_trans;
        [apply (memory_block_weak_valid_pointer sh 1 (offset_val (-1) (Vptr b i)) 1);
         [lia | lia | exact Hsh]|].
      rewrite offset_offset_val. change (-1 + 1) with 0.
      rewrite isptr_offset_val_zero by exact I. apply derives_refl.
  - apply Z.eqb_neq in E. pose proof (Zlength_nonneg m).
    apply valid_pointer_weak'. unfold bytes_at. apply data_at_valid_ptr; [exact Hsh|].
    simpl. rewrite Z.max_r by lia. lia.
Qed.
#[export] Hint Resolve msg_at_weak_valid_pointer : valid_pointer.

Lemma msg_at_pointer_or_null : forall sh m p, msg_at sh m p |-- !! is_pointer_or_null p.
Proof.
  intros. unfold msg_at.
  destruct (Zlength m =? 0).
  - repeat apply orp_left.
    + Intros. subst p. apply prop_right. apply mapsto_memory_block.is_pointer_or_null_nullval.
    + entailer!.
    + assert_PROP (isptr (offset_val (-1) p)) as Hp by entailer!.
      apply prop_right. destruct p; try contradiction. exact I.
  - unfold bytes_at. entailer!.
Qed.
#[export] Hint Resolve msg_at_pointer_or_null : saturate_local.

(** The test of a pointer against NULL is defined for a pointer that is NULL or weakly
    valid. This is what the type checker of Verifiable C asks for "msg != NULL"; its own
    rule for such a test wants a pointer into an object ([denote_tc_test_eq_split]). *)
#[local] Transparent denote_tc_test_eq.
Lemma test_eq_null_weak : forall (P : mpred) (p : val),
  P |-- weak_valid_pointer p -> P |-- denote_tc_test_eq p nullval.
Proof.
  intros P p Hw. eapply derives_trans; [exact Hw|]. clear Hw.
  destruct p.
  - change (weak_valid_pointer Vundef) with (@orp mpred Nveric FF FF).
    apply orp_left; apply FF_left.
  - change (weak_valid_pointer (Vint i)) with (@orp mpred Nveric FF FF).
    apply orp_left; apply FF_left.
  - change (weak_valid_pointer (Vlong i))
      with (@orp mpred Nveric (!! (i = Int64.zero)) (!! (i = Int64.zero))).
    change (denote_tc_test_eq (Vlong i) nullval)
      with (@andp mpred Nveric (!! (i = Int64.zero)) (!! (Int64.zero = Int64.zero))).
    apply orp_left; apply prop_left; intro Hi; apply andp_right; apply prop_right;
      [exact Hi | reflexivity | exact Hi | reflexivity].
  - change (weak_valid_pointer (Vfloat f)) with (@orp mpred Nveric FF FF).
    apply orp_left; apply FF_left.
  - change (weak_valid_pointer (Vsingle f)) with (@orp mpred Nveric FF FF).
    apply orp_left; apply FF_left.
  - change (denote_tc_test_eq (Vptr b i) nullval)
      with (@andp mpred Nveric (!! (Int64.zero = Int64.zero)) (weak_valid_pointer (Vptr b i))).
    apply andp_right; [apply prop_right; reflexivity | apply derives_refl].
Qed.
#[local] Opaque denote_tc_test_eq.
#[export] Hint Resolve test_eq_null_weak : valid_pointer.

(** The read-only global constants of the module. *)
Definition midstate_aux_at (gv : globals) : mpred :=
  data_at Ers (tarray tuint 8) (u32s midstate_aux) (gv _midstate_aux).
Definition midstate_nonce_at (gv : globals) : mpred :=
  data_at Ers (tarray tuint 8) (u32s midstate_nonce) (gv _midstate_nonce).
Definition midstate_challenge_at (gv : globals) : mpred :=
  data_at Ers (tarray tuint 8) (u32s midstate_challenge) (gv _midstate_challenge).
Definition zero_aux_at (gv : globals) : mpred := bytes_at Ers (Zrepeat 0 32) (gv _zero_aux).
Definition sc_one_at (gv : globals) : mpred := scalar_rep Ers 1 (gv _secp521r1_scalar_one).

(** All global constants that the functions of the module and the functions that they call
    read, each one once: [ecmult_gen_consts gv] is the first, the seventh, the fourth and the
    fifth of these, and [ecmult_consts gv] the second, the third, the fourth, the seventh and
    the last. *)
Definition schnorr_consts (gv : globals) : mpred :=
  (ecmult_gen_table_at gv * pre_g_at gv * pre_g_261_at gv * modinfo_fe_at gv * fe_one_rep gv *
   fe_const_b_rep gv * sc_order_at gv * sc_order_c_at gv * sc_one_at gv *
   hash_consts gv * midstate_aux_at gv * midstate_nonce_at gv * midstate_challenge_at gv *
   zero_aux_at gv * ctz64_table_at gv)%logic.

(** * Helpers *)

(** secp256k1_declassify reads the flag of the context; without the memory checker it does
    nothing else. *)
Definition declassify_spec :=
 DECLARE _secp256k1_declassify
 WITH ctx : val, p : val, len : Z, sh : share
 PRE [ tptr t_ctx, tptr tvoid, tulong ]
   PROP (readable_share sh)
   PARAMS (ctx; p; Vlong (Int64.repr len))
   SEP (ctx_base_at sh ctx)
 POST [ tvoid ]
   PROP () RETURN () SEP (ctx_base_at sh ctx).

(** secp256k1_memczero (src/util.h): "Zero memory if flag == 1. Flag must be 0 or 1." The
    [len] bytes [bs] at [s] stay as they are if the flag is 0 and become [len] zero bytes if
    it is 1. A length of 0 is allowed. *)
Definition memczero_spec :=
 DECLARE _secp256k1_memczero
 WITH s : val, sh : share, len : Z, bs : list Z, flag : bool
 PRE [ tptr tvoid, tulong, tint ]
   PROP (writable_share sh; Zlength bs = len; is_bytes bs)
   PARAMS (s; Vlong (Int64.repr len); bool_int flag)
   SEP (bytes_at sh bs s)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (bytes_at sh (if flag then repeat 0 (Z.to_nat len) else bs) s).

(** The group element of a public key object. The coordinates are normalized. *)
Definition pubkey_load_spec :=
 DECLARE _secp521r1_pubkey_load
 WITH ctx : val, ge : val, data : val, shc : share, shg : share, shd : share, P : point
 PRE [ tptr t_ctx, tptr t_ge, tptr tuchar ]
   PROP (readable_share shc; writable_share shg; readable_share shd)
   PARAMS (ctx; ge; data)
   SEP (ctx_base_at shc ctx; data_at_ shg t_ge ge; pubkey_at shd P data)
 POST [ tint ]
   EX x : Z, EX y : Z,
   PROP (ge_pt P x y false)
   RETURN (Vint (Int.repr 1))
   SEP (ctx_base_at shc ctx; ge_rep_m shg 1 true 1 true x y false ge; pubkey_at shd P data).

(** secp521r1_pubkey_save is secp521r1_ge_to_bytes. *)
Definition pubkey_save_spec := (_secp521r1_pubkey_save, ge_to_bytes_funspec).

(** scalar_from_bytes_nonzero_checked of the document: the result is whether it succeeds,
    which is whether PubKey succeeds for the 66 bytes. In all cases the scalar is the number
    [seckey_val], modulo n. *)
Definition seckey_parse_spec :=
 DECLARE _secp521r1_seckey_parse
 WITH r : val, seckey : val, shr : share, shk : share, sk : list Z, gv : globals
 PRE [ tptr t_scalar, tptr tuchar ]
   PROP (writable_share shr; readable_share shk; Zlength sk = 66; is_bytes sk)
   PARAMS (r; seckey) GLOBALS (gv)
   SEP (data_at_ shr t_scalar r; bytes_at shk sk seckey; sc_order_at gv; sc_order_c_at gv)
 POST [ tint ]
   PROP () RETURN (bool_int (is_some (Schnorr.PubKey sk)))
   SEP (scalar_rep shr (seckey_val sk mod n521) r; bytes_at shk sk seckey;
        sc_order_at gv; sc_order_c_at gv).

(** scalar_to_bytes of the document. *)
Definition seckey_serialize_spec :=
 DECLARE _secp521r1_seckey_serialize
 WITH seckey : val, sk : val, sho : share, shs : share, d : Z
 PRE [ tptr tuchar, tptr t_scalar ]
   PROP (writable_share sho; readable_share shs)
   PARAMS (seckey; sk)
   SEP (data_at_ sho (tarray tuchar 66) seckey; scalar_rep shs d sk)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (bytes_at sho (Schnorr.scalar_to_bytes d) seckey; scalar_rep shs d sk).

(** The scalar and the point of a secret key, and whether the key is valid; for an invalid
    key, the scalar 1 and the point G. *)
Definition ec_pubkey_create_helper_spec :=
 DECLARE _secp521r1_ec_pubkey_create_helper
 WITH egctx : val, sc : val, p : val, seckey : val, shc : share, shs : share, shp : share,
      shk : share, sk : list Z, gv : globals
 PRE [ tptr t_ecmult_gen_ctx, tptr t_scalar, tptr t_ge, tptr tuchar ]
   PROP (readable_share shc; writable_share shs; writable_share shp; readable_share shk;
         Zlength sk = 66; is_bytes sk)
   PARAMS (egctx; sc; p; seckey) GLOBALS (gv)
   SEP (ecmult_gen_ctx_at shc egctx; data_at_ shs t_scalar sc; data_at_ shp t_ge p;
        bytes_at shk sk seckey; schnorr_consts gv)
 POST [ tint ]
   EX x : Z, EX y : Z,
   PROP (ge_pt (pt_mul (if is_some (Schnorr.PubKey sk) then seckey_d sk else 1) G521)
               x y false)
   RETURN (bool_int (is_some (Schnorr.PubKey sk)))
   SEP (ecmult_gen_ctx_at shc egctx;
        scalar_rep shs (if is_some (Schnorr.PubKey sk) then seckey_d sk else 1) sc;
        ge_rep_m shp 1 false 1 false x y false p;
        bytes_at shk sk seckey; schnorr_consts gv).

(** The SHA256 state of the tagged hash for the mask of the nonce derivation, before its
    input: the 64 bytes [data] = SHA256(tag) || SHA256(tag) have been written. The function
    copies the state from the constant midstate_aux. (The 64 bytes are an argument of the
    specification, with an equation, so that proofs can treat them as a variable.) *)
Definition nonce_sha256_tagged_aux_spec :=
 DECLARE _secp521r1_nonce_sha256_tagged_aux
 WITH sha : val, sh : share, data : list Z, gv : globals
 PRE [ tptr t_sha256 ]
   PROP (writable_share sh; data = Sha256.sha256 tag_aux ++ Sha256.sha256 tag_aux)
   PARAMS (sha) GLOBALS (gv)
   SEP (data_at_ sh t_sha256 sha; midstate_aux_at gv)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (sha256_at sh data sha; midstate_aux_at gv).

(** The same for the tagged hash of the nonce. *)
Definition nonce_sha256_tagged_spec :=
 DECLARE _secp521r1_nonce_sha256_tagged
 WITH sha : val, sh : share, data : list Z, gv : globals
 PRE [ tptr t_sha256 ]
   PROP (writable_share sh; data = Sha256.sha256 tag_nonce ++ Sha256.sha256 tag_nonce)
   PARAMS (sha) GLOBALS (gv)
   SEP (data_at_ sh t_sha256 sha; midstate_nonce_at gv)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (sha256_at sh data sha; midstate_nonce_at gv).

(** The same for the tagged hash of the challenge. *)
Definition schnorrsig_sha256_tagged_spec :=
 DECLARE _secp521r1_schnorrsig_sha256_tagged
 WITH sha : val, sh : share, data : list Z, gv : globals
 PRE [ tptr t_sha256 ]
   PROP (writable_share sh;
         data = Sha256.sha256 tag_challenge ++ Sha256.sha256 tag_challenge)
   PARAMS (sha) GLOBALS (gv)
   SEP (data_at_ sh t_sha256 sha; midstate_challenge_at gv)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (sha256_at sh data sha; midstate_challenge_at gv).

(** A copy of the state of a SHA256 computation. *)
Definition sha256_copy_spec :=
 DECLARE _secp521r1_sha256_copy
 WITH dst : val, src : val, shd : share, shs : share, data : list Z
 PRE [ tptr t_sha256, tptr t_sha256 ]
   PROP (writable_share shd; readable_share shs)
   PARAMS (dst; src)
   SEP (data_at_ shd t_sha256 dst; sha256_at shs data src)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (sha256_at shd data dst; sha256_at shs data src).

(** The 66 bytes [xsha256_out] for a SHA256 state to which [data] was written. With the four
    bytes of a counter, fewer than 2^61 bytes are hashed, which is what
    secp256k1_sha256_finalize asks for. *)
Definition xsha256_finalize_spec :=
 DECLARE _secp521r1_xsha256_finalize
 WITH hash_ctx : val, hash : val, out : val, shc : share, shh : share, sho : share,
      data : list Z, gv : globals
 PRE [ tptr t_hash_ctx, tptr t_sha256, tptr tuchar ]
   PROP (readable_share shc; writable_share shh; writable_share sho;
         Zlength data + 4 < 2 ^ 61)
   PARAMS (hash_ctx; hash; out) GLOBALS (gv)
   SEP (hash_ctx_at shc hash_ctx; sha256_at shh data hash;
        data_at_ sho (tarray tuchar 66) out; hash_consts gv)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (hash_ctx_at shc hash_ctx; data_at_ shh t_sha256 hash;
        bytes_at sho (xsha256_out data) out; hash_consts gv).

(** The nonce of the document, before the check of its range: bytes(66, int(rand) mod
    2^521) for the 66 bytes rand = [nonce_rand]. The auxiliary data [a] can be NULL, which
    is 32 zero bytes. The message has fewer than 2^32 - 132 bytes, so that the length of the
    input of xSHA256, which the function hashes as a 32-bit number, is below 2^32. *)
Definition nonce_derive_spec :=
 DECLARE _secp521r1_nonce_derive
 WITH hash_ctx : val, nonce : val, key : val, aux : val, pk : val, msg : val,
      shc : share, sho : share, shk : share, sha : share, shp : share, shm : share,
      key66 : list Z, a : option (list Z), pk66 : list Z, m : list Z, gv : globals
 PRE [ tptr t_hash_ctx, tptr tuchar, tptr tuchar, tptr tuchar, tptr tuchar, tptr tuchar,
       tulong ]
   PROP (readable_share shc; writable_share sho; readable_share shk; readable_share sha;
         readable_share shp; readable_share shm;
         Zlength key66 = 66; is_bytes key66; opt_len a 32; Zlength pk66 = 66; is_bytes pk66;
         is_bytes m; Zlength m < 2 ^ 32 - 132)
   PARAMS (hash_ctx; nonce; key; aux; pk; msg; Vlong (Int64.repr (Zlength m)))
   GLOBALS (gv)
   SEP (hash_ctx_at shc hash_ctx; data_at_ sho (tarray tuchar 66) nonce;
        bytes_at shk key66 key; opt_bytes_at sha a aux; bytes_at shp pk66 pk;
        bytes_at0 shm m msg; hash_consts gv; midstate_aux_at gv; midstate_nonce_at gv;
        zero_aux_at gv)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (hash_ctx_at shc hash_ctx;
        bytes_at sho
          (Schnorr.bytes 66
             (Schnorr.int (nonce_rand key66 (opt_list a (Zrepeat 0 32)) pk66 m) mod 2 ^ 521))
          nonce;
        bytes_at shk key66 key; opt_bytes_at sha a aux; bytes_at shp pk66 pk;
        bytes_at0 shm m msg; hash_consts gv; midstate_aux_at gv; midstate_nonce_at gv;
        zero_aux_at gv).

(** The scalar that 32 bytes stand for, most significant byte first: a number below 2^256,
    which is below n. *)
Definition scalar_set_b32_spec :=
 DECLARE _secp521r1_scalar_set_b32
 WITH r : val, b32 : val, shr : share, shb : share, bs : list Z, gv : globals
 PRE [ tptr t_scalar, tptr tuchar ]
   PROP (writable_share shr; readable_share shb; Zlength bs = 32; is_bytes bs)
   PARAMS (r; b32) GLOBALS (gv)
   SEP (data_at_ shr t_scalar r; bytes_at shb bs b32; sc_order_at gv; sc_order_c_at gv)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (scalar_rep shr (Schnorr.int bs) r; bytes_at shb bs b32;
        sc_order_at gv; sc_order_c_at gv).

(** point_to_bytes of the document, for a group element with normalized coordinates that is
    not infinity. *)
Definition point_serialize_spec :=
 DECLARE _secp521r1_point_serialize
 WITH out : val, ge : val, sho : share, shg : share, mx : Z, my : Z, x : Z, y : Z
 PRE [ tptr tuchar, tptr t_ge ]
   PROP (writable_share sho; readable_share shg)
   PARAMS (out; ge)
   SEP (data_at_ sho (tarray tuchar 66) out; ge_rep_m shg mx true my true x y false ge)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (bytes_at sho (Schnorr.point_to_bytes (Aff x y)) out;
        ge_rep_m shg mx true my true x y false ge).

(** The first steps of point_from_bytes of the document: the result is whether the header
    byte is in the range 8..11 and the X coordinate is below p ([px_ok]), and then [x] is that
    X coordinate and [y_odd] the parity of the Y coordinate. *)
Definition point_parse_x_spec :=
 DECLARE _secp521r1_point_parse_x
 WITH x : val, y_odd : val, in66 : val, shx : share, shy : share, shi : share, bs : list Z
 PRE [ tptr t_fe, tptr tint, tptr tuchar ]
   PROP (writable_share shx; writable_share shy; readable_share shi;
         Zlength bs = 66; is_bytes bs)
   PARAMS (x; y_odd; in66)
   SEP (data_at_ shx t_fe x; data_at_ shy tint y_odd; bytes_at shi bs in66)
 POST [ tint ]
   PROP () RETURN (bool_int (px_ok bs))
   SEP (if px_ok bs
        then (fe_rep shx 1 true (enc_x bs) x *
              data_at shy tint (Vint (Int.repr (enc_par bs))) y_odd)%logic
        else (data_at_ shx t_fe x * data_at_ shy tint y_odd)%logic;
        bytes_at shi bs in66).

(** The object of a keypair, from its scalar and its point. The point is within the limits
    of group.h, as for secp521r1_ge_to_bytes. *)
Definition keypair_save_spec :=
 DECLARE _secp521r1_keypair_save
 WITH keypair : val, sk : val, pk : val, shk : share, shs : share, shg : share, d : Z,
      mx : Z, nx : bool, my : Z, ny : bool, x : Z, y : Z, inf : bool
 PRE [ tptr t_keypair, tptr t_scalar, tptr t_ge ]
   PROP (writable_share shk; readable_share shs; readable_share shg; mx <= 4; my <= 3)
   PARAMS (keypair; sk; pk)
   SEP (memory_block shk 210 keypair; scalar_rep shs d sk;
        ge_rep_m shg mx nx my ny x y inf pk)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (bytes_at shk (Schnorr.scalar_to_bytes d) keypair;
        ge_bytes_rep shk x y (offset_val 66 keypair);
        scalar_rep shs d sk; ge_rep_m shg mx nx my ny x y inf pk).

(** The secret key of a keypair, as a scalar. *)
Definition keypair_seckey_load_spec :=
 DECLARE _secp521r1_keypair_seckey_load
 WITH ctx : val, sk : val, keypair : val, shc : share, shs : share, shk : share, d : Z,
      gv : globals
 PRE [ tptr t_ctx, tptr t_scalar, tptr t_keypair ]
   PROP (readable_share shc; writable_share shs; readable_share shk)
   PARAMS (ctx; sk; keypair) GLOBALS (gv)
   SEP (ctx_base_at shc ctx; data_at_ shs t_scalar sk; keypair_at shk d keypair;
        sc_order_at gv; sc_order_c_at gv)
 POST [ tint ]
   PROP () RETURN (Vint (Int.repr 1))
   SEP (ctx_base_at shc ctx; scalar_rep shs d sk; keypair_at shk d keypair;
        sc_order_at gv; sc_order_c_at gv).

(** A value for the argument [gv] of [keypair_load_spec] in a call with sk = NULL, where
    it stands for nothing. *)
Definition no_globals : globals := fun _ => Vundef.

(** The point of a keypair, with normalized coordinates, and its secret key if [sk] is not
    NULL ([has_sk]). The constants of secp521r1_scalar_set_b66_seckey, and the global
    variables, are read only then. *)
Definition keypair_load_spec :=
 DECLARE _secp521r1_keypair_load
 WITH ctx : val, sk : val, pk : val, keypair : val, shc : share, shs : share, shg : share,
      shk : share, d : Z, has_sk : bool, gv : globals
 PRE [ tptr t_ctx, tptr t_scalar, tptr t_ge, tptr t_keypair ]
   PROP (readable_share shc; writable_share shs; writable_share shg; readable_share shk;
         has_sk = false -> sk = nullval)
   (PARAMSx [ctx; sk; pk; keypair]
     (GLOBALSx (if has_sk then [gv] else [])
       (SEPx [ctx_base_at shc ctx; if has_sk then data_at_ shs t_scalar sk else emp;
              data_at_ shg t_ge pk; keypair_at shk d keypair;
              if has_sk then (sc_order_at gv * sc_order_c_at gv)%logic else emp])))
 POST [ tint ]
   EX x : Z, EX y : Z,
   PROP (ge_pt (pt_mul d G521) x y false)
   RETURN (Vint (Int.repr 1))
   SEP (ctx_base_at shc ctx; if has_sk then scalar_rep shs d sk else emp;
        ge_rep_m shg 1 true 1 true x y false pk; keypair_at shk d keypair;
        if has_sk then (sc_order_at gv * sc_order_c_at gv)%logic else emp).

(** The challenge e of the document, for point_to_bytes(R) = [r66] and
    point_to_bytes(P) = [pk66]: a number below 2^256. *)
Definition schnorrsig_challenge_spec :=
 DECLARE _secp521r1_schnorrsig_challenge
 WITH hash_ctx : val, e : val, r : val, msg : val, pk : val, shc : share, she : share,
      shr : share, shm : share, shp : share, r66 : list Z, m : list Z, pk66 : list Z,
      gv : globals
 PRE [ tptr t_hash_ctx, tptr t_scalar, tptr tuchar, tptr tuchar, tulong, tptr tuchar ]
   PROP (readable_share shc; writable_share she; readable_share shr; readable_share shm;
         readable_share shp; Zlength r66 = 66; is_bytes r66; is_bytes m; Zlength m < 2 ^ 60;
         Zlength pk66 = 66; is_bytes pk66)
   PARAMS (hash_ctx; e; r; msg; Vlong (Int64.repr (Zlength m)); pk) GLOBALS (gv)
   SEP (hash_ctx_at shc hash_ctx; data_at_ she t_scalar e; bytes_at shr r66 r;
        bytes_at0 shm m msg; bytes_at shp pk66 pk; hash_consts gv; midstate_challenge_at gv;
        sc_order_at gv; sc_order_c_at gv)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (hash_ctx_at shc hash_ctx;
        scalar_rep she (Schnorr.challenge Sha256.sha256 r66 pk66 m) e; bytes_at shr r66 r;
        bytes_at0 shm m msg; bytes_at shp pk66 pk; hash_consts gv; midstate_challenge_at gv;
        sc_order_at gv; sc_order_c_at gv).

(** sig_to_bytes of the document, from point_to_bytes(R) = [r66], whose header byte is in the
    range 8..11, and s: [sig_bytes]. *)
Definition schnorrsig_serialize_spec :=
 DECLARE _secp521r1_schnorrsig_serialize
 WITH sig131 : val, r : val, sp : val, sho : share, shr : share, shs : share,
      r66 : list Z, s : Z
 PRE [ tptr tuchar, tptr tuchar, tptr t_scalar ]
   PROP (writable_share sho; readable_share shr; readable_share shs;
         Zlength r66 = 66; is_bytes r66; 8 <= Znth 0 r66 <= 11)
   PARAMS (sig131; r; sp)
   SEP (data_at_ sho (tarray tuchar 131) sig131; bytes_at shr r66 r; scalar_rep shs s sp)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (bytes_at sho (sig_bytes r66 s) sig131; bytes_at shr r66 r; scalar_rep shs s sp).

(** The parts of a signature, and whether [sig_ok] holds: the 66 bytes point_to_bytes(R), the
    X coordinate of R, the parity of its Y coordinate, and s. *)
Definition schnorrsig_parse_spec :=
 DECLARE _secp521r1_schnorrsig_parse
 WITH r66 : val, rx : val, ry_odd : val, sp : val, sig131 : val, sho : share, shx : share,
      shy : share, shs : share, shi : share, sig : list Z, gv : globals
 PRE [ tptr tuchar, tptr t_fe, tptr tint, tptr t_scalar, tptr tuchar ]
   PROP (writable_share sho; writable_share shx; writable_share shy; writable_share shs;
         readable_share shi; Zlength sig = 131; is_bytes sig)
   PARAMS (r66; rx; ry_odd; sp; sig131) GLOBALS (gv)
   SEP (data_at_ sho (tarray tuchar 66) r66; data_at_ shx t_fe rx; data_at_ shy tint ry_odd;
        data_at_ shs t_scalar sp; bytes_at shi sig sig131; sc_order_at gv; sc_order_c_at gv)
 POST [ tint ]
   PROP () RETURN (bool_int (sig_ok sig))
   SEP (if sig_ok sig
        then (bytes_at sho (sig_r66 sig) r66 *
              fe_rep shx 1 true (enc_x (sig_r66 sig)) rx *
              data_at shy tint (Vint (Int.repr (enc_par (sig_r66 sig)))) ry_odd *
              scalar_rep shs (sig_s sig) sp)%logic
        else (data_at_ sho (tarray tuchar 66) r66 * data_at_ shx t_fe rx *
              data_at_ shy tint ry_odd * data_at_ shs t_scalar sp)%logic;
        bytes_at shi sig sig131; sc_order_at gv; sc_order_c_at gv).

(** The signature for the nonce [k], which is not 0: the steps of Sign of the document from
    "Let R = k G" to "Let sig =", for point_to_bytes(P) = [pk66]. *)
Definition schnorrsig_sign_inner_spec :=
 DECLARE _secp521r1_schnorrsig_sign_inner
 WITH ctx : val, sig131 : val, msg : val, dp : val, pk : val, kp : val, shc : share,
      sho : share, shm : share, shd : share, shp : share, shk : share,
      m : list Z, d : Z, pk66 : list Z, k : Z, gv : globals
 PRE [ tptr t_ctx, tptr tuchar, tptr tuchar, tulong, tptr t_scalar, tptr tuchar,
       tptr t_scalar ]
   PROP (readable_share shc; writable_share sho; readable_share shm; readable_share shd;
         readable_share shp; readable_share shk; is_bytes m; Zlength m < 2 ^ 60;
         Zlength pk66 = 66; is_bytes pk66; k <> 0)
   PARAMS (ctx; sig131; msg; Vlong (Int64.repr (Zlength m)); dp; pk; kp) GLOBALS (gv)
   SEP (ctx_at shc ctx; data_at_ sho (tarray tuchar 131) sig131; bytes_at0 shm m msg;
        scalar_rep shd d dp; bytes_at shp pk66 pk; scalar_rep shk k kp; schnorr_consts gv)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (ctx_at shc ctx;
        bytes_at sho
          (Schnorr.sig_to_bytes (pt_mul k G521)
             ((k + Schnorr.challenge Sha256.sha256 (Schnorr.point_to_bytes (pt_mul k G521)) pk66 m
                   * d) mod n521)) sig131;
        bytes_at0 shm m msg; scalar_rep shd d dp; bytes_at shp pk66 pk; scalar_rep shk k kp;
        schnorr_consts gv).

(** * The functions of include/secp256k1_secp521r1.h *)

(** "Verify a secp521r1 secret key. Returns: 1: secret key is valid, 0: secret key is
    invalid": whether PubKey of the document succeeds, which is that
    scalar_from_bytes_nonzero_checked(sk) succeeds. *)
Definition ec_seckey_verify_spec :=
 DECLARE _secp521r1_ec_seckey_verify
 WITH ctx : val, seckey : val, shc : share, shk : share, sk : list Z, gv : globals
 PRE [ tptr t_ctx, tptr tuchar ]
   PROP (readable_share shc; readable_share shk; Zlength sk = 66; is_bytes sk)
   PARAMS (ctx; seckey) GLOBALS (gv)
   SEP (ctx_base_at shc ctx; bytes_at shk sk seckey; sc_order_at gv; sc_order_c_at gv)
 POST [ tint ]
   PROP () RETURN (bool_int (is_some (Schnorr.PubKey sk)))
   SEP (ctx_base_at shc ctx; bytes_at shk sk seckey; sc_order_at gv; sc_order_c_at gv).

(** "Parse a 66-byte public key into a secp521r1_pubkey object. Returns: 1 if the public key
    was fully valid, 0 if it could not be parsed or is invalid": point_from_bytes(input66) of
    the document. The object is 144 zero bytes if point_from_bytes fails. *)
Definition ec_pubkey_parse_spec :=
 DECLARE _secp521r1_ec_pubkey_parse
 WITH ctx : val, pubkey : val, input : val, shc : share, shp : share, shi : share,
      bs : list Z, gv : globals
 PRE [ tptr t_ctx, tptr t_pubkey, tptr tuchar ]
   PROP (readable_share shc; writable_share shp; readable_share shi;
         Zlength bs = 66; is_bytes bs)
   PARAMS (ctx; pubkey; input) GLOBALS (gv)
   SEP (ctx_base_at shc ctx; data_at_ shp t_pubkey pubkey; bytes_at shi bs input;
        fe_const_b_rep gv)
 POST [ tint ]
   PROP () RETURN (bool_int (is_some (Schnorr.point_from_bytes bs)))
   SEP (ctx_base_at shc ctx;
        match Schnorr.point_from_bytes bs with
        | Some P => pubkey_at shp P pubkey
        | None => bytes_at shp (Zrepeat 0 144) pubkey
        end;
        bytes_at shi bs input; fe_const_b_rep gv).

(** "Serialize a public key object into a 66-byte sequence. Returns: 1 always":
    point_to_bytes(P). *)
Definition ec_pubkey_serialize_spec :=
 DECLARE _secp521r1_ec_pubkey_serialize
 WITH ctx : val, out : val, pubkey : val, shc : share, sho : share, shp : share, P : point
 PRE [ tptr t_ctx, tptr tuchar, tptr t_pubkey ]
   PROP (readable_share shc; writable_share sho; readable_share shp)
   PARAMS (ctx; out; pubkey)
   SEP (ctx_base_at shc ctx; data_at_ sho (tarray tuchar 66) out; pubkey_at shp P pubkey)
 POST [ tint ]
   PROP () RETURN (Vint (Int.repr 1))
   SEP (ctx_base_at shc ctx; bytes_at sho (Schnorr.point_to_bytes P) out;
        pubkey_at shp P pubkey).

(** "Compute the keypair for a valid secret key. Returns: 1: secret key is valid, 0: secret
    key is invalid": the keypair for d = scalar_from_bytes_nonzero_checked(seckey66) if PubKey
    of the document succeeds, and the zero keypair if not. *)
Definition keypair_create_spec :=
 DECLARE _secp521r1_keypair_create
 WITH ctx : val, keypair : val, seckey : val, shc : share, shk : share, shs : share,
      sk : list Z, gv : globals
 PRE [ tptr t_ctx, tptr t_keypair, tptr tuchar ]
   PROP (readable_share shc; writable_share shk; readable_share shs;
         Zlength sk = 66; is_bytes sk)
   PARAMS (ctx; keypair; seckey) GLOBALS (gv)
   SEP (ctx_at shc ctx; data_at_ shk t_keypair keypair; bytes_at shs sk seckey;
        schnorr_consts gv)
 POST [ tint ]
   PROP () RETURN (bool_int (is_some (Schnorr.PubKey sk)))
   SEP (ctx_at shc ctx;
        if is_some (Schnorr.PubKey sk)
        then keypair_at shk (seckey_d sk) keypair
        else keypair_zero shk keypair;
        bytes_at shs sk seckey; schnorr_consts gv).

(** "Get the secret key from a keypair. Returns: 1 always": scalar_to_bytes(d). *)
Definition keypair_sec_spec :=
 DECLARE _secp521r1_keypair_sec
 WITH ctx : val, out : val, keypair : val, shc : share, sho : share, shk : share, d : Z
 PRE [ tptr t_ctx, tptr tuchar, tptr t_keypair ]
   PROP (readable_share shc; writable_share sho; readable_share shk)
   PARAMS (ctx; out; keypair)
   SEP (ctx_base_at shc ctx; data_at_ sho (tarray tuchar 66) out; keypair_at shk d keypair)
 POST [ tint ]
   PROP () RETURN (Vint (Int.repr 1))
   SEP (ctx_base_at shc ctx; bytes_at sho (Schnorr.scalar_to_bytes d) out;
        keypair_at shk d keypair).

(** "Get the public key from a keypair. Returns: 1 always": the public key object for d G. *)
Definition keypair_pub_spec :=
 DECLARE _secp521r1_keypair_pub
 WITH ctx : val, pubkey : val, keypair : val, shc : share, shp : share, shk : share, d : Z
 PRE [ tptr t_ctx, tptr t_pubkey, tptr t_keypair ]
   PROP (readable_share shc; writable_share shp; readable_share shk)
   PARAMS (ctx; pubkey; keypair)
   SEP (ctx_base_at shc ctx; data_at_ shp t_pubkey pubkey; keypair_at shk d keypair)
 POST [ tint ]
   PROP () RETURN (Vint (Int.repr 1))
   SEP (ctx_base_at shc ctx; pubkey_at shp (pt_mul d G521) pubkey; keypair_at shk d keypair).

(** "Create a Schnorr signature": Sign of the document for the secret key of the keypair,
    the message [m] and the auxiliary random data [a] (32 zero bytes if aux_rand32 is NULL).
    The result is whether Sign succeeds, and sig131 is the signature then; if Sign fails (the
    nonce is 0 or not below n), sig131 is 131 zero bytes. The message has fewer than
    2^32 - 132 bytes, which is what the document requires of the message of Sign and the
    header of msglen ("Must be less than 2^32 - 132"). *)
Definition schnorrsig_sign_spec :=
 DECLARE _secp521r1_schnorrsig_sign
 WITH ctx : val, sig131 : val, msg : val, keypair : val, aux : val, shc : share, sho : share,
      shm : share, shk : share, sha : share, m : list Z, d : Z, a : option (list Z),
      gv : globals
 PRE [ tptr t_ctx, tptr tuchar, tptr tuchar, tulong, tptr t_keypair, tptr tuchar ]
   PROP (readable_share shc; writable_share sho; readable_share shm; readable_share shk;
         readable_share sha; is_bytes m; Zlength m < 2 ^ 32 - 132; opt_len a 32)
   PARAMS (ctx; sig131; msg; Vlong (Int64.repr (Zlength m)); keypair; aux) GLOBALS (gv)
   SEP (ctx_at shc ctx; data_at_ sho (tarray tuchar 131) sig131; msg_at shm m msg;
        keypair_at shk d keypair; opt_bytes_at sha a aux; schnorr_consts gv)
 POST [ tint ]
   PROP ()
   RETURN (bool_int (is_some (Schnorr.Sign Sha256.sha256 (Schnorr.scalar_to_bytes d) m
                                (opt_list a (Zrepeat 0 32)))))
   SEP (ctx_at shc ctx;
        bytes_at sho
          (opt_list (Schnorr.Sign Sha256.sha256 (Schnorr.scalar_to_bytes d) m
                       (opt_list a (Zrepeat 0 32)))
                    (Zrepeat 0 131)) sig131;
        msg_at shm m msg; keypair_at shk d keypair; opt_bytes_at sha a aux;
        schnorr_consts gv).

(** "Verify a Schnorr signature. Returns: 1: correct signature, 0: incorrect signature":
    Verify of the document for point_to_bytes(P), where P is the point of the public key
    object. *)
Definition schnorrsig_verify_spec :=
 DECLARE _secp521r1_schnorrsig_verify
 WITH ctx : val, sig131 : val, msg : val, pubkey : val, shc : share, shs : share,
      shm : share, shp : share, sig : list Z, m : list Z, P : point, gv : globals
 PRE [ tptr t_ctx, tptr tuchar, tptr tuchar, tulong, tptr t_pubkey ]
   PROP (readable_share shc; readable_share shs; readable_share shm; readable_share shp;
         Zlength sig = 131; is_bytes sig; is_bytes m; Zlength m < 2 ^ 60)
   PARAMS (ctx; sig131; msg; Vlong (Int64.repr (Zlength m)); pubkey) GLOBALS (gv)
   SEP (ctx_base_at shc ctx; bytes_at shs sig sig131; msg_at shm m msg; pubkey_at shp P pubkey;
        schnorr_consts gv)
 POST [ tint ]
   PROP ()
   RETURN (bool_int (Schnorr.Verify Sha256.sha256 (Schnorr.point_to_bytes P) m sig))
   SEP (ctx_base_at shc ctx; bytes_at shs sig sig131; msg_at shm m msg; pubkey_at shp P pubkey;
        schnorr_consts gv).

Definition schnorr_specs : funspecs :=
  [declassify_spec; memczero_spec; pubkey_load_spec; pubkey_save_spec; seckey_parse_spec;
   seckey_serialize_spec; ec_seckey_verify_spec; ec_pubkey_create_helper_spec;
   nonce_sha256_tagged_aux_spec; nonce_sha256_tagged_spec; schnorrsig_sha256_tagged_spec;
   sha256_copy_spec; xsha256_finalize_spec; nonce_derive_spec; scalar_set_b32_spec;
   point_serialize_spec; point_parse_x_spec; ec_pubkey_parse_spec; ec_pubkey_serialize_spec;
   keypair_save_spec; keypair_seckey_load_spec; keypair_load_spec; keypair_create_spec;
   keypair_sec_spec; keypair_pub_spec; schnorrsig_challenge_spec; schnorrsig_serialize_spec;
   schnorrsig_parse_spec; schnorrsig_sign_inner_spec; schnorrsig_sign_spec;
   schnorrsig_verify_spec].
