(** Lemmas and tactics for the Verifiable C proofs of secp521r1_schnorrsig_sign_inner,
    secp521r1_schnorrsig_sign and secp521r1_schnorrsig_verify: the results of ss_math.v for
    SHA256 of Sha256.v in the names of spec_schnorr.v, what the memory predicates of
    spec_schnorr.v say about their pointers and their contents, how the context object and
    the global constants are taken apart and put together again, and the argument checks. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.fe_lemmas fv521.spec_group.
Require Import fv521.spec_scalar fv521.sc_lemmas fv521.by_spec fv521.spec_ecmult.
Require Import fv521.spec_hash fv521.spec_ecmult_gen fv521.mem_bytes.
Require Import fv521.spec_schnorr.
Require fv521.Schnorr fv521.Sha256 fv521.conv_b66_lemmas fv521.sp_point fv521.sp_enc.
Require fv521.ss_math.

(** ** Encodings *)

(** point_to_bytes(P) is 66 bytes with a header byte in the range 8..11, as
    secp521r1_schnorrsig_challenge, secp521r1_nonce_derive and secp521r1_schnorrsig_serialize
    take them. *)
Lemma point_to_bytes_Zlength : forall P, Zlength (Schnorr.point_to_bytes P) = 66.
Proof. exact sp_point.Zlength_point_to_bytes. Qed.

Lemma point_to_bytes_is_bytes : forall P, is_bytes (Schnorr.point_to_bytes P).
Proof. exact sp_point.point_to_bytes_range. Qed.

Lemma point_to_bytes_header : forall P, 8 <= Znth 0 (Schnorr.point_to_bytes P) <= 11.
Proof. exact sp_point.point_to_bytes_first_range. Qed.

(** point_to_bytes(P) from affine coordinates of P, which is what secp521r1_point_serialize
    writes. *)
Lemma ge_pt_point_to_bytes : forall P x y,
  ge_pt P x y false -> Schnorr.point_to_bytes (Aff x y) = Schnorr.point_to_bytes P.
Proof. exact ss_math.ge_pt_point_to_bytes. Qed.

(** scalar_to_bytes(s) is 66 bytes, and sig_to_bytes(R, s) is bytes. *)
Lemma scalar_to_bytes_Zlength : forall s, Zlength (Schnorr.scalar_to_bytes s) = 66.
Proof. exact sp_enc.Zlength_scalar_to_bytes. Qed.

Lemma sig_to_bytes_is_bytes : forall R s, is_bytes (Schnorr.sig_to_bytes R s).
Proof. exact sp_enc.sig_to_bytes_range. Qed.

(** bytes(66, x) is 66 bytes. *)
Lemma bytes66_Zlength : forall x, Zlength (Schnorr.bytes 66 x) = 66.
Proof. exact ss_math.bytes66_Zlength. Qed.

Lemma bytes_is_bytes : forall l x, is_bytes (Schnorr.bytes l x).
Proof. exact ss_math.bytes_is_bytes. Qed.

(** ** Verification *)

(** The part [sig_r66] of a signature whose parts secp521r1_schnorrsig_parse accepts is an
    array of 66 bytes, and the parity that such an array encodes is 0 or 1. *)
Lemma sig_r66_bytes : forall sig, Zlength sig = 131 -> is_bytes sig -> sig_ok sig = true ->
  Zlength (sig_r66 sig) = 66 /\ is_bytes (sig_r66 sig).
Proof. exact ss_math.sig_ok_r66. Qed.

Lemma enc_par_range : forall x, 0 <= enc_par x < 2.
Proof. exact sp_point.enc_par_range. Qed.

(** What secp521r1_schnorrsig_verify returns, for SHA256 of Sha256.v and in the names of
    spec_schnorr.v ([sig_ok] there is the definition of the same name of ss_math.v, and
    [sig_r66], [sig_s], [enc_x] and [enc_par] are those of sp_enc.v, sp_verify.v and
    sp_point.v): 0 for a signature whose parts secp521r1_schnorrsig_parse does not accept,
    and otherwise the comparison of the affine coordinates of (- e) P + s G with the parts of
    the signature. *)
Lemma Verify_not_ok : forall P m sig,
  on_curve P -> Schnorr.is_infinite P = false -> Zlength sig = 131 -> is_bytes sig ->
  sig_ok sig = false -> Schnorr.Verify Sha256.sha256 (Schnorr.point_to_bytes P) m sig = false.
Proof. exact (ss_math.Verify_not_ok Sha256.sha256). Qed.

Lemma Verify_ge : forall P m sig x y inf,
  on_curve P -> Schnorr.is_infinite P = false -> Zlength sig = 131 -> is_bytes sig ->
  sig_ok sig = true ->
  ge_pt (pt_add (pt_mul ((- Schnorr.challenge Sha256.sha256 (sig_r66 sig)
                             (Schnorr.point_to_bytes P) m) mod n521) P)
                (pt_mul (sig_s sig) G521)) x y inf ->
  Schnorr.Verify Sha256.sha256 (Schnorr.point_to_bytes P) m sig =
  if inf then false
  else andb ((if Z.odd (y mod p521) then 1 else 0) =? enc_par (sig_r66 sig))
            (enc_x (sig_r66 sig) mod p521 =? x mod p521).
Proof. exact (ss_math.Verify_ge Sha256.sha256). Qed.

(** The two results of the comparison of the parity of R.y with the parity bit of the
    signature, as the C code has them: the bit is 0 or 1, the parity is 0 or 1, and they are
    compared as ints. *)
Lemma parity_test_true : forall (b c : bool) v, 0 <= v < 2 ->
  Int.repr (if b then 1 else 0) = Int.repr v ->
  Vint (if Int.eq (Int.repr (if c then 1 else 0)) Int.zero then Int.zero else Int.one) =
  bool_int (andb ((if b then 1 else 0) =? v) c).
Proof.
  intros b c v Hv H.
  assert ((if b then 1 else 0) = v) as E.
  { apply repr_inj_signed in H; [exact H | destruct b; rep_lia | rep_lia]. }
  rewrite E, Z.eqb_refl. destruct c; reflexivity.
Qed.

Lemma parity_test_false : forall (b c : bool) v,
  Int.repr (if b then 1 else 0) <> Int.repr v ->
  Vint (Int.repr 0) = bool_int (andb ((if b then 1 else 0) =? v) c).
Proof.
  intros b c v H.
  destruct ((if b then 1 else 0) =? v) eqn:E; [|reflexivity].
  apply Z.eqb_eq in E. rewrite E in H. contradiction.
Qed.

(** ** Signing *)

(** What secp521r1_schnorrsig_sign computes, in the names of spec_schnorr.v: for a secret key
    d in 1..n-1 and the nonce k, the number of 521 bits whose 66 bytes
    secp521r1_nonce_derive writes, Sign fails if k is 0 or not below n, and is otherwise the
    signature that secp521r1_schnorrsig_sign_inner computes for k. *)
Lemma Sign_nonce : forall d m a k,
  0 < d < n521 ->
  Schnorr.int (nonce_rand (Schnorr.bytes 66 d) a (Schnorr.point_to_bytes (pt_mul d G521)) m)
  mod 2 ^ 521 = k ->
  Schnorr.Sign Sha256.sha256 (Schnorr.scalar_to_bytes d) m a =
  if andb (0 <? k) (k <? n521)
  then Some (Schnorr.sig_to_bytes (pt_mul k G521)
               ((k + Schnorr.challenge Sha256.sha256 (Schnorr.point_to_bytes (pt_mul k G521))
                       (Schnorr.point_to_bytes (pt_mul d G521)) m * d) mod n521))
  else None.
Proof.
  intros d m a k Hd Hk. rewrite <- default_nonce_rand in Hk.
  exact (ss_math.Sign_eq Sha256.sha256 d m a k Hd Hk).
Qed.

(** The number that secp521r1_scalar_set_b66_seckey reads from the 66 bytes of a nonce of
    521 bits is that nonce. *)
Lemma be_val_bytes66 : forall k, 0 <= k < 2 ^ 521 -> be_val (Schnorr.bytes 66 k) = k.
Proof. exact ss_math.be_val_bytes66. Qed.

(** The 66 bytes of secp521r1_scalar_get_b66 are bytes(66, x) of the document. *)
Lemma be_bytes_66 : forall x, conv_b66_lemmas.be_bytes 66 x = Schnorr.bytes 66 x.
Proof. intro x. cbv beta delta [Schnorr.bytes]. reflexivity. Qed.

(** A scalar after secp521r1_scalar_cmov from another scalar. *)
Lemma sc_at_cmov : forall sh (flag : bool) x y p, 0 <= x < n521 -> 0 <= y < n521 ->
  sc_at sh (if flag then sc_limbs y else sc_limbs x) p
  |-- scalar_rep sh (if flag then y else x) p.
Proof. intros. unfold scalar_rep. destruct flag; entailer!. Qed.

(** The constant secp521r1_scalar_one as limbs, for secp521r1_scalar_cmov. *)
Lemma sc_one_at_eq : forall gv,
  sc_one_at gv = sc_at Ers (sc_limbs 1) (gv _secp521r1_scalar_one).
Proof.
  intros. unfold sc_one_at, scalar_rep. apply pred_ext.
  - apply andp_left2, derives_refl.
  - apply andp_right; [|apply derives_refl].
    apply prop_right. pose proof n521_range. lia.
Qed.

(** ** Public keys and keypairs *)

(** The point of a public key object is a point of the curve other than infinity. *)
Lemma pubkey_at_local_facts : forall sh P p,
  pubkey_at sh P p |-- !! (isptr p /\ on_curve P /\ Schnorr.is_infinite P = false).
Proof.
  intros. unfold pubkey_at. Intros x y. entailer!.
  eapply ss_math.pt_eq_Aff_finite; eassumption.
Qed.
#[export] Hint Resolve pubkey_at_local_facts : saturate_local.

Lemma pubkey_at_valid_pointer : forall sh P p,
  sepalg.nonidentity sh -> pubkey_at sh P p |-- valid_pointer p.
Proof. intros. unfold pubkey_at. Intros x y. auto with valid_pointer. Qed.
#[export] Hint Resolve pubkey_at_valid_pointer : valid_pointer.

(** The secret key of a keypair object is in 1..n-1. *)
Lemma keypair_at_local_facts : forall sh d p,
  keypair_at sh d p |-- !! (isptr p /\ 0 < d < n521).
Proof. intros. unfold keypair_at. Intros. entailer!. Qed.
#[export] Hint Resolve keypair_at_local_facts : saturate_local.

Lemma keypair_at_valid_pointer : forall sh d p,
  sepalg.nonidentity sh -> keypair_at sh d p |-- valid_pointer p.
Proof.
  intros. unfold keypair_at. Intros.
  assert (0 < Zlength (Schnorr.scalar_to_bytes d)) by (rewrite scalar_to_bytes_Zlength; lia).
  sep_apply (bytes_at_valid_pointer sh (Schnorr.scalar_to_bytes d) p). entailer!.
Qed.
#[export] Hint Resolve keypair_at_valid_pointer : valid_pointer.

(** ** Messages *)

(** A message at a null pointer is empty. *)
Lemma msg_at_null : forall sh m, msg_at sh m nullval |-- !! (Zlength m = 0).
Proof.
  intros. unfold msg_at. destruct (Zlength m =? 0) eqn:E.
  - apply Z.eqb_eq in E. apply prop_right. exact E.
  - unfold bytes_at. entailer!.
Qed.

(** A message from its two parts ([msg_at_split]). *)
Lemma msg_at_fold : forall sh m p, msg_frame sh m p * bytes_at0 sh m p |-- msg_at sh m p.
Proof. intros. rewrite msg_at_split. apply derives_refl. Qed.

(** ** The context object *)

(** The addresses of the members hash_ctx and secp521r1_ecmult_gen_ctx. *)
Lemma ctx_hash_addr : forall ctx, field_compatible t_ctx [] ctx ->
  field_address t_ctx [StructField _hash_ctx] ctx = offset_val 168 ctx.
Proof. intros. rewrite field_address_offset by auto with field_compatible. reflexivity. Qed.

Lemma ctx_egen_addr : forall ctx, field_compatible t_ctx [] ctx ->
  field_address t_ctx [StructField _secp521r1_ecmult_gen_ctx] ctx = offset_val 216 ctx.
Proof. intros. rewrite field_address_offset by auto with field_compatible. reflexivity. Qed.

(** The context of the functions that do not multiply the generator, from its members at
    their offsets. *)
Lemma ctx_base_at_fold : forall sh dc ctx, field_compatible t_ctx [] ctx ->
  field_at sh t_ctx [StructField _declassify] (Vint (Int.repr dc)) ctx *
  hash_ctx_at sh (offset_val 168 ctx)
  |-- ctx_base_at sh ctx.
Proof.
  intros sh dc ctx FC. rewrite <- (ctx_hash_addr ctx FC).
  unfold ctx_base_at. Exists dc. entailer!.
Qed.

(** The context object from its members at their offsets. *)
Lemma ctx_at_fold : forall sh dc ctx, field_compatible t_ctx [] ctx ->
  field_at sh t_ctx [StructField _declassify] (Vint (Int.repr dc)) ctx *
  hash_ctx_at sh (offset_val 168 ctx) * ecmult_gen_ctx_at sh (offset_val 216 ctx)
  |-- ctx_at sh ctx.
Proof.
  intros sh dc ctx FC. sep_apply (ctx_base_at_fold sh dc ctx FC).
  rewrite <- (ctx_egen_addr ctx FC). unfold ctx_at. cancel.
Qed.

(** The context object from the part that the functions without a multiplication of the
    generator take ([unfold ctx_at] is the other direction). *)
Lemma ctx_at_join : forall sh ctx,
  ctx_base_at sh ctx *
  ecmult_gen_ctx_at sh (field_address t_ctx [StructField _secp521r1_ecmult_gen_ctx] ctx)
  |-- ctx_at sh ctx.
Proof. intros. unfold ctx_at. apply derives_refl. Qed.

Lemma ctx_base_at_local_facts : forall sh ctx,
  ctx_base_at sh ctx |-- !! (isptr ctx /\ field_compatible t_ctx [] ctx).
Proof. intros. unfold ctx_base_at. Intros dc. entailer!. Qed.
#[export] Hint Resolve ctx_base_at_local_facts : saturate_local.

Lemma ctx_at_local_facts : forall sh ctx,
  ctx_at sh ctx |-- !! (isptr ctx /\ field_compatible t_ctx [] ctx).
Proof. intros. unfold ctx_at. sep_apply ctx_base_at_local_facts. entailer!. Qed.
#[export] Hint Resolve ctx_at_local_facts : saturate_local.

(** ** Group elements *)

(** A secp521r1_ge from its members. *)
Lemma ge_rep_m_fold : forall sh mx nx my ny x y inf p,
  fe_rep sh mx nx x (offset_val 0 p) * fe_rep sh my ny y (offset_val 72 p) *
  field_at sh t_ge [StructField _infinity] (bool_int inf) p * spacer sh 148 152 p
  |-- ge_rep_m sh mx nx my ny x y inf p.
Proof. intros. unfold ge_rep_m. apply derives_refl. Qed.

(** ** The global constants *)

(** The product of constants that secp521r1_ecmult takes, from its parts. *)
Lemma ecmult_consts_intro : forall gv,
  pre_g_at gv * pre_g_261_at gv * modinfo_fe_at gv * sc_order_at gv * ctz64_table_at gv
  |-- ecmult_consts gv.
Proof. intros. unfold ecmult_consts. cancel. Qed.

(** All constants of the module from the fifteen. *)
Lemma schnorr_consts_intro : forall gv,
  ecmult_gen_table_at gv * pre_g_at gv * pre_g_261_at gv * modinfo_fe_at gv * fe_one_rep gv *
  fe_const_b_rep gv * sc_order_at gv * sc_order_c_at gv * sc_one_at gv *
  hash_consts gv * midstate_aux_at gv * midstate_nonce_at gv * midstate_challenge_at gv *
  zero_aux_at gv * ctz64_table_at gv |-- schnorr_consts gv.
Proof. intros. unfold schnorr_consts. apply derives_refl. Qed.

(** The product of constants that secp521r1_ecmult_gen_ge takes, from its parts. *)
Lemma ecmult_gen_consts_intro : forall gv,
  ecmult_gen_table_at gv * sc_order_at gv * fe_one_rep gv * modinfo_fe_at gv
  |-- ecmult_gen_consts gv.
Proof. intros. unfold ecmult_gen_consts. cancel. Qed.

(** ** The argument checks

    ARG_CHECK(cond) is do { if (!(cond)) { callback; return 0; } } while(0), a loop that is
    left after its body. Under the preconditions of the specifications the branch with the
    callback is dead. *)

(** ARG_CHECK(p != NULL), with [isptr p] in the context. *)
Ltac arg_check_ptr :=
  lazymatch goal with
  | |- semax _ ?P (Ssequence (Sloop _ Sbreak) _) _ =>
      forward_loop P continue: P break: P;
      [ entailer!
      | forward_if;
        [ exfalso;
          match goal with
          | H : typed_true _ (match sem_unary_operation Onotbool tint
                                      (force_val (sem_cmp_pp Cne ?p _)) with _ => _ end) |- _ =>
              destruct p; try contradiction; inversion H
          end
        | forward; entailer! ]
      | forward; entailer! | ]
  end.

(** ARG_CHECK(msg != NULL || msglen == 0), for the message [m] at [msg] ([msg_at]); [t] is
    the temporary variable of the condition. *)
Ltac arg_check_msg t m msg :=
  lazymatch goal with
  | |- semax _ ?P (Ssequence (Sloop _ Sbreak) _) _ =>
      forward_loop P continue: P break: P;
      [ entailer!
      | forward_if (temp t (Vint (Int.repr 1)));
        [ forward; entailer!
        | let Hm0 := fresh "Hm0" in
          assert_PROP (Zlength m = 0) as Hm0 by (subst msg; sep_apply msg_at_null; entailer!);
          forward; entailer!; rewrite Hm0; reflexivity
        | forward_if; [ discriminate | forward; entailer! ] ]
      | forward; entailer! | ]
  end.
