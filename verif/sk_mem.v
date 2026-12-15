(** Helpers for the proofs of the public key and keypair functions of
    src/modules/secp521r1/main_impl.h (verif_sk_*.v): the lemmas of sk_keys.v about secret
    keys and point_from_bytes with the names of spec_schnorr.v, lemmas about the predicates of
    spec_schnorr.v for public key and keypair objects, and about scalars after a conditional
    move. Nothing is assumed here. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.fe_lemmas fv521.spec_group.
Require Import fv521.spec_scalar fv521.sc_lemmas fv521.by_spec fv521.mem_bytes.
Require Import fv521.spec_ecmult_gen fv521.spec_schnorr fv521.sk_keys.
Require fv521.Schnorr fv521.sp_enc.

(** scalar_to_bytes(d) and point_to_bytes(P) stay folded: they are lists of 66 expressions in d and
    in the coordinates of P. *)
#[global] Opaque Schnorr.scalar_to_bytes Schnorr.point_to_bytes.

(** [fsqrt] is a power with the exponent 2^519. *)
#[local] Opaque fsqrt.

(** ** Secret keys *)

(** The scalar of a secret key for which PubKey succeeds is scalar_from_bytes_checked(sk), in the
    range 1..n-1. *)
Lemma seckey_val_mod : forall sk, Zlength sk = 66 -> is_bytes sk ->
  is_some (Schnorr.PubKey sk) = true -> seckey_val sk mod n521 = seckey_d sk.
Proof. exact seckey_valid_mod. Qed.

Lemma seckey_d_range : forall sk, Zlength sk = 66 -> is_bytes sk ->
  is_some (Schnorr.PubKey sk) = true -> 0 < seckey_d sk < n521.
Proof. exact seckey_valid_range. Qed.

(** The scalar that secp521r1_ec_pubkey_create_helper multiplies G with: the scalar of the
    secret key, replaced by 1 if PubKey fails. It is not 0. *)
Lemma seckey_cmov_eq : forall sk, Zlength sk = 66 -> is_bytes sk ->
  (if negb (is_some (Schnorr.PubKey sk)) then 1 else seckey_val sk mod n521) =
  (if is_some (Schnorr.PubKey sk) then seckey_d sk else 1).
Proof.
  intros sk Hl Hb. pose proof (seckey_val_mod sk Hl Hb) as H.
  destruct (is_some (Schnorr.PubKey sk)); cbn [negb]; [exact (H eq_refl) | reflexivity].
Qed.

Lemma seckey_cmov_nonzero : forall sk, Zlength sk = 66 -> is_bytes sk ->
  ((if is_some (Schnorr.PubKey sk) then seckey_d sk else 1) =? 0) = false.
Proof.
  intros sk Hl Hb. pose proof (seckey_d_range sk Hl Hb) as H.
  destruct (is_some (Schnorr.PubKey sk)); [|reflexivity].
  specialize (H eq_refl). apply Z.eqb_neq. lia.
Qed.

(** The 66 bytes scalar_to_bytes(d) of the secret key of a keypair are a secret key for which
    PubKey succeeds, and its scalar is d. *)
Lemma keypair_seckey_some : forall d, 0 < d < n521 ->
  is_some (Schnorr.PubKey (Schnorr.scalar_to_bytes d)) = true.
Proof. exact PubKey_scalar_to_bytes. Qed.

Lemma keypair_seckey_val : forall d, 0 < d < n521 ->
  seckey_val (Schnorr.scalar_to_bytes d) mod n521 = d.
Proof. exact seckey_val_scalar_to_bytes. Qed.

(** ** point_from_bytes *)

(** The parity that secp521r1_point_parse_x reads, as the truth value that
    secp521r1_ge_set_xo_var takes. *)
Lemma enc_par_bool_int : forall bs,
  Vint (Int.repr (enc_par bs)) = bool_int (enc_par bs =? 1).
Proof. intro bs. unfold bool_int. f_equal. f_equal. exact (enc_par_bool bs). Qed.

(** point_from_bytes fails if secp521r1_point_parse_x returns 0. *)
Lemma px_fail_point_from_bytes : forall bs, Zlength bs = 66 -> is_bytes bs ->
  px_ok bs = false -> Schnorr.point_from_bytes bs = None.
Proof. exact point_from_bytes_parse_fail. Qed.

(** point_from_bytes fails if secp521r1_ge_set_xo_var returns 0. *)
Lemma sqrt_fail_point_from_bytes : forall bs, Zlength bs = 66 -> is_bytes bs ->
  feqb (fsqrt (enc_x bs ^ 3 - 3 * enc_x bs + b521) ^ 2) (enc_x bs ^ 3 - 3 * enc_x bs + b521)
  = false ->
  Schnorr.point_from_bytes bs = None.
Proof. exact point_from_bytes_sqrt_fail. Qed.

(** point_from_bytes is the point of the group element that secp521r1_ge_set_xo_var makes, when
    secp521r1_point_parse_x and that function return 1. That point is on the curve. *)
Lemma px_ok_point_from_bytes : forall bs y, Zlength bs = 66 -> is_bytes bs ->
  px_ok bs = true ->
  feqb (fsqrt (enc_x bs ^ 3 - 3 * enc_x bs + b521) ^ 2) (enc_x bs ^ 3 - 3 * enc_x bs + b521)
  = true ->
  feq (y ^ 2) (fsqrt (enc_x bs ^ 3 - 3 * enc_x bs + b521) ^ 2) ->
  (~ feq y 0 -> Z.odd (y mod p521) = (enc_par bs =? 1)) ->
  exists P, Schnorr.point_from_bytes bs = Some P /\ ge_pt P (enc_x bs) y false /\ on_curve P.
Proof.
  intros bs y Hl Hb Hok Hc Hy Hodd.
  destruct (point_from_bytes_parsed bs y Hl Hb Hok Hc Hy Hodd) as (P & HP & HE & HC).
  exists P. split; [exact HP|]. split; [|exact HC].
  apply pt_eq_Aff_ge_pt. exact HE.
Qed.

(** ** Scalars *)

(** The scalar after a conditional move of the scalar [a] to the scalar [b]. *)
Lemma sc_at_cmov_rep : forall sh (flag : bool) a b p, 0 <= a < n521 -> 0 <= b < n521 ->
  sc_at sh (if flag then sc_limbs a else sc_limbs b) p
  |-- scalar_rep sh (if flag then a else b) p.
Proof. intros sh flag a b p Ha Hb. unfold scalar_rep. destruct flag; entailer!. Qed.

(** ** Public key objects *)

Lemma pubkey_at_isptr : forall sh P p, pubkey_at sh P p |-- !! isptr p.
Proof. intros. unfold pubkey_at. Intros x y. entailer!. Qed.
#[export] Hint Resolve pubkey_at_isptr : saturate_local.

Lemma pubkey_at_valid_pointer : forall sh P p,
  sepalg.nonidentity sh -> pubkey_at sh P p |-- valid_pointer p.
Proof. intros. unfold pubkey_at. Intros x y. auto with valid_pointer. Qed.
#[export] Hint Resolve pubkey_at_valid_pointer : valid_pointer.

(** The stored form of the coordinates of a group element of [P], which is a point of the
    curve and not infinity, is a public key object for [P]. *)
Lemma pubkey_at_intro : forall sh P x y p, ge_pt P x y false -> on_curve P ->
  ge_bytes_rep sh x y p |-- pubkey_at sh P p.
Proof.
  intros sh P x y p HP HC. unfold pubkey_at. Exists x y. entailer!.
  apply ge_pt_Aff. exact HP.
Qed.

(** A secp521r1_pubkey is 144 bytes of memory. *)
Lemma pubkey_data_at__memory_block : forall sh p,
  data_at_ sh t_pubkey p |-- memory_block sh 144 p.
Proof. intros. rewrite data_at__memory_block. Intros. apply derives_refl. Qed.

(** ** Keypair objects *)

Lemma keypair_at_isptr : forall sh d p, keypair_at sh d p |-- !! isptr p.
Proof. intros. unfold keypair_at. Intros. entailer!. Qed.
#[export] Hint Resolve keypair_at_isptr : saturate_local.

Lemma keypair_at_valid_pointer : forall sh d p,
  sepalg.nonidentity sh -> keypair_at sh d p |-- valid_pointer p.
Proof.
  intros sh d p Hsh. unfold keypair_at. Intros.
  apply sepcon_valid_pointer1.
  apply bytes_at_valid_pointer; [exact Hsh | rewrite sp_enc.Zlength_scalar_to_bytes; lia].
Qed.
#[export] Hint Resolve keypair_at_valid_pointer : valid_pointer.

(** The secret key of a keypair is in the range 1..n-1. *)
Lemma keypair_at_range : forall sh d p, keypair_at sh d p |-- !! (0 < d < n521).
Proof. intros. unfold keypair_at. Intros. entailer!. Qed.

(** A secp521r1_keypair is 210 bytes of memory. *)
Lemma keypair_data_at__memory_block : forall sh p,
  data_at_ sh t_keypair p |-- memory_block sh 210 p.
Proof. intros. rewrite data_at__memory_block. Intros. apply derives_refl. Qed.

(** The value of the expression &keypair->data[66]. *)
Lemma keypair_data_66 : forall keypair, isptr keypair ->
  force_val (sem_binary_operation' Oadd (tarray tuchar 210) tint
     (eval_field (Tstruct _secp521r1_keypair noattr) _data keypair) (Vint (Int.repr 66))) =
  offset_val 66 keypair.
Proof.
  intros keypair Hp. destruct keypair; try contradiction.
  simpl. rewrite Ptrofs.add_zero. reflexivity.
Qed.

(** ** Branches that are not taken *)

(** Solves the goal for the branch of a test whose condition is false: 1 is not 0, and a
    pointer to memory is not NULL. *)
Ltac sk_dead :=
  solve [ contradiction
        | congruence
        | match goal with
          | H : Int.repr 1 = Int.zero |- _ => solve [inversion H]
          | H : nullval <> nullval |- _ => solve [contradiction H; reflexivity]
          | H : ?p = nullval, Hp : isptr ?p |- _ => solve [rewrite H in Hp; contradiction Hp]
          | H : typed_true _ _ |- _ => solve [inversion H]
          | H : typed_false _ _ |- _ => solve [inversion H]
          | H : typed_true _ ?e, Hp : isptr ?p |- _ =>
              lazymatch e with
              | context [p] => solve [destruct p; try contradiction; inversion H]
              end
          end ].
