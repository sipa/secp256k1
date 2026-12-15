(** What secp521r1_schnorrsig_verify and secp521r1_schnorrsig_sign compute, in terms of the
    algorithms Verify and Sign of the signature scheme (Schnorr.v).

    Verification. The C code checks the parts of the signature ([sig_ok]), computes the
    point R = (- e mod n) P + s G, and compares the parity of its Y coordinate and its X
    coordinate with what the signature encodes. [Verify_parsed] of sp_verify.v is this
    computation with the point s G - e P, and it is Verify of the document for point_to_bytes(P).
    [Verify_eq] says the same with the point as the C code computes it, and [Verify_ge] says
    it for the affine coordinates that the C code holds at its end.

    Signing. The C code does not run the last step of Sign, the verification of the new
    signature, because that step never fails (sp_verify.v). [Sign_eq]: Sign fails exactly if
    the nonce is 0 or not below n, and the signature is otherwise the encoding of k G and of
    k + e d modulo n.

    All statements hold for every function SHA256. *)
From Stdlib Require Import ZArith List Lia Bool Setoid Morphisms.
Require Import VST.zlist.sublist.
Require Import fv521.Fe fv521.fe_field fv521.Sc fv521.curve fv521.cg_group fv521.Ecm.
Require Import fv521.curve_order fv521.conv_b66_lemmas fv521.Schnorr.
Require Import fv521.sp_bytes fv521.sp_group fv521.sp_point fv521.sp_enc fv521.sp_verify.
Import ListNotations.
Local Open Scope Z_scope.

(** * The parts of a signature *)

(** The checks of a signature that need neither the public key nor the message: the header
    byte is in the range 24..31, the X coordinate that the 66 bytes [sig_r66] encode is below
    p, and s < n. This is the definition of the same name of spec_schnorr.v; [sig_r66],
    [enc_x], [enc_par] and [sig_s] there are those of sp_enc.v, sp_point.v and
    sp_verify.v. *)
Definition sig_ok (sig : list Z) : bool :=
  andb (andb (andb (24 <=? Znth 0 sig) (Znth 0 sig <=? 31)) (enc_x (sig_r66 sig) <? p521))
       (sig_s sig <? n521).

(** What [sig_ok] says. *)
Lemma sig_ok_true_iff : forall sig,
  sig_ok sig = true <->
  24 <= Znth 0 sig <= 31 /\ enc_x (sig_r66 sig) < p521 /\ sig_s sig < n521.
Proof.
  intro sig. unfold sig_ok. rewrite !andb_true_iff, !Z.leb_le, !Z.ltb_lt. tauto.
Qed.

(** The 66 bytes [sig_r66] of a signature that passes these checks are bytes, as
    secp521r1_schnorrsig_challenge takes them. *)
Lemma sig_ok_r66 : forall sig, Zlength sig = 131 -> bytes_ok sig -> sig_ok sig = true ->
  Zlength (sig_r66 sig) = 66 /\ bytes_ok (sig_r66 sig).
Proof.
  intros sig Hl Hb Hok. apply sig_ok_true_iff in Hok. destruct Hok as (Hh & _).
  destruct (sig_r66_ok sig Hl Hb Hh) as (L & B & _). auto.
Qed.

(** * Byte arrays *)

(** bytes(66, x) is 66 bytes, as the C functions take them. *)
Lemma bytes66_Zlength : forall x, Zlength (bytes 66 x) = 66.
Proof. intro x. apply Zlength_bytes. lia. Qed.

Lemma bytes_is_bytes : forall l x, Forall (fun b => 0 <= b < 256) (bytes l x).
Proof. intros l x. apply bytes_range. Qed.

(** int(x) of the document is the big-endian value of the bytes, by definition. As a lemma,
    for rewriting where the bytes are an encoding. *)
Lemma int_be_val : forall x, int x = be_val x.
Proof. reflexivity. Qed.

(** The number that the 66 bytes of a number of 521 bits stand for, most significant byte
    first, is that number: what secp521r1_scalar_set_b66_seckey reads from the bytes of
    secp521r1_nonce_derive. *)
Lemma be_val_bytes66 : forall k, 0 <= k < 2 ^ 521 -> be_val (bytes 66 k) = k.
Proof.
  intros k Hk. rewrite <- int_be_val.
  apply int_bytes; [lia | change (8 * 66) with 528; lia].
Qed.

(** * Points and their coordinates *)

(** Affine coordinates of a point that is not infinity are the point. *)
Lemma ge_pt_pt_eq : forall P x y, ge_pt P x y false -> pt_eq (Aff x y) P.
Proof.
  intros [|px py] x y; cbn [ge_pt pt_eq]; [discriminate|]. intros (_ & Hx & Hy). auto.
Qed.

(** The flag of affine coordinates is is_infinite of the point. *)
Lemma ge_pt_is_infinite : forall P x y inf, ge_pt P x y inf -> is_infinite P = inf.
Proof.
  intros [|px py] x y inf; cbn [ge_pt is_infinite]; [congruence|]. intros (-> & _). reflexivity.
Qed.

(** x(P) and y(P) are the representatives in 0..p-1 of affine coordinates. *)
Lemma ge_pt_x_of : forall P x y, ge_pt P x y false -> x_of P = x mod p521.
Proof.
  intros [|px py] x y; cbn [ge_pt x_of]; [discriminate|]. intros (_ & Hx & _).
  symmetry. exact Hx.
Qed.

Lemma ge_pt_y_of : forall P x y, ge_pt P x y false -> y_of P = y mod p521.
Proof.
  intros [|px py] x y; cbn [ge_pt y_of]; [discriminate|]. intros (_ & _ & Hy).
  symmetry. exact Hy.
Qed.

(** point_to_bytes(P) from affine coordinates of P. *)
Lemma ge_pt_point_to_bytes : forall P x y, ge_pt P x y false ->
  point_to_bytes (Aff x y) = point_to_bytes P.
Proof. intros P x y H. apply point_to_bytes_Proper. apply ge_pt_pt_eq. exact H. Qed.

(** A point with affine coordinates is not infinity. *)
Lemma pt_eq_Aff_finite : forall P x y, pt_eq P (Aff x y) -> is_infinite P = false.
Proof. intros [|px py] x y; cbn [pt_eq is_infinite]; [contradiction | reflexivity]. Qed.

(** The parity of an integer as the number 0 or 1, which is what the comparison of the C
    code is about. *)
Lemma odd_mod2 : forall y, y mod 2 = if Z.odd y then 1 else 0.
Proof. intro y. rewrite Zmod_odd. reflexivity. Qed.

(** * Verification *)

Section Verify.

Variable SHA256 : list Z -> list Z.

(** The point that secp521r1_schnorrsig_verify computes with secp521r1_ecmult, for the
    point P of the public key: (- e mod n) P + s G, with the challenge e for the 66 bytes
    [sig_r66] of the signature, point_to_bytes(P) and the message. *)
Definition verify_R (P : point) (m sig : list Z) : point :=
  pt_add (pt_mul ((- challenge SHA256 (sig_r66 sig) (point_to_bytes P) m) mod n521) P)
         (pt_mul (sig_s sig) G521).

(** It is the point s G - e P of [Verify_parsed]: the multiple of P depends only on the
    scalar modulo n, and the sum does not depend on the order. *)
Lemma verify_R_eq : forall P m sig, on_curve P ->
  pt_eq (pt_add (pt_mul (sig_s sig) G521)
           (pt_neg (pt_mul (challenge SHA256 (sig_r66 sig) (point_to_bytes P) m) P)))
        (verify_R P m sig).
Proof.
  intros P m sig HP. unfold verify_R.
  rewrite (pt_mul_mod_n _ P HP), pt_mul_opp. apply pt_add_comm.
Qed.

(** Verify for the encoding of a point P of the curve and a signature of 131 bytes, in
    terms of what the C code computes: the checks of the signature, the point R, and the
    comparison of the parity of y(R) and of x(R) with what the signature encodes. *)
Theorem Verify_eq : forall P m sig, on_curve P -> is_infinite P = false ->
  Zlength sig = 131 -> bytes_ok sig ->
  Verify SHA256 (point_to_bytes P) m sig =
  sig_ok sig && negb (is_infinite (verify_R P m sig)) &&
  ((y_of (verify_R P m sig) mod 2 =? enc_par (sig_r66 sig)) &&
   (x_of (verify_R P m sig) =? enc_x (sig_r66 sig))).
Proof.
  intros P m sig HP IP Hl Hb.
  rewrite (Verify_parsed_eq SHA256 P m sig HP IP Hl Hb).
  pose proof (verify_R_eq P m sig HP) as HR.
  unfold Verify_parsed, sig_ok. cbv zeta.
  rewrite (is_infinite_Proper _ _ HR), (y_of_Proper _ _ HR), (x_of_Proper _ _ HR).
  rewrite !Z.leb_antisym.
  destruct (Znth 0 sig <? 24); [reflexivity|].
  destruct (31 <? Znth 0 sig); [reflexivity|]. cbn [orb negb andb].
  destruct (enc_x (sig_r66 sig) <? p521); [|reflexivity].
  destruct (sig_s sig <? n521); [|reflexivity]. cbn [negb andb].
  destruct (is_infinite (verify_R P m sig)); reflexivity.
Qed.

(** Verify fails if one of the checks of the signature fails. *)
Corollary Verify_not_ok : forall P m sig, on_curve P -> is_infinite P = false ->
  Zlength sig = 131 -> bytes_ok sig -> sig_ok sig = false ->
  Verify SHA256 (point_to_bytes P) m sig = false.
Proof.
  intros P m sig HP IP Hl Hb Hok. rewrite (Verify_eq P m sig HP IP Hl Hb), Hok. reflexivity.
Qed.

(** Verify in terms of the last steps of the C code. After the checks of the signature the
    code holds affine coordinates [x], [y] of R and its flag [inf]. It returns 0 if R is
    infinity, and otherwise the value of

      secp521r1_fe_is_odd(&r.y) == ry_odd && secp521r1_fe_equal(&rx, &r.x)

    where ry_odd is the parity and rx the X coordinate that the 66 bytes [sig_r66] encode,
    and y is normalized. *)
Theorem Verify_ge : forall P m sig x y inf, on_curve P -> is_infinite P = false ->
  Zlength sig = 131 -> bytes_ok sig ->
  sig_ok sig = true -> ge_pt (verify_R P m sig) x y inf ->
  Verify SHA256 (point_to_bytes P) m sig =
  if inf then false
  else ((if Z.odd (y mod p521) then 1 else 0) =? enc_par (sig_r66 sig)) &&
       (enc_x (sig_r66 sig) mod p521 =? x mod p521).
Proof.
  intros P m sig x y inf HP IP Hl Hb Hok HR.
  rewrite (Verify_eq P m sig HP IP Hl Hb), Hok, (ge_pt_is_infinite _ _ _ _ HR).
  destruct inf; [reflexivity|]. cbn [negb andb].
  rewrite (ge_pt_x_of _ _ _ HR), (ge_pt_y_of _ _ _ HR), odd_mod2.
  destruct (sig_ok_r66 sig Hl Hb Hok) as (Lr & Br).
  apply sig_ok_true_iff in Hok. destruct Hok as (_ & Hx & _).
  pose proof (enc_x_range (sig_r66 sig) Lr Br) as Hx0.
  rewrite (Z.mod_small (enc_x (sig_r66 sig)) p521) by lia.
  rewrite (Z.eqb_sym (x mod p521)). reflexivity.
Qed.

End Verify.

(** * Signing *)

Section Sign.

Variable SHA256 : list Z -> list Z.

(** The steps of Sign from "Fail if k = 0 or k >= n" on, for a secret key d in 1..n-1 and a
    nonce k that is not negative: they fail exactly if k is 0 or not below n, and the
    signature is otherwise the encoding of k G and of s = k + e d modulo n. The verification
    at the end never fails. *)
Theorem sign_with_nonce_value : forall d m k, 0 < d < n521 -> 0 <= k ->
  sign_with_nonce SHA256 d m k =
  if (0 <? k) && (k <? n521)
  then Some (sig_to_bytes (pt_mul k G521)
               ((k + challenge SHA256 (point_to_bytes (pt_mul k G521))
                                      (point_to_bytes (pt_mul d G521)) m
                     * d) mod n521))
  else None.
Proof.
  intros d m k Hd Hk.
  destruct (Z.ltb_spec 0 k) as [Hk0 | Hk0]; cbn [andb].
  - destruct (Z.ltb_spec k n521) as [Hkn | Hkn].
    + apply sign_with_nonce_eq; [lia|].
      apply sign_verifies_mod; rewrite Z.mod_small by lia; lia.
    + unfold sign_with_nonce. cbv zeta.
      rewrite (proj2 (Z.leb_le n521 k)) by exact Hkn. rewrite orb_true_r. reflexivity.
  - assert (k = 0) by lia. subst k. unfold sign_with_nonce. cbv zeta.
    rewrite Z.eqb_refl. reflexivity.
Qed.

(** Sign for the encoding of a secret key d in 1..n-1: with the nonce k of the document,
    Sign fails exactly if k is 0 or not below n, and otherwise the signature is the one that
    secp521r1_schnorrsig_sign_inner computes for k. *)
Theorem Sign_eq : forall d m a k, 0 < d < n521 -> default_nonce SHA256 d m a = k ->
  Sign SHA256 (scalar_to_bytes d) m a =
  if (0 <? k) && (k <? n521)
  then Some (sig_to_bytes (pt_mul k G521)
               ((k + challenge SHA256 (point_to_bytes (pt_mul k G521))
                                      (point_to_bytes (pt_mul d G521)) m
                     * d) mod n521))
  else None.
Proof.
  intros d m a k Hd Hk.
  assert (Hk0 : 0 <= k).
  { subst k. unfold default_nonce. cbv zeta. apply Z.mod_pos_bound. lia. }
  rewrite Sign_unfold. rewrite scalar_from_bytes_checked_scalar_to_bytes by lia.
  rewrite (proj2 (Z.eqb_neq d 0)) by lia. cbv zeta. rewrite Hk.
  apply sign_with_nonce_value; assumption.
Qed.

End Sign.

(** The nonce as secp521r1_schnorrsig_sign hands it to secp521r1_schnorrsig_sign_inner:
    secp521r1_scalar_set_b66_seckey gives it modulo n, and secp521r1_scalar_cmov puts 1 in
    its place if it is 0 or not below n. The result is the nonce if it is in 1..n-1, and 1
    otherwise; it is never 0. *)
Lemma nonce_cmov : forall k,
  (if negb ((0 <? k) && (k <? n521)) then 1 else k mod n521) =
  (if (0 <? k) && (k <? n521) then k else 1).
Proof.
  intro k. destruct (Z.ltb_spec 0 k); destruct (Z.ltb_spec k n521); cbn [andb negb];
    try reflexivity.
  apply Z.mod_small. lia.
Qed.

Lemma nonce_cmov_nonzero : forall k, (if (0 <? k) && (k <? n521) then k else 1) <> 0.
Proof.
  intro k. destruct (Z.ltb_spec 0 k); destruct (Z.ltb_spec k n521); cbn [andb]; lia.
Qed.

(** s as secp521r1_schnorrsig_sign_inner computes it, with two reductions modulo n. *)
Lemma sign_s_mod : forall e d k, ((e * d) mod n521 + k) mod n521 = (k + e * d) mod n521.
Proof. intros e d k. rewrite Zplus_mod_idemp_l. f_equal. lia. Qed.
