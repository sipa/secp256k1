(** Signatures of the scheme of Schnorr.v: what Verify computes, and when it succeeds.
    Everything holds for every function SHA256.

    For a public key that encodes P = d G and a point R = k G, Verify accepts the signature
    (R, s) exactly if s = k + e d modulo n, where e is the challenge ([Verify_sig_to_bytes_mul]).
    With the fact that every point is a multiple of G (sp_group.v) this gives all statements
    about signatures of Schnorr_props.v.

    Verify decodes the point R of a signature and compares s G with R + e P. The C code does
    not decode R: it computes R' = s G - e P and compares its X coordinate and the parity of
    its Y coordinate with what the signature encodes. [Verify_parsed] is that computation,
    and [Verify_parsed_eq] says that it is Verify. *)
From Stdlib Require Import ZArith List Lia Bool Setoid Morphisms.
Require Import VST.zlist.sublist.
Require Import fv521.Fe fv521.fe_field fv521.Sc fv521.curve fv521.cg_group fv521.Ecm.
Require Import fv521.curve_order fv521.conv_b66_lemmas fv521.Schnorr.
Require Import fv521.sp_bytes fv521.sp_group fv521.sp_point fv521.sp_enc.
Import ListNotations.
Local Open Scope Z_scope.

(** ** Equality of points *)

(** [pt_eqb] decides [pt_eq]. *)
Lemma pt_eqb_true_iff : forall P Q, pt_eqb P Q = true <-> pt_eq P Q.
Proof.
  intros [|x y] [|x' y']; unfold pt_eqb; cbn [is_infinite negb andb x_of y_of pt_eq].
  - split; intros _; [exact I | reflexivity].
  - split; [discriminate | contradiction].
  - split; [discriminate | contradiction].
  - rewrite andb_true_iff, !Z.eqb_eq. unfold feq. reflexivity.
Qed.

(** ** The group equation of verification *)

(** s G - e (d G) = k G exactly if s = k + e d modulo n. *)
Lemma schnorr_eq_iff_G : forall s e d k,
  pt_eq (pt_add (pt_mul s G521) (pt_neg (pt_mul e (pt_mul d G521)))) (pt_mul k G521) <->
  s mod n521 = (k + e * d) mod n521.
Proof.
  intros s e d k. pose proof n521_pos as Hn.
  rewrite pt_mul_mul_G521. rewrite <- pt_mul_sub by exact G521_on_curve.
  rewrite (pt_mul_eq_iff G521 (s - e * d) k G521_on_curve G521_not_Inf).
  split.
  - intros [q Hq]. replace s with (k + e * d + q * n521) by lia. apply Z_mod_plus_full.
  - intro H. apply Z.mod_divide; [lia|].
    replace (s - e * d - k) with (s - (k + e * d)) by lia.
    rewrite Zminus_mod, H, Z.sub_diag. apply Z.mod_0_l. lia.
Qed.

(** The same for points P and R that are given as multiples of G. *)
Lemma schnorr_eq_iff : forall P R s e d k,
  pt_eq P (pt_mul d G521) -> pt_eq R (pt_mul k G521) ->
  (pt_eq (pt_add (pt_mul s G521) (pt_neg (pt_mul e P))) R <->
   s mod n521 = (k + e * d) mod n521).
Proof. intros P R s e d k HP HR. rewrite HP, HR. apply schnorr_eq_iff_G. Qed.

(** The point s G - e P is a point of the curve. *)
Lemma verify_point_on_curve : forall P s e, on_curve P ->
  on_curve (pt_add (pt_mul s G521) (pt_neg (pt_mul e P))).
Proof.
  intros P s e HP. apply pt_add_on_curve; [apply pt_mul_on_curve, G521_on_curve|].
  apply pt_neg_on_curve, pt_mul_on_curve. exact HP.
Qed.

(** A = R + B exactly if A - B = R. *)
Lemma pt_sub_eq_iff : forall A B R, on_curve A -> on_curve B -> on_curve R ->
  (pt_eq A (pt_add R B) <-> pt_eq (pt_add A (pt_neg B)) R).
Proof.
  intros A B R HA HB HR. pose proof (pt_neg_on_curve B HB) as HN. split; intro H.
  - rewrite H. rewrite <- pt_add_assoc by assumption.
    rewrite pt_add_neg_r. apply pt_add_Inf_r.
  - rewrite <- H. rewrite <- pt_add_assoc by assumption.
    rewrite pt_add_neg_l. symmetry. apply pt_add_Inf_r.
Qed.

(** "Fail if s G <> R + e P": the equation of Verify, as the one for s G - e P. *)
Lemma verify_eq_iff : forall P R s e, on_curve P -> on_curve R ->
  (pt_eq (pt_mul s G521) (pt_add R (pt_mul e P)) <->
   pt_eq (pt_add (pt_mul s G521) (pt_neg (pt_mul e P))) R).
Proof.
  intros P R s e HP HR. apply pt_sub_eq_iff; [apply pt_mul_on_curve, G521_on_curve | | exact HR].
  apply pt_mul_on_curve. exact HP.
Qed.

(** ** Public keys *)

(** The pseudocode of PubKey with the steps of scalar_from_bytes_nonzero_checked. *)
Lemma PubKey_unfold : forall sk,
  PubKey sk =
  match scalar_from_bytes_checked sk with
  | None => None
  | Some d => if d =? 0 then None else Some (point_to_bytes (pt_mul d G521))
  end.
Proof.
  intro sk. unfold PubKey, scalar_from_bytes_nonzero_checked.
  destruct (scalar_from_bytes_checked sk) as [d|]; [|reflexivity].
  destruct (d =? 0); reflexivity.
Qed.

(** What PubKey returns if it succeeds, and when it fails. *)
Lemma PubKey_inv : forall sk pk, PubKey sk = Some pk ->
  exists d, scalar_from_bytes_checked sk = Some d /\ d <> 0 /\
            pk = point_to_bytes (pt_mul d G521).
Proof.
  intros sk pk H. rewrite PubKey_unfold in H.
  destruct (scalar_from_bytes_checked sk) as [d|]; [|discriminate].
  destruct (Z.eqb_spec d 0) as [|H0]; [discriminate|].
  apply Some_inj in H. exists d. auto.
Qed.

Lemma PubKey_none_iff : forall sk,
  PubKey sk = None <-> scalar_from_bytes_checked sk = None \/ scalar_from_bytes_checked sk = Some 0.
Proof.
  intro sk. rewrite PubKey_unfold. destruct (scalar_from_bytes_checked sk) as [d|]; [|tauto].
  destruct (Z.eqb_spec d 0) as [H0|H0].
  - subst d. tauto.
  - split; [discriminate|]. intros [H | H]; [discriminate|]. apply Some_inj in H. contradiction.
Qed.

(** d G is not infinity for d in 1..n-1. *)
Lemma pt_mul_G521_finite : forall d, 0 < d < n521 -> is_infinite (pt_mul d G521) = false.
Proof.
  intros d Hd. apply is_infinite_false_iff. apply pt_mul_G521_not_Inf.
  rewrite Z.mod_small by lia. lia.
Qed.

Section Scheme.

Variable SHA256 : list Z -> list Z.

(** ** Verification *)

(** What a signature that Verify accepts consists of: the steps of Verify as a
    proposition. *)
Lemma Verify_true_iff : forall pk m sig,
  Verify SHA256 pk m sig = true <->
  exists P R s, point_from_bytes pk = Some P /\ sig_from_bytes sig = Some (R, s) /\
    pt_eq (pt_mul s G521)
      (pt_add R (pt_mul (challenge SHA256 (point_to_bytes R) (point_to_bytes P) m) P)).
Proof.
  intros pk m sig. unfold Verify. split.
  - intro H. destruct (point_from_bytes pk) as [P|]; [|discriminate].
    destruct (sig_from_bytes sig) as [[R s]|]; [|discriminate]. cbv zeta in H.
    destruct (pt_eqb _ _) eqn:E in H; [|discriminate]. apply pt_eqb_true_iff in E.
    exists P, R, s. auto.
  - intros (P & R & s & -> & -> & E). cbv zeta. apply pt_eqb_true_iff in E.
    rewrite E. reflexivity.
Qed.

(** For the encoding of a point R of the curve and an s < n: Verify accepts exactly if
    s G = R + e P. *)
Lemma Verify_sig_to_bytes_iff : forall pk m P R s,
  point_from_bytes pk = Some P -> on_curve R -> is_infinite R = false -> 0 <= s < n521 ->
  (Verify SHA256 pk m (sig_to_bytes R s) = true <->
   pt_eq (pt_mul s G521)
     (pt_add R (pt_mul (challenge SHA256 (point_to_bytes R) (point_to_bytes P) m) P))).
Proof.
  intros pk m P R s HP HR IR Hs.
  destruct (sig_from_bytes_sig_to_bytes_ex R s HR IR Hs) as (R' & HD & ER).
  rewrite Verify_true_iff. split.
  - intros (P0 & R0 & s0 & HP0 & HD0 & E).
    rewrite HP in HP0. apply Some_inj in HP0. subst P0.
    rewrite HD in HD0. apply Some_inj in HD0. injection HD0 as <- <-.
    rewrite (point_to_bytes_Proper _ _ ER) in E. rewrite ER in E. exact E.
  - intro E. exists P, R', s. split; [exact HP | split; [exact HD|]].
    rewrite (point_to_bytes_Proper _ _ ER). rewrite ER. exact E.
Qed.

(** For P = d G and R = k G: Verify accepts exactly if s = k + e d modulo n. *)
Lemma Verify_sig_to_bytes_mul : forall pk m P R d k s,
  point_from_bytes pk = Some P -> pt_eq P (pt_mul d G521) ->
  pt_eq R (pt_mul k G521) -> is_infinite R = false -> 0 <= s < n521 ->
  (Verify SHA256 pk m (sig_to_bytes R s) = true <->
   s = (k + challenge SHA256 (point_to_bytes R) (point_to_bytes P) m * d) mod n521).
Proof.
  intros pk m P R d k s HP HPd HRk IR Hs.
  assert (HR : on_curve R) by (rewrite HRk; apply pt_mul_on_curve, G521_on_curve).
  assert (HPc : on_curve P) by (rewrite HPd; apply pt_mul_on_curve, G521_on_curve).
  rewrite (Verify_sig_to_bytes_iff pk m P R s HP HR IR Hs).
  rewrite (verify_eq_iff P R s _ HPc HR).
  rewrite (schnorr_eq_iff P R s _ d k HPd HRk).
  rewrite (Z.mod_small s) by exact Hs. reflexivity.
Qed.

(** ** Signing *)

(** The pseudocode of Sign with the steps of scalar_from_bytes_nonzero_checked. *)
Lemma Sign_unfold : forall sk m a,
  Sign SHA256 sk m a =
  match scalar_from_bytes_checked sk with
  | None => None
  | Some d =>
      if d =? 0 then None else sign_with_nonce SHA256 d m (default_nonce SHA256 d m a)
  end.
Proof.
  intros sk m a. unfold Sign, scalar_from_bytes_nonzero_checked.
  destruct (scalar_from_bytes_checked sk) as [d|]; [|reflexivity].
  destruct (d =? 0); reflexivity.
Qed.

(** The steps of Sign from "Fail if k = 0 or k >= n" on give the signature, if Verify
    accepts it. *)
Lemma sign_with_nonce_eq : forall d m k, 0 < k < n521 ->
  Verify SHA256 (point_to_bytes (pt_mul d G521)) m
    (sig_to_bytes (pt_mul k G521)
       ((k + challenge SHA256 (point_to_bytes (pt_mul k G521))
                              (point_to_bytes (pt_mul d G521)) m * d)
        mod n521)) = true ->
  sign_with_nonce SHA256 d m k =
  Some (sig_to_bytes (pt_mul k G521)
          ((k + challenge SHA256 (point_to_bytes (pt_mul k G521))
                                 (point_to_bytes (pt_mul d G521)) m * d)
           mod n521)).
Proof.
  intros d m k Hk HV. unfold sign_with_nonce. cbv zeta. rewrite HV.
  rewrite (proj2 (Z.eqb_neq k 0)) by lia. rewrite (proj2 (Z.leb_gt n521 k)) by lia.
  reflexivity.
Qed.

(** Verify accepts it, for every secret key d and every nonce k that are not 0 modulo n. *)
Lemma sign_verifies_mod : forall d m k, d mod n521 <> 0 -> k mod n521 <> 0 ->
  Verify SHA256 (point_to_bytes (pt_mul d G521)) m
    (sig_to_bytes (pt_mul k G521)
       ((k + challenge SHA256 (point_to_bytes (pt_mul k G521))
                              (point_to_bytes (pt_mul d G521)) m * d)
        mod n521)) = true.
Proof.
  intros d m k Hd Hk.
  assert (HP : on_curve (pt_mul d G521)) by apply pt_mul_on_curve, G521_on_curve.
  assert (IP : is_infinite (pt_mul d G521) = false)
    by (apply is_infinite_false_iff, pt_mul_G521_not_Inf; exact Hd).
  assert (IR : is_infinite (pt_mul k G521) = false)
    by (apply is_infinite_false_iff, pt_mul_G521_not_Inf; exact Hk).
  destruct (point_from_bytes_point_to_bytes_ex _ HP IP) as (P' & HP' & EP).
  apply (Verify_sig_to_bytes_mul _ m P' (pt_mul k G521) d k _ HP' EP (reflexivity _) IR).
  - apply Z.mod_pos_bound. exact n521_pos.
  - rewrite (point_to_bytes_Proper _ _ EP). reflexivity.
Qed.

End Scheme.

(** ** Verification as the C code computes it *)

(** The bits of the header byte of a signature, in the two encodings that it is taken
    apart into. *)
Lemma hdr_bits : forall h, 24 <= h <= 31 ->
  Z.land h 11 mod 2 = h mod 2 /\ (Z.land h 11 / 2) mod 2 = (h / 2) mod 2 /\
  (Z.land h 20 - 16) / 4 = (h / 4) mod 2.
Proof.
  intros h Hh.
  assert (H : h = 24 \/ h = 25 \/ h = 26 \/ h = 27 \/ h = 28 \/ h = 29 \/ h = 30 \/ h = 31)
    by lia.
  repeat (destruct H as [H | H]; [subst h; repeat split; reflexivity|]).
  subst h. repeat split; reflexivity.
Qed.

(** The s of a signature of 131 bytes: bit 2 of the header byte is its top bit, above the
    last 65 bytes. *)
Definition sig_s (sig : list Z) : Z :=
  2 ^ 520 * ((Znth 0 sig / 4) mod 2) + int (sublist 66 131 sig).

Lemma sig_s_range : forall sig, Zlength sig = 131 -> bytes_ok sig -> 0 <= sig_s sig < 2 ^ 521.
Proof.
  intros sig Hl Hb.
  pose proof (int_range (sublist 66 131 sig) (Forall_sublist _ 66 131 sig Hb)) as H.
  rewrite Zlength_sublist in H by lia. change (8 * (131 - 66)) with 520 in H.
  pose proof (Z.mod_pos_bound (Znth 0 sig / 4) 2 ltac:(lia)). unfold sig_s. lia.
Qed.

(** It is what scalar_from_bytes_checked reads from the encoding [sig_s66]. *)
Lemma scalar_from_bytes_checked_sig_s66 : forall sig, Zlength sig = 131 -> bytes_ok sig ->
  24 <= Znth 0 sig <= 31 ->
  scalar_from_bytes_checked (sig_s66 sig) = if n521 <=? sig_s sig then None else Some (sig_s sig).
Proof.
  intros sig Hl Hb Hh.
  destruct (sig_s66_ok sig Hl Hb Hh) as (Ls & Bs & Hsh).
  rewrite scalar_from_bytes_checked_eq by lia.
  assert (E : 2 ^ 520 * ((Znth 0 (sig_s66 sig) - 16) / 4) + int (sublist 1 66 (sig_s66 sig))
              = sig_s sig).
  { unfold sig_s, sig_s66. rewrite Znth_0_cons, sublist_1_cons.
    rewrite (sublist_same 0 (66 - 1)) by (rewrite ?Zlength_sublist; lia).
    rewrite (proj2 (proj2 (hdr_bits _ Hh))). reflexivity. }
  rewrite E. destruct Hsh as [-> | ->]; reflexivity.
Qed.

(** The X coordinate and the parity in the encoding [sig_r66], from the header byte of the
    signature. *)
Lemma enc_x_sig_r66 : forall sig, Zlength sig = 131 -> 24 <= Znth 0 sig <= 31 ->
  enc_x (sig_r66 sig) = 2 ^ 520 * (Znth 0 sig mod 2) + int (sublist 1 66 sig).
Proof.
  intros sig Hl Hh. unfold enc_x, sig_r66. rewrite Znth_0_cons, sublist_1_cons.
  rewrite (proj1 (hdr_bits _ Hh)).
  rewrite (sublist_same (1 - 1) (66 - 1)) by (rewrite ?Zlength_sublist; lia). reflexivity.
Qed.

Lemma enc_par_sig_r66 : forall sig, 24 <= Znth 0 sig <= 31 ->
  enc_par (sig_r66 sig) = (Znth 0 sig / 2) mod 2.
Proof.
  intros sig Hh. unfold enc_par, sig_r66. rewrite Znth_0_cons.
  apply (proj1 (proj2 (hdr_bits _ Hh))).
Qed.

(** Verify for a public key that encodes the point [P] and a signature of 131 bytes, as the
    C code computes it: the header byte must be in the range 24..31; [sig_r66] is
    point_to_bytes(R), which is hashed, and its X coordinate must be below p; s must be below n;
    and the point s G - e P must not be infinity and must have the X coordinate and the
    parity of the Y coordinate that [sig_r66] encodes. *)
Definition Verify_parsed (SHA256 : list Z -> list Z) (P : point) (m sig : list Z) : bool :=
  if (Znth 0 sig <? 24) || (31 <? Znth 0 sig) then false else
  if p521 <=? enc_x (sig_r66 sig) then false else
  if n521 <=? sig_s sig then false else
  let e := challenge SHA256 (sig_r66 sig) (point_to_bytes P) m in
  let R := pt_add (pt_mul (sig_s sig) G521) (pt_neg (pt_mul e P)) in
  if is_infinite R then false else
  (y_of R mod 2 =? enc_par (sig_r66 sig)) && (x_of R =? enc_x (sig_r66 sig)).

Lemma Verify_parsed_eq : forall SHA256 P m sig, on_curve P -> is_infinite P = false ->
  Zlength sig = 131 -> bytes_ok sig ->
  Verify SHA256 (point_to_bytes P) m sig = Verify_parsed SHA256 P m sig.
Proof.
  intros SHA256 P m sig HP IP Hl Hb.
  destruct (point_from_bytes_point_to_bytes_ex P HP IP) as (P' & HP' & EP).
  apply eq_true_iff_eq. rewrite Verify_true_iff. unfold Verify_parsed.
  destruct (Z.ltb_spec (Znth 0 sig) 24) as [H24|H24].
  { cbn [orb]. split; [|discriminate]. intros (P0 & R & s & _ & HD & _).
    destruct (sig_from_bytes_inv sig R s ltac:(lia) HD) as (Hh & _). lia. }
  destruct (Z.ltb_spec 31 (Znth 0 sig)) as [H31|H31].
  { cbn [orb]. split; [|discriminate]. intros (P0 & R & s & _ & HD & _).
    destruct (sig_from_bytes_inv sig R s ltac:(lia) HD) as (Hh & _). lia. }
  cbn [orb]. assert (Hh : 24 <= Znth 0 sig <= 31) by lia.
  destruct (sig_r66_ok sig Hl Hb Hh) as (Lr & Br & Hr).
  pose proof (scalar_from_bytes_checked_sig_s66 sig Hl Hb Hh) as HS.
  destruct (Z.leb_spec p521 (enc_x (sig_r66 sig))) as [Hu|Hu].
  { split; [|discriminate]. intros (P0 & R & s & _ & HD & _).
    destruct (sig_from_bytes_inv sig R s ltac:(lia) HD) as (_ & HR & _).
    pose proof (point_from_bytes_x _ R Lr Br HR) as Ex. pose proof (x_of_range R). lia. }
  destruct (Z.leb_spec n521 (sig_s sig)) as [Hs|Hs].
  { split; [|discriminate]. intros (P0 & R & s & _ & HD & _).
    destruct (sig_from_bytes_inv sig R s ltac:(lia) HD) as (_ & _ & HS0). congruence. }
  cbv zeta.
  set (e := challenge SHA256 (sig_r66 sig) (point_to_bytes P) m).
  set (R' := pt_add (pt_mul (sig_s sig) G521) (pt_neg (pt_mul e P))).
  assert (HR'c : on_curve R') by (apply verify_point_on_curve; exact HP).
  split.
  - intros (P0 & R & s & HP0 & HD & E).
    rewrite HP' in HP0. apply Some_inj in HP0. subst P0.
    destruct (sig_from_bytes_inv sig R s ltac:(lia) HD) as (_ & HR & HS0).
    rewrite HS in HS0. apply Some_inj in HS0. subst s.
    destruct (point_from_bytes_some_enc _ R Lr Br HR) as (HRc & IR & ER).
    rewrite ER, (point_to_bytes_Proper _ _ EP) in E. fold e in E. rewrite EP in E.
    apply (verify_eq_iff P R (sig_s sig) e HP HRc) in E. fold R' in E.
    rewrite (is_infinite_Proper _ _ E), IR.
    rewrite (y_of_Proper _ _ E), (x_of_Proper _ _ E).
    rewrite (point_from_bytes_y_parity _ R Lr Br HR), (point_from_bytes_x _ R Lr Br HR).
    rewrite !Z.eqb_refl.
    reflexivity.
  - destruct (is_infinite R') eqn:IR'; [discriminate|].
    intro H. apply andb_true_iff in H. destruct H as [Hy Hx]. apply Z.eqb_eq in Hy, Hx.
    destruct (point_from_bytes_is_some (sig_r66 sig) (y_of R') Lr Br Hr Hu) as [R HR].
    { rewrite <- Hx. rewrite <- (pt_eq_Aff_coords R' IR'). exact HR'c. }
    destruct (point_from_bytes_some_enc _ R Lr Br HR) as (HRc & IR & ER).
    assert (ERR : pt_eq R' R).
    { apply same_x_parity; try assumption.
      - rewrite (point_from_bytes_x _ R Lr Br HR). exact Hx.
      - rewrite (point_from_bytes_y_parity _ R Lr Br HR). exact Hy. }
    exists P', R, (sig_s sig). split; [exact HP' | split].
    + rewrite sig_from_bytes_eq by lia.
      rewrite (proj2 (Z.ltb_ge _ _)), (proj2 (Z.ltb_ge _ _)) by lia. cbn [orb].
      rewrite HR, HS. reflexivity.
    + rewrite ER, (point_to_bytes_Proper _ _ EP). fold e. rewrite EP.
      apply (verify_eq_iff P R (sig_s sig) e HP HRc). exact ERR.
Qed.
