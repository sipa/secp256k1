(** secp521r1_nonce_derive satisfies its specification: nonce66 holds the 66 bytes
    bytes(66, int(rand) mod 2^521) for the 66 bytes rand = [nonce_rand].

    The function hashes the auxiliary random data and the public key with the tag of the
    mask, and xors the 66 bytes that secp521r1_xsha256_finalize makes of that hash into the key.
    It hashes the result, the public key and the message with the tag of the nonce, and of
    the 66 bytes that secp521r1_xsha256_finalize makes of that hash it clears the seven top
    bits. Each of the two hashes starts with the four bytes of the length of what follows,
    as xSHA256 of the document has it: 98, and 132 plus the length of the message. *)
Require Import fv521.base fv521.spec_fe fv521.spec_hash fv521.cl_spec fv521.mem_bytes.
Require Import fv521.spec_schnorr.
Require fv521.Sha256 fv521.Schnorr.
Require Import fv521.sn_lemmas fv521.sn_mem fv521.conv_b66_lemmas.

Definition Gprog : funspecs :=
  [sha256_initialize_tagged_spec; write_be32_spec; sha256_write_spec; sha256_clear_spec;
   memclear_explicit_spec; xsha256_finalize_spec].

(** SHA256 stays folded: [simpl] on it for variables does not end in practice. In the proof
    below the tags, every digest and every output of secp521r1_xsha256_finalize are variables
    with a name ([name_val] of sn_lemmas.v). *)
#[local] Opaque Sha256.sha256.

(** ** The tags *)

Lemma tag_aux_length : Zlength tag_aux = 21.
Proof. reflexivity. Qed.

Lemma tag_aux_bytes : is_bytes tag_aux.
Proof. apply utf8_bytes. Qed.

Lemma tag_nonce_length : Zlength tag_nonce = 23.
Proof. reflexivity. Qed.

Lemma tag_nonce_bytes : is_bytes tag_nonce.
Proof. apply utf8_bytes. Qed.

(** What secp521r1_nonce_derive computes before it clears the top bits, with the bytes that
    are hashed grouped in the order in which the C code writes them to the hash object: the
    two digests of a tag, the four bytes of a length, and then one array after the other.
    The lengths are the ones of the inputs of xSHA256: 32 + 66 bytes for the mask, and
    66 + 66 bytes and the message for the nonce. *)
Lemma nonce_rand_eq : forall key66 a pk66 m,
  Zlength key66 = 66 -> Zlength a = 32 -> Zlength pk66 = 66 ->
  nonce_rand key66 a pk66 m =
  xsha256_out
    (((((Sha256.sha256 tag_nonce ++ Sha256.sha256 tag_nonce) ++ be_bytes 4 (132 + Zlength m)) ++
       Schnorr.xor_bytes key66
         (xsha256_out ((((Sha256.sha256 tag_aux ++ Sha256.sha256 tag_aux) ++ be_bytes 4 98) ++ a) ++
                   pk66))) ++
      pk66) ++ m).
Proof.
  intros key66 a pk66 m Lk La Lp.
  cbv beta delta [nonce_rand xsha256_66 Schnorr.bytes]. change (Z.to_nat 4) with 4%nat.
  assert (L1 : Zlength (a ++ pk66) = 98) by (rewrite Zlength_app; lia).
  rewrite L1.
  match goal with |- context [Schnorr.xor_bytes key66 ?p] =>
    assert (L2 : Zlength (Schnorr.xor_bytes key66 p) = 66)
      by (rewrite xor_bytes_length by (rewrite xsha256_out_length; exact Lk); exact Lk)
  end.
  rewrite !Zlength_app, L2, Lp.
  replace (66 + (66 + Zlength m)) with (132 + Zlength m) by lia.
  rewrite <- !app_assoc. reflexivity.
Qed.

(** ** Arguments that can be NULL *)

(** The value of such an argument has the length of its default, and it is bytes. *)
Lemma opt_list_length : forall o d n, opt_len o n -> Zlength d = n -> Zlength (opt_list o d) = n.
Proof. intros [l|] d n Ho Hd; [exact (proj1 Ho) | exact Hd]. Qed.

Lemma opt_list_bytes : forall o d n, opt_len o n -> is_bytes d -> is_bytes (opt_list o d).
Proof. intros [l|] d n Ho Hd; [exact (proj2 Ho) | exact Hd]. Qed.

(** The pointer of such an argument can be compared with NULL. *)
Lemma opt_bytes_at_valid_pointer : forall sh o n p,
  sepalg.nonidentity sh -> opt_len o n -> 0 < n -> opt_bytes_at sh o p |-- valid_pointer p.
Proof.
  intros sh o n p Hsh Ho Hn. destruct o as [l|]; unfold opt_bytes_at.
  - destruct Ho as [Hl _]. apply bytes_at_valid_pointer; [exact Hsh | lia].
  - Intros. subst p. apply valid_pointer_null.
Qed.

#[local] Hint Extern 1 (opt_bytes_at _ _ _ |-- valid_pointer _) =>
  (eapply opt_bytes_at_valid_pointer; [now auto | eassumption | lia]) : valid_pointer.

(** The argument is absent exactly if its pointer is NULL. *)
Lemma opt_bytes_at_null : forall sh o p,
  opt_bytes_at sh o p |-- !! (p = nullval <-> o = None).
Proof.
  intros sh o p. destruct o as [l|]; unfold opt_bytes_at.
  - eapply derives_trans; [apply bytes_at_isptr|]. apply prop_derives. intro Hp.
    split; [|discriminate]. intro E. subst p. simpl in Hp. contradiction.
  - Intros. apply prop_right. split; auto.
Qed.

(** ** The auxiliary random data

    The pointer aux_rand32 != NULL ? aux_rand32 : zero_aux is [aux_ptr]. It points to the 32
    bytes [opt_list a (Zrepeat 0 32)], with the share [aux_share]. *)
Definition aux_ptr (a : option (list Z)) (aux : val) (gv : globals) : val :=
  match a with Some _ => aux | None => gv _zero_aux end.

Definition aux_share (sha : share) (a : option (list Z)) : share :=
  match a with Some _ => sha | None => Ers end.

(** What is left of the argument and of the array of zeros when the array that is hashed is
    taken away. *)
Definition aux_rest (a : option (list Z)) (aux : val) (gv : globals) : mpred :=
  match a with Some _ => zero_aux_at gv | None => !! (aux = nullval) && emp end.

(** The argument and the array of zeros are the array that is hashed and the rest. *)
Lemma aux_split : forall sha a aux gv, opt_len a 32 ->
  (opt_bytes_at sha a aux * zero_aux_at gv)%logic =
  (bytes_at0 (aux_share sha a) (opt_list a (Zrepeat 0 32)) (aux_ptr a aux gv) *
   aux_rest a aux gv)%logic.
Proof.
  intros sha a aux gv Ha.
  destruct a as [l|]; unfold opt_bytes_at, aux_share, aux_ptr, aux_rest, opt_list.
  - destruct Ha as [Hl _]. rewrite bytes_at0_eq by lia. reflexivity.
  - unfold zero_aux_at. rewrite bytes_at0_eq by (rewrite Zlength_Zrepeat; lia).
    apply sepcon_comm.
Qed.

Lemma aux_share_readable : forall sha a, readable_share sha -> readable_share (aux_share sha a).
Proof. intros sha [l|] H; [exact H | apply readable_Ers]. Qed.

Lemma body_nonce_derive : semax_body Vprog Gprog f_secp521r1_nonce_derive nonce_derive_spec.
Proof.
  start_function.
  rename H into Lkey, H0 into Bkey, H1 into Ha, H2 into Lpk, H3 into Bpk, H4 into Bm,
         H5 into Lm.
  pose proof (opt_list_length a (Zrepeat 0 32) 32 Ha ltac:(reflexivity)) as LA.
  pose proof (opt_list_bytes a (Zrepeat 0 32) 32 Ha ltac:(apply is_bytes_Zrepeat; lia)) as BA.
  pose proof (nonce_rand_eq key66 (opt_list a (Zrepeat 0 32)) pk66 m Lkey LA Lpk) as Erand.
  pose proof (Zlength_nonneg m) as Lm0.
  pose proof tag_aux_length as Lta. pose proof tag_aux_bytes as Bta.
  pose proof tag_nonce_length as Ltn. pose proof tag_nonce_bytes as Btn.
  unfold tag_aux_at, tag_nonce_at.
  name_val tag_aux ta Eta. name_val tag_nonce tn Etn.
  (* The four bytes of the two lengths. *)
  assert (W1 : is_word32 98) by (unfold is_word32; lia).
  assert (W2 : is_word32 (132 + Zlength m)) by (unfold is_word32; lia).
  pose proof (Zlength_be_bytes 4 98) as Ll1.
  pose proof (be_bytes_range 4 98) as Bl1.
  pose proof (Zlength_be_bytes 4 (132 + Zlength m)) as Ll2.
  pose proof (be_bytes_range 4 (132 + Zlength m)) as Bl2.
  change (Z.of_nat 4) with 4 in Ll1, Ll2.
  name_val (be_bytes 4 98) l1 El1. name_val (be_bytes 4 (132 + Zlength m)) l2 El2.
  assert (N1 : Zlength l1 <> 0) by lia.
  assert (N2 : Zlength l2 <> 0) by lia.
  rewrite <- (bytes_at0_eq Ers ta _ ltac:(lia)), <- (bytes_at0_eq Ers tn _ ltac:(lia)).
  rewrite <- (bytes_at0_eq shp pk66 pk ltac:(lia)).
  (* The first hash: the mask. *)
  forward_call (hash_ctx, v_sha, gv _secp521r1_schnorrsig_tag_aux, shc, Tsh, Ers, ta, gv).
  { rewrite Lta. entailer!. }
  pose proof (Sha256.sha256_length ta) as Lha.
  name_val (Sha256.sha256 ta) ha Eha.
  (* The length of the input of xSHA256: the 32 bytes of the auxiliary random data and the 66
     bytes of the public key. *)
  forward_call (v_len, Tsh, 98).
  rewrite <- (val_is_eq _ _ El1), <- (bytes_at0_eq Tsh l1 v_len N1).
  forward_call (hash_ctx, v_sha, v_len, shc, Tsh, Tsh, ha ++ ha, l1).
  { rewrite Ll1. entailer!. }
  { rewrite Zlength_app. rep_lia. }
  rewrite (bytes_at0_eq Tsh l1 v_len N1).
  sep_apply (bytes_at_data_at_ Tsh l1 v_len). rewrite Ll1.
  assert_PROP (aux = nullval <-> a = None) as Hnull
    by (sep_apply (opt_bytes_at_null sha a aux); entailer!).
  match goal with |- semax _ (PROPx _ (LOCALx ?L (SEPx ?S))) _ _ =>
    forward_if (PROPx nil (LOCALx (temp _t'1 (aux_ptr a aux gv) :: L) (SEPx S)))
  end.
  { assert (Ea : aux_ptr a aux gv = aux).
    { destruct a; [reflexivity | exfalso; apply H; apply Hnull; reflexivity]. }
    forward. rewrite Ea. entailer!. }
  { assert (Ea : aux_ptr a aux gv = gv _zero_aux).
    { rewrite (proj1 Hnull H). reflexivity. }
    unfold zero_aux_at. forward. unfold zero_aux_at. rewrite Ea. entailer!. }
  sep_apply (derives_refl' _ _ (aux_split sha a aux gv Ha)). Intros.
  forward_call (hash_ctx, v_sha, aux_ptr a aux gv, shc, Tsh, aux_share sha a, (ha ++ ha) ++ l1,
                opt_list a (Zrepeat 0 32)).
  { rewrite LA. entailer!. }
  { split; [apply aux_share_readable; assumption | rewrite !Zlength_app; rep_lia]. }
  sep_apply (derives_refl' _ _ (eq_sym (aux_split sha a aux gv Ha))). Intros.
  forward_call (hash_ctx, v_sha, pk, shc, Tsh, shp,
                ((ha ++ ha) ++ l1) ++ opt_list a (Zrepeat 0 32), pk66).
  { rewrite Lpk. entailer!. }
  { rewrite !Zlength_app. rep_lia. }
  forward_call (hash_ctx, v_sha, v_masked_key, shc, Tsh, Tsh,
                (((ha ++ ha) ++ l1) ++ opt_list a (Zrepeat 0 32)) ++ pk66, gv).
  { rewrite !Zlength_app. rep_lia. }
  pose proof (xsha256_out_length ((((ha ++ ha) ++ l1) ++ opt_list a (Zrepeat 0 32)) ++ pk66))
    as Lp1.
  pose proof (xsha256_out_bytes ((((ha ++ ha) ++ l1) ++ opt_list a (Zrepeat 0 32)) ++ pk66))
    as Bp1.
  name_val (xsha256_out ((((ha ++ ha) ++ l1) ++ opt_list a (Zrepeat 0 32)) ++ pk66)) p1 Ep1.
  (* The xor of the mask and the key: after [i] steps, the first [i] bytes are done. *)
  pose proof (xor_bytes_length key66 p1 ltac:(lia)) as Lt. rewrite Lkey in Lt.
  pose proof (xor_bytes_bytes key66 p1 Bkey Bp1) as Bt.
  assert (Zt : forall i, 0 <= i < 66 ->
            Znth i (Schnorr.xor_bytes key66 p1) = Z.lxor (Znth i p1) (Znth i key66)).
  { intros i Hi. rewrite xor_bytes_Znth by lia. apply Z.lxor_comm. }
  name_val (Schnorr.xor_bytes key66 p1) t Et.
  rewrite (bytes_at_eq Tsh p1 66 v_masked_key Lp1), (bytes_at_eq shk key66 66 key Lkey).
  freeze FR := - (data_at Tsh (tarray tuchar 66) _ v_masked_key)
                 (data_at shk (tarray tuchar 66) _ key).
  match goal with |- semax _ (PROPx _ (LOCALx ?L _)) _ _ =>
    forward_for_simple_bound 66 (EX i : Z,
      PROPx nil (LOCALx L (SEPx
        [FRZL FR;
         data_at Tsh (tarray tuchar 66)
           (map Vint (map Int.repr (sublist 0 i t ++ sublist i 66 p1))) v_masked_key;
         data_at shk (tarray tuchar 66) (map Vint (map Int.repr key66)) key])))
  end.
  { rewrite sublist_nil, (sublist_same 0 66 p1) by lia. cbn [app]. entailer!. }
  { assert (Ev : Znth i (sublist 0 i t ++ sublist i 66 p1) = Znth i p1).
    { rewrite app_Znth2 by (rewrite Zlength_sublist by lia; lia).
      rewrite Zlength_sublist by lia. rewrite Znth_sublist by lia. f_equal. lia. }
    pose proof (bytes_Znth p1 i Bp1 ltac:(lia)) as Hp.
    pose proof (bytes_Znth key66 i Bkey ltac:(lia)) as Hk.
    forward.
    { entailer!. rewrite Ev. rep_lia. }
    rewrite Ev.
    forward.
    { entailer!. rep_lia. }
    forward.
    rewrite xor_byte by assumption. rewrite <- (Zt i ltac:(lia)).
    rewrite !upd_Znth_map, (upd_Znth_next t p1 i 66) by lia.
    entailer!. }
  rewrite sublist_nil, app_nil_r, (sublist_same 0 66 t) by lia.
  thaw FR.
  rewrite <- (bytes_at_eq Tsh t 66 v_masked_key Lt), <- (bytes_at_eq shk key66 66 key Lkey).
  (* The second hash: the 66 bytes of which the nonce is made. *)
  forward_call (hash_ctx, v_sha, gv _secp521r1_schnorrsig_tag_nonce, shc, Tsh, Ers, tn, gv).
  { rewrite Ltn. entailer!. }
  pose proof (Sha256.sha256_length tn) as Lhn.
  name_val (Sha256.sha256 tn) hn Ehn.
  (* The length of the input of xSHA256: the 66 bytes of the masked key, the 66 bytes of the
     public key, and the message. *)
  forward_call (v_len, Tsh, 132 + Zlength m).
  { (* (uint32_t)(66 + 66 + msglen): the sum is below 2^32, so it is its own low 32 bits. *)
    entailer!. simpl. rewrite Int64.Z_mod_modulus_eq, Z.mod_small by rep_lia. reflexivity. }
  rewrite <- (val_is_eq _ _ El2), <- (bytes_at0_eq Tsh l2 v_len N2).
  forward_call (hash_ctx, v_sha, v_len, shc, Tsh, Tsh, hn ++ hn, l2).
  { rewrite Ll2. entailer!. }
  { rewrite Zlength_app. rep_lia. }
  rewrite (bytes_at0_eq Tsh l2 v_len N2).
  sep_apply (bytes_at_data_at_ Tsh l2 v_len). rewrite Ll2.
  rewrite <- (bytes_at0_eq Tsh t v_masked_key ltac:(lia)).
  forward_call (hash_ctx, v_sha, v_masked_key, shc, Tsh, Tsh, (hn ++ hn) ++ l2, t).
  { rewrite Lt. entailer!. }
  { rewrite !Zlength_app. rep_lia. }
  rewrite (bytes_at0_eq Tsh t v_masked_key ltac:(lia)).
  forward_call (hash_ctx, v_sha, pk, shc, Tsh, shp, ((hn ++ hn) ++ l2) ++ t, pk66).
  { rewrite Lpk. entailer!. }
  { rewrite !Zlength_app. rep_lia. }
  forward_call (hash_ctx, v_sha, msg, shc, Tsh, shm, (((hn ++ hn) ++ l2) ++ t) ++ pk66, m).
  { rewrite !Zlength_app. rep_lia. }
  forward_call (hash_ctx, v_sha, nonce, shc, Tsh, sho,
                ((((hn ++ hn) ++ l2) ++ t) ++ pk66) ++ m, gv).
  { rewrite !Zlength_app. rep_lia. }
  pose proof (xsha256_out_length (((((hn ++ hn) ++ l2) ++ t) ++ pk66) ++ m)) as Lr.
  pose proof (xsha256_out_bytes (((((hn ++ hn) ++ l2) ++ t) ++ pk66) ++ m)) as Br.
  name_val (xsha256_out (((((hn ++ hn) ++ l2) ++ t) ++ pk66) ++ m)) r Er.
  (* nonce66[0] &= 1. Until the end the result is the array [r] with another first byte:
     the tactics do not end on bytes(66, int(r) mod 2^521). *)
  pose proof (bytes_Znth r 0 Br ltac:(lia)) as Hr0.
  rewrite (bytes_at_eq sho r 66 nonce Lr).
  forward.
  { entailer!. rep_lia. }
  forward.
  rewrite and1_byte by exact Hr0.
  rewrite !upd_Znth_map.
  assert (Lk : Zlength (upd_Znth 0 r (Znth 0 r mod 2)) = 66)
    by (rewrite upd_Znth_Zlength by lia; exact Lr).
  rewrite <- (bytes_at_eq sho _ 66 nonce Lk).
  (* The secrets on the stack are cleared. *)
  forward_call (v_sha, Tsh).
  sep_apply (bytes_at_memory_block Tsh t v_masked_key). rewrite Lt.
  forward_call (v_masked_key, 66, Tsh).
  rewrite <- (uchars_memory_block Tsh 66 v_masked_key) by lia.
  rewrite Erand, <- (bytes66_mod_521_upd r Lr Br).
  rewrite (bytes_at0_eq Ers ta _ ltac:(lia)), (bytes_at0_eq Ers tn _ ltac:(lia)).
  rewrite (bytes_at0_eq shp pk66 pk ltac:(lia)).
  unfold tag_aux_at, tag_nonce_at. rewrite <- (val_is_eq _ _ Eta), <- (val_is_eq _ _ Etn).
  entailer!.
Qed.
