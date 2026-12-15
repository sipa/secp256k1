(** secp521r1_schnorrsig_verify (main_impl.h) computes Verify of the scheme. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.fe_lemmas fv521.spec_group.
Require Import fv521.spec_scalar fv521.sc_lemmas fv521.by_spec fv521.spec_ecmult.
Require Import fv521.spec_hash fv521.spec_ecmult_gen fv521.mem_bytes.
Require Import fv521.group_tac fv521.gs_tac fv521.gb_spec.
Require Import fv521.spec_schnorr fv521.ss_mem.
Require fv521.Schnorr.

Definition Gprog : funspecs :=
  [pubkey_load_spec; schnorrsig_parse_spec; point_serialize_spec; schnorrsig_challenge_spec;
   scalar_negate_spec; gej_set_ge_spec; ecmult_spec; ge_set_gej_var_spec; ge_is_infinity_spec;
   fe_normalize_var_spec; fe_is_odd_spec; fe_equal_spec].

(** The functions of the document stay folded: the tactics of Verifiable C must not reduce
    SHA256 of variables. *)
Local Opaque Schnorr.Verify Schnorr.point_to_bytes Schnorr.challenge sig_r66 sig_s sig_ok enc_x
  enc_par.

(** Before a return: the local variables as memory without contents, as the function gives
    them up. *)
Ltac verify_locals :=
  repeat match goal with
  | |- context [scalar_rep Tsh ?x ?p :: _] => sep_apply (scalar_rep_data_at_ Tsh x p)
  | |- context [gej_rep Tsh ?x ?y ?z ?i ?p :: _] => sep_apply (gej_rep_forget Tsh x y z i p)
  | |- context [ge_rep_m Tsh ?mx ?nx ?my ?ny ?x ?y ?i ?p :: _] =>
      sep_apply (ge_rep_m_forget Tsh mx nx my ny x y i p)
  | |- context [fe_rep Tsh ?mx ?nx ?x ?p :: _] => sep_apply (fe_rep_forget Tsh mx nx x p)
  | |- context [bytes_at Tsh ?bs ?p :: _] => sep_apply (bytes_at_data_at_ Tsh bs p)
  end.

(** After a return: the postcondition of the specification. *)
Ltac verify_post :=
  rewrite ?point_to_bytes_Zlength;
  try match goal with H : Zlength (sig_r66 _) = 66 |- _ => rewrite H end;
  unfold schnorr_consts; entailer!.

Lemma body_schnorrsig_verify :
  semax_body Vprog Gprog f_secp521r1_schnorrsig_verify schnorrsig_verify_spec.
Proof.
  start_function.
  rename H into Hl. rename H0 into Hb. rename H1 into Hbm. rename H2 into Hlm.
  assert_PROP (isptr sig131) as Hsig by entailer!.
  assert_PROP (isptr pubkey /\ on_curve P /\ Schnorr.is_infinite P = false) as HP by entailer!.
  destruct HP as (Hpub & HP & IP).
  arg_check_ptr.
  arg_check_msg _t'1 m msg.
  arg_check_ptr.
  (* the point of the public key *)
  forward_call (ctx, v_pk, pubkey, shc, Tsh, shp, P).
  Intros vret. destruct vret as [x y]. cbn [fst snd] in *.
  match goal with H : ge_pt P x y false |- _ => rename H into Hxy end.
  forward_if; [discriminate|].
  (* the parts of the signature *)
  unfold schnorr_consts. Intros.
  forward_call (v_r_buf, v_rx, v_ry_odd, v_s, sig131, Tsh, Tsh, Tsh, Tsh, shs, sig, gv).
  destruct (sig_ok sig) eqn:Hok.
  2: { (* a signature that is not accepted *)
       forward_if; [|match goal with H : _ <> _ |- _ => exfalso; apply H; reflexivity end].
       Intros.
       verify_locals.
       forward.
       rewrite (Verify_not_ok P m sig HP IP Hl Hb Hok).
       verify_post. }
  forward_if; [discriminate|].
  Intros.
  destruct (sig_r66_bytes sig Hl Hb Hok) as [Lr Br].
  (* e = challenge(point_to_bytes(R), point_to_bytes(P), m) *)
  forward_call (v_pk_buf, v_pk, Tsh, Tsh, 1, 1, x, y).
  rewrite (ge_pt_point_to_bytes P x y Hxy).
  unfold ctx_base_at. Intros dc.
  match goal with H : field_compatible t_ctx [] ctx |- _ => rename H into FC end.
  rewrite (ctx_hash_addr ctx FC).
  rewrite (msg_at_split shm m msg). Intros.
  forward_call (offset_val 168 ctx, v_e, v_r_buf, msg, v_pk_buf, shc, Tsh, Tsh, shm, Tsh,
                sig_r66 sig, m, Schnorr.point_to_bytes P, gv).
  { apply point_to_bytes_is_bytes. }
  sep_apply (ctx_base_at_fold shc dc ctx FC).
  sep_apply (msg_at_fold shm m msg).
  set (e := Schnorr.challenge Sha256.sha256 (sig_r66 sig) (Schnorr.point_to_bytes P) m).
  (* R = (- e) P + s G *)
  forward_call (v_e, v_e, Tsh, Tsh, e, true, gv); [ fe_side .. | ].
  forward_call (v_pkj, v_pk, Tsh, Tsh, 1, true, 1, true, x, y, false).
  sep_apply (gej_rep_m_weaken Tsh 1 true 1 true 1 true x y 1 false v_pkj); [lia .. | ].
  sep_apply (ecmult_consts_intro gv).
  forward_call (v_rj, v_pkj, v_e, v_s, Tsh, Tsh, Tsh, Tsh, P, x, y, 1, false,
                (- e) mod n521, sig_s sig, false, true, gv).
  { apply ge_pt_gej_pt. exact Hxy. }
  unfold gej_is. Intros c. destruct c as [[[X Y] Zc] inf]. cbn [gej_at].
  match goal with Hc : gej_pt_of _ _ |- _ => cbn [gej_pt_of] in Hc; rename Hc into HR end.
  unfold ecmult_consts. Intros.
  (* its affine coordinates *)
  forward_call (v_r, v_rj, Tsh, Tsh, X, Y, Zc, inf, gv).
  Intros vret. destruct vret as [[[[xr yr] X'] Y'] Z']. cbn [fst snd] in *.
  match goal with Hc : forall Q : point, _ |- _ => destruct (Hc _ HR) as [Hge _] end.
  subst e.
  forward_call (v_r, Tsh, 1, false, 1, false, xr, yr, inf).
  destruct inf.
  { (* R is the point at infinity *)
    forward_if; [|match goal with H : _ = _ |- _ => discriminate H end].
    verify_locals.
    forward.
    rewrite (Verify_ge P m sig xr yr true HP IP Hl Hb Hok Hge).
    verify_post. }
  forward_if; [contradiction|].
  rewrite (ge_rep_m_eq Tsh 1 false 1 false xr yr false v_r). Intros.
  (* the parity of R.y is that of the signature, and R.x is the x coordinate of the signature *)
  forward_call (offset_val 72 v_r, Tsh, 1, false, yr).
  forward_call (offset_val 72 v_r, Tsh, 1, yr).
  forward.
  forward_if (temp _t'6 (bool_int
     (andb ((if Z.odd (yr mod p521) then 1 else 0) =? enc_par (sig_r66 sig))
           (enc_x (sig_r66 sig) mod p521 =? xr mod p521)))).
  { forward_call (v_rx, offset_val 0 v_r, Tsh, Tsh, 1, true, enc_x (sig_r66 sig), 1, false, xr).
    forward.
    entailer!.
    symmetry. apply parity_test_true; [apply enc_par_range | assumption]. }
  { forward. entailer!. symmetry. apply parity_test_false. assumption. }
  sep_apply (ge_rep_m_fold Tsh 1 false 1 true xr yr false v_r).
  verify_locals.
  forward.
  rewrite (Verify_ge P m sig xr yr false HP IP Hl Hb Hok Hge).
  verify_post.
Qed.
