(** secp521r1_pubkey_load and secp521r1_pubkey_save (src/modules/secp521r1/main_impl.h) satisfy
    their specifications. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.by_spec.
Require Import fv521.spec_schnorr fv521.sb_point.

Definition Gprog : funspecs := [fe_is_zero_spec; ge_to_bytes_spec; ge_from_bytes_spec].

Lemma body_pubkey_save : semax_body Vprog Gprog f_secp521r1_pubkey_save pubkey_save_spec.
Proof.
  start_function.
  forward_call (buf, a, shb, sha, mx, nx, my, ny, x, y, inf).
  entailer!.
Qed.

(** The coordinates of the public key object are those of a point of the curve: the Y
    coordinate is not 0, and the branch of ARG_CHECK that calls the callback is not taken. *)
Lemma body_pubkey_load : semax_body Vprog Gprog f_secp521r1_pubkey_load pubkey_load_spec.
Proof.
  start_function.
  unfold pubkey_at. Intros x y. rename H into HP, H0 into HC.
  forward_call (ge, data, shg, shd, x, y).
  (* ARG_CHECK(!secp521r1_fe_is_zero(&ge->x) || !secp521r1_fe_is_zero(&ge->y)) *)
  forward_loop
    (PROP () LOCAL (temp _ctx ctx; temp _ge ge; temp _data144 data)
     SEP (ctx_base_at shc ctx; ge_rep_m shg 1 true 1 true x y false ge; ge_bytes_rep shd x y data))
    continue:
    (PROP () LOCAL (temp _ctx ctx; temp _ge ge; temp _data144 data)
     SEP (ctx_base_at shc ctx; ge_rep_m shg 1 true 1 true x y false ge; ge_bytes_rep shd x y data))
    break:
    (PROP () LOCAL (temp _ctx ctx; temp _ge ge; temp _data144 data)
     SEP (ctx_base_at shc ctx; ge_rep_m shg 1 true 1 true x y false ge; ge_bytes_rep shd x y data)).
  { entailer!. }
  { unfold ge_rep_m. Intros.
    forward_call (offset_val 0 ge, shg, 1, x).
    forward_if
      (PROP ()
       LOCAL (temp _t'2 (Vint (Int.repr 1)); temp _ctx ctx; temp _ge ge; temp _data144 data)
       SEP (ctx_base_at shc ctx; ge_rep_m shg 1 true 1 true x y false ge;
            ge_bytes_rep shd x y data)).
    - forward. unfold ge_rep_m. entailer!.
    - forward_call (offset_val 72 ge, shg, 1, y).
      rewrite (on_curve_y_nonzero P x y HP HC).
      forward. unfold ge_rep_m. entailer!.
    - forward_if.
      + discriminate.
      + forward. entailer!. }
  { forward. entailer!. }
  forward.
  Exists x y.
  unfold pubkey_at. Exists x y.
  pose proof (pubkey_coords_ge_pt P x y HP).
  entailer!.
Qed.
