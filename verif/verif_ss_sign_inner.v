(** secp521r1_schnorrsig_sign_inner (main_impl.h) computes the signature for a nonce that is
    not 0: the steps of Sign of the scheme from "Let R = k G" to "Let sig =". *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.fe_lemmas fv521.spec_group.
Require Import fv521.spec_scalar fv521.sc_lemmas fv521.by_spec fv521.spec_ecmult.
Require Import fv521.spec_hash fv521.spec_ecmult_gen fv521.mem_bytes.
Require Import fv521.group_tac fv521.gs_tac.
Require Import fv521.spec_schnorr fv521.ss_mem.
Require fv521.Schnorr fv521.ss_math.

Definition Gprog : funspecs :=
  [ecmult_gen_ge_spec; declassify_spec; fe_normalize_var_spec; point_serialize_spec;
   schnorrsig_challenge_spec; scalar_mul_spec; scalar_add_spec; schnorrsig_serialize_spec].

(** The functions of the document stay folded: the tactics of Verifiable C must not reduce
    SHA256 of variables. *)
Local Opaque Schnorr.bytes Schnorr.point_to_bytes Schnorr.scalar_to_bytes Schnorr.sig_to_bytes
  Schnorr.challenge sig_bytes.

Lemma body_schnorrsig_sign_inner :
  semax_body Vprog Gprog f_secp521r1_schnorrsig_sign_inner schnorrsig_sign_inner_spec.
Proof.
  start_function.
  rename H into Hbm. rename H0 into Hlm. rename H1 into Lpk. rename H2 into Bpk.
  rename H3 into Hk.
  assert_PROP (0 <= k < n521) as Hkr by entailer!.
  assert_PROP (0 <= d < n521) as Hdr by entailer!.
  assert (Ek : (k =? 0) = false) by (apply Z.eqb_neq; exact Hk).
  (* R = k G, which is not the point at infinity *)
  unfold ctx_at, ctx_base_at. Intros dc.
  match goal with H : field_compatible t_ctx [] ctx |- _ => rename H into FC end.
  rewrite (ctx_hash_addr ctx FC), (ctx_egen_addr ctx FC).
  unfold schnorr_consts. Intros.
  sep_apply (ecmult_gen_consts_intro gv).
  forward_call (offset_val 216 ctx, v_r, kp, shc, Tsh, shk, k, gv).
  Intros vret. destruct vret as [x y]. cbn [fst snd] in *.
  rewrite Ek in *.
  match goal with H : ge_pt (pt_mul k G521) x y false |- _ => rename H into Hxy end.
  unfold ecmult_gen_consts. Intros.
  sep_apply (ctx_at_fold shc dc ctx FC). clear dc.
  unfold ctx_at. Intros.
  forward_call (ctx, v_r, 152, shc).
  sep_apply (ctx_at_join shc ctx).
  (* point_to_bytes(R), of the normalized coordinates *)
  rewrite (ge_rep_m_eq Tsh 1 false 1 false x y false v_r). Intros.
  forward_call (offset_val 0 v_r, Tsh, 1, false, x).
  forward_call (offset_val 72 v_r, Tsh, 1, false, y).
  sep_apply (ge_rep_m_fold Tsh 1 true 1 true x y false v_r).
  forward_call (v_r_buf, v_r, Tsh, Tsh, 1, 1, x, y).
  rewrite (ge_pt_point_to_bytes _ x y Hxy).
  (* e = challenge(point_to_bytes(R), point_to_bytes(P), m) *)
  unfold ctx_at, ctx_base_at. Intros dc. rewrite (ctx_hash_addr ctx FC), (ctx_egen_addr ctx FC).
  forward_call (offset_val 168 ctx, v_e, v_r_buf, msg, pk, shc, Tsh, Tsh, shm, shp,
                Schnorr.point_to_bytes (pt_mul k G521), m, pk66, gv).
  { apply point_to_bytes_is_bytes. }
  sep_apply (ctx_at_fold shc dc ctx FC). clear dc.
  set (e := Schnorr.challenge Sha256.sha256 (Schnorr.point_to_bytes (pt_mul k G521)) pk66 m).
  (* s = k + e d mod n *)
  forward_call (v_e, v_e, dp, Tsh, Tsh, shd, e, d, AliasA, gv); [ cbn [sc_args]; cancel | ].
  cbn [sc_result]. Intros.
  forward_call (v_e, v_e, kp, Tsh, Tsh, shk, (e * d) mod n521, k, AliasA, gv);
    [ cbn [sc_args]; cancel | ].
  cbn [sc_result]. Intros.
  rewrite (ss_math.sign_s_mod e d k).
  unfold ctx_at. Intros.
  forward_call (ctx, v_e, 72, shc).
  sep_apply (ctx_at_join shc ctx).
  (* sig = sig_to_bytes(R, s) *)
  forward_call (sig131, v_r_buf, v_e, sho, Tsh, Tsh, Schnorr.point_to_bytes (pt_mul k G521),
                (k + e * d) mod n521).
  { split; [apply point_to_bytes_is_bytes | apply point_to_bytes_header]. }
  rewrite <- sig_to_bytes_sig_bytes.
  (* the local variables as memory without contents, as the function gives them up *)
  subst e.
  match goal with |- context [scalar_rep Tsh ?s v_e] =>
    sep_apply (scalar_rep_data_at_ Tsh s v_e)
  end.
  sep_apply (ge_rep_m_forget Tsh 1 true 1 true x y false v_r).
  sep_apply (bytes_at_data_at_ Tsh (Schnorr.point_to_bytes (pt_mul k G521)) v_r_buf).
  rewrite point_to_bytes_Zlength.
  sep_apply (schnorr_consts_intro gv).
  entailer!.
Qed.
