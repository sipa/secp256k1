(** secp521r1_schnorrsig_sign (main_impl.h) computes Sign of the scheme. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.fe_lemmas fv521.spec_group.
Require Import fv521.spec_scalar fv521.sc_lemmas fv521.by_spec fv521.spec_ecmult.
Require Import fv521.spec_hash fv521.spec_ecmult_gen fv521.mem_bytes.
Require Import fv521.cl_spec.
Require Import fv521.spec_schnorr fv521.ss_mem.
Require fv521.Schnorr fv521.ss_math.

Definition Gprog : funspecs :=
  [ecmult_gen_context_is_built_spec; keypair_load_spec; scalar_get_b66_spec;
   point_serialize_spec; nonce_derive_spec; scalar_set_b66_seckey_spec; scalar_cmov_spec;
   schnorrsig_sign_inner_spec; memczero_spec; scalar_clear_spec; memclear_explicit_spec].

(** The functions of the document stay folded: the tactics of Verifiable C must not reduce
    SHA256 of variables. *)
Local Opaque Schnorr.Sign Schnorr.bytes Schnorr.int Schnorr.point_to_bytes Schnorr.scalar_to_bytes
  Schnorr.sig_to_bytes Schnorr.challenge nonce_rand.

Lemma body_schnorrsig_sign :
  semax_body Vprog Gprog f_secp521r1_schnorrsig_sign schnorrsig_sign_spec.
Proof.
  start_function.
  rename H into Hbm. rename H0 into Hlm. rename H1 into Ha.
  pose proof (Zlength_nonneg m) as Hlm0.
  assert_PROP (isptr sig131) as Hsig by entailer!.
  assert_PROP (isptr keypair /\ 0 < d < n521) as HK by entailer!.
  destruct HK as [Hkp Hd].
  forward.
  (* ARG_CHECK(secp521r1_ecmult_gen_context_is_built(&ctx->secp521r1_ecmult_gen_ctx)) *)
  unfold ctx_at, ctx_base_at. Intros dc.
  match goal with H : field_compatible t_ctx [] ctx |- _ => rename H into FC end.
  rewrite (ctx_hash_addr ctx FC), (ctx_egen_addr ctx FC).
  lazymatch goal with
  | |- semax _ ?P (Ssequence (Sloop _ Sbreak) _) _ =>
      forward_loop P continue: P break: P;
      [ entailer!
      | forward_call (offset_val 216 ctx, shc); forward_if; [ discriminate | forward; entailer! ]
      | forward; entailer! | ]
  end.
  arg_check_ptr.
  arg_check_msg _t'2 m msg.
  (* ARG_CHECK(msglen <= 0xFFFFFFFFul - 132): the message has fewer than 2^32 - 132 bytes *)
  lazymatch goal with
  | |- semax _ ?P (Ssequence (Sloop _ Sbreak) _) _ =>
      forward_loop P continue: P break: P;
      [ entailer!
      | forward_if;
        [ exfalso;
          match goal with
          | H : Int.repr (Z.b2z (negb (Int64.ltu ?c (Int64.repr (Zlength m))))) = Int.zero |- _ =>
              assert (E : Int64.ltu c (Int64.repr (Zlength m)) = false);
              [ change c with (Int64.repr (2 ^ 32 - 133)); unfold Int64.ltu;
                rewrite !Int64.unsigned_repr by rep_lia; apply zlt_false; lia
              | rewrite E in H; discriminate H ]
          end
        | forward; entailer! ]
      | forward; entailer! | ]
  end.
  arg_check_ptr.
  sep_apply (ctx_at_fold shc dc ctx FC). clear dc.
  (* the secret key d and the point d G *)
  unfold schnorr_consts. Intros.
  unfold ctx_at. Intros.
  forward_call (ctx, v_sk, v_pk, keypair, shc, Tsh, Tsh, shk, d, true, gv).
  { cancel. }
  Intros vret. destruct vret as [x y]. cbn [fst snd] in *.
  sep_apply (ctx_at_join shc ctx).
  match goal with H : ge_pt (pt_mul d G521) x y false |- _ => rename H into Hxy end.
  forward.
  forward_call (v_seckey, v_sk, Tsh, Tsh, d).
  rewrite (be_bytes_66 d).
  forward_call (v_pk_buf, v_pk, Tsh, Tsh, 1, 1, x, y).
  rewrite (ge_pt_point_to_bytes _ x y Hxy).
  rewrite Int.and_idem.
  (* the nonce k0: a number of 521 bits, as 66 bytes *)
  unfold ctx_at, ctx_base_at. Intros dc. rewrite (ctx_hash_addr ctx FC), (ctx_egen_addr ctx FC).
  rewrite (msg_at_split shm m msg). Intros.
  forward_call (offset_val 168 ctx, v_nonce66, v_seckey, aux, v_pk_buf, msg,
                shc, Tsh, Tsh, sha, Tsh, shm,
                Schnorr.bytes 66 d, a, Schnorr.point_to_bytes (pt_mul d G521), m, gv).
  { split; [apply bytes_is_bytes | apply point_to_bytes_is_bytes]. }
  sep_apply (ctx_at_fold shc dc ctx FC). clear dc.
  (* From here on the nonce is a variable k0: all that is kept of it is its range, and what
     Sign is in terms of k0. *)
  pose proof (Sign_nonce d m (opt_list a (Zrepeat 0 32)) _ Hd eq_refl) as HS.
  assert (Hk0 : 0 <= Schnorr.int (nonce_rand (Schnorr.bytes 66 d) (opt_list a (Zrepeat 0 32))
                                    (Schnorr.point_to_bytes (pt_mul d G521)) m) mod 2 ^ 521
                < 2 ^ 521) by (apply Z.mod_pos_bound; lia).
  remember (Schnorr.int (nonce_rand (Schnorr.bytes 66 d) (opt_list a (Zrepeat 0 32))
                           (Schnorr.point_to_bytes (pt_mul d G521)) m) mod 2 ^ 521) as k0 eqn:Ek0.
  clear Ek0.
  (* k = k0 mod n, and ret is whether k0 is in 1..n-1 *)
  forward_call (v_k, v_nonce66, Tsh, Tsh, Schnorr.bytes 66 k0, gv).
  { apply bytes_is_bytes. }
  rewrite (be_val_bytes66 k0 Hk0).
  forward.
  match goal with |- context [temp _ret (Vint ?v)] =>
    replace (Vint v) with (bool_int (andb (0 <? k0) (k0 <? n521)))
      by (destruct (andb (0 <? k0) (k0 <? n521)); reflexivity)
  end.
  (* k = 1 if k0 is not in 1..n-1 *)
  rewrite (sc_one_at_eq gv).
  sep_apply (scalar_rep_sc_at Tsh (k0 mod n521) v_k). Intros.
  forward_call (v_k, gv _secp521r1_scalar_one, Tsh, Ers, sc_limbs (k0 mod n521), sc_limbs 1,
                negb (andb (0 <? k0) (k0 <? n521))).
  { destruct (andb (0 <? k0) (k0 <? n521)); entailer!. }
  { split; apply sc_limbs_is_u64. }
  assert (H1 : 0 <= 1 < n521) by (pose proof n521_range; lia).
  assert (Hkm : 0 <= k0 mod n521 < n521) by (apply Z.mod_pos_bound, n521_pos).
  sep_apply (sc_at_cmov Tsh (negb (andb (0 <? k0) (k0 <? n521))) (k0 mod n521) 1 v_k Hkm H1).
  rewrite <- (sc_one_at_eq gv).
  rewrite (ss_math.nonce_cmov k0).
  pose proof (ss_math.nonce_cmov_nonzero k0) as Hk1.
  set (k1 := if andb (0 <? k0) (k0 <? n521) then k0 else 1) in *.
  (* the signature for k *)
  sep_apply (schnorr_consts_intro gv).
  forward_call (ctx, sig131, msg, v_sk, v_pk_buf, v_k, shc, sho, shm, Tsh, Tsh, Tsh, m, d,
                Schnorr.point_to_bytes (pt_mul d G521), k1, gv).
  { apply point_to_bytes_is_bytes. }
  (* zero bytes in its place if k0 is not in 1..n-1 *)
  match goal with |- context [bytes_at sho ?bs sig131] =>
    forward_call (sig131, sho, 131, bs, negb (andb (0 <? k0) (k0 <? n521)))
  end.
  { destruct (andb (0 <? k0) (k0 <? n521)); entailer!. }
  { apply sig_to_bytes_is_bytes. }
  (* the secrets are cleared *)
  sep_apply (scalar_rep_data_at_ Tsh k1 v_k).
  forward_call (v_k, Tsh).
  sep_apply (scalar_rep_data_at_ Tsh d v_sk).
  forward_call (v_sk, Tsh).
  sep_apply (bytes_at_memory_block Tsh (Schnorr.bytes 66 d) v_seckey).
  rewrite bytes66_Zlength.
  forward_call (v_seckey, 66, Tsh).
  sep_apply (bytes_at_memory_block Tsh (Schnorr.bytes 66 k0) v_nonce66).
  rewrite bytes66_Zlength.
  forward_call (v_nonce66, 66, Tsh).
  rewrite <- (uchars_memory_block Tsh 66 v_seckey), <- (uchars_memory_block Tsh 66 v_nonce66)
    by lia.
  sep_apply (ge_rep_m_forget Tsh 1 true 1 true x y false v_pk).
  sep_apply (bytes_at_data_at_ Tsh (Schnorr.point_to_bytes (pt_mul d G521)) v_pk_buf).
  rewrite point_to_bytes_Zlength.
  sep_apply (msg_at_fold shm m msg).
  (* the result is Sign: its signature if k0 is in 1..n-1, and failure otherwise *)
  forward.
  rewrite HS. subst k1.
  destruct (andb (0 <? k0) (k0 <? n521)); cbn [is_some opt_list negb]; entailer!.
Qed.
