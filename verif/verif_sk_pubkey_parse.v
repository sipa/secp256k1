(** secp521r1_ec_pubkey_parse (src/modules/secp521r1/main_impl.h) satisfies
    [ec_pubkey_parse_spec]: the public key object for point_from_bytes(input66) of the document, or
    144 zero bytes if point_from_bytes fails. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.fe_lemmas fv521.spec_group.
Require Import fv521.by_spec fv521.mem_bytes fv521.spec_schnorr.
Require Import fv521.sk_keys fv521.sk_mem.
(* The specification of secp521r1_ge_is_in_correct_subgroup is in the file of its proof. *)
Require Import fv521.verif_gs_storage.

(** The square root is a power with the exponent 2^519, point_from_bytes has it, and the X
    coordinate that the 66 bytes encode has the factor 2^520: all stay folded. *)
#[local] Opaque fsqrt Schnorr.point_from_bytes enc_x enc_par px_ok.

Definition Gprog : funspecs :=
  [memset_spec; point_parse_x_spec; ge_set_xo_var_spec; ge_is_in_correct_subgroup_spec;
   pubkey_save_spec].

Lemma body_ec_pubkey_parse :
  semax_body Vprog Gprog f_secp521r1_ec_pubkey_parse ec_pubkey_parse_spec.
Proof.
  start_function.
  rename H into Hl, H0 into Hb.
  assert_PROP (isptr pubkey) as Hpp by entailer!.
  assert_PROP (isptr input) as Hpi by entailer!.
  (* ARG_CHECK(pubkey != NULL) *)
  match goal with |- semax _ ?Pre _ _ => forward_loop Pre continue: Pre break: Pre end.
  { entailer!. }
  { forward_if.
    - sk_dead.
    - forward. entailer!. }
  { forward. entailer!. }
  (* memset(pubkey, 0, sizeof( *pubkey)) *)
  sep_apply (pubkey_data_at__memory_block shp pubkey).
  forward_call (pubkey, shp, 0, 144).
  (* ARG_CHECK(input66 != NULL) *)
  match goal with |- semax _ ?Pre _ _ => forward_loop Pre continue: Pre break: Pre end.
  { entailer!. }
  { forward_if.
    - sk_dead.
    - forward. entailer!. }
  { forward. entailer!. }
  (* if (!secp521r1_point_parse_x(&x, &y_odd, input66)) return 0 *)
  forward_call (v_x, v_y_odd, input, Tsh, Tsh, shi, bs).
  destruct (px_ok bs) eqn:Hok.
  2: { forward_if.
       - forward. rewrite (px_fail_point_from_bytes bs Hl Hb Hok). entailer!.
       - sk_dead. }
  Intros.
  forward_if.
  { sk_dead. }
  (* if (!secp521r1_ge_set_xo_var(&pk, &x, y_odd)) return 0 *)
  rewrite (enc_par_bool_int bs).
  forward.
  forward_call (v_pk, v_x, Tsh, Tsh, 1, true, enc_x bs, enc_par bs =? 1, gv).
  Intros y.
  match goal with Hq : feq (y ^ 2) _ |- _ => rename Hq into Hy end.
  match goal with Hq : ~ feq y 0 -> _ |- _ => rename Hq into Hpar end.
  match goal with |- context [bool_int (feqb ?a ?b)] => destruct (feqb a b) eqn:Hsq end.
  2: { forward_if.
       - forward. rewrite (sqrt_fail_point_from_bytes bs Hl Hb Hsq).
         sep_apply (ge_rep_m_forget Tsh). sep_apply (fe_rep_forget Tsh).
         entailer!.
       - sk_dead. }
  forward_if.
  { sk_dead. }
  (* if (!secp521r1_ge_is_in_correct_subgroup(&pk)) return 0 *)
  assert_PROP (isptr v_pk) as Hpk by entailer!.
  forward_call (v_pk).
  forward_if.
  { sk_dead. }
  (* secp521r1_pubkey_save(pubkey->data, &pk) *)
  sep_apply (bytes_at_memory_block shp (Zrepeat 0 144) pubkey).
  rewrite Zlength_Zrepeat by lia.
  match goal with |- context [ge_rep_m Tsh 1 true ?my ?ny ?vx y false v_pk] =>
    forward_call (pubkey, v_pk, shp, Tsh, 1, true, my, ny, vx, y, false)
  end.
  { split; [lia | destruct (xo_keeps _ _); lia]. }
  forward.
  destruct (px_ok_point_from_bytes bs y Hl Hb Hok Hsq Hy Hpar) as (P & HP & HG & HC).
  rewrite HP.
  sep_apply (pubkey_at_intro shp P (enc_x bs) y pubkey HG HC).
  sep_apply (ge_rep_m_forget Tsh). sep_apply (fe_rep_forget Tsh).
  entailer!.
Qed.
