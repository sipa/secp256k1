(** secp521r1_ecmult_gen_ge (src/secp521r1/ecmult_gen_impl.h): the multiple of the generator
    in affine coordinates. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.gb_spec.
Require Import fv521.spec_scalar fv521.spec_ecmult fv521.verif_gs_clear.
Require Import fv521.spec_ecmult_gen.

Definition Gprog : funspecs := [ecmult_gen_gej_spec; ge_set_gej_spec; gej_clear_spec].

Lemma body_ecmult_gen_ge :
  semax_body Vprog Gprog f_secp521r1_ecmult_gen_ge ecmult_gen_ge_spec.
Proof.
  start_function.
  assert_PROP (0 <= x < n521) as Hx by (unfold scalar_rep; entailer!).
  forward_call (ctx, v_rj, a, shc, Tsh, shn, x, gv).
  unfold gej_is. Intros c. destruct c as [[[X Y] Zc] inf]. cbn [gej_at].
  match goal with Hc : gej_pt_of _ _ |- _ => cbn [gej_pt_of] in Hc; rename Hc into HP end.
  unfold ecmult_gen_consts. Intros.
  forward_call (r, v_rj, shr, Tsh, X, Y, Zc, inf, gv).
  Intros vret. destruct vret as [[[[x' y'] X'] Y'] Z']. cbn [fst snd] in *.
  match goal with Hc : forall P : point, _ |- _ => destruct (Hc _ HP) as [Hge _] end.
  sep_apply (gej_rep_forget Tsh X' Y' Z' inf v_rj).
  forward_call (v_rj, Tsh).
  pose proof (eg_mul_G_inf_flag x x' y' inf Hx Hge) as Hinf. subst inf.
  Exists x' y'. unfold ecmult_gen_consts.
  entailer!.
Qed.
