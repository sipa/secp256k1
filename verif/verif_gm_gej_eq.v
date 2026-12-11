(** secp521r1_gej_eq_var and secp521r1_gej_eq_ge_var: comparison of points through the sum
    -a + b. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.group_tac.
Require Import fv521.gm_lemmas.

Opaque finv fsqrt.

Definition Gprog : funspecs := fe_specs ++ group_specs.

Lemma body_gej_eq_var_impl :
  semax_body Vprog Gprog f_secp521r1_gej_impl_eq_var gej_eq_var_impl_spec.
Proof.
  start_function.
  forward_call (v_tmp, a, Tsh, sha, X1, Y1, Z1, inf1, false); [ fe_side .. | ].
  forward_call (v_tmp, v_tmp, b, nullval, Tsh, Tsh, shb, Tsh,
                X1, - Y1, Z1, inf1, X2, Y2, Z2, inf2, true, false); [ fe_side .. | ].
  Intros v. destruct v as [[[[X3 Y3] Z3] inf3] zr]. simpl fst in *. simpl snd in *.
  forward_call (v_tmp, Tsh, X3, Y3, Z3, inf3).
  sep_apply (gej_rep_forget Tsh X3 Y3 Z3 inf3 v_tmp).
  assert (HP : forall P Q, gej_pt P X1 Y1 Z1 inf1 -> gej_pt Q X2 Y2 Z2 inf2 ->
                           on_curve P -> on_curve Q -> pt_odd P -> pt_odd Q ->
                           (inf3 = true <-> pt_eq P Q)).
  { intros P Q HP HQ HcP HcQ HoP HoQ.
    apply (gej_eq_from_sum P Q X3 Y3 Z3 inf3 HcP HcQ).
    auto using gej_pt_neg, pt_odd_neg. }
  forward.
  Exists inf3. entailer!.
Qed.

Lemma body_gej_eq_var : semax_body Vprog Gprog f_secp521r1_gej_eq_var gej_eq_var_spec.
Proof.
  start_function.
  assert_PROP (isptr a /\ isptr b) as Hp by entailer!.
  destruct Hp as [Ha Hb].
  forward_call (b).
  forward_call (a).
  forward_call (a, b, sha, shb, X1, Y1, Z1, inf1, X2, Y2, Z2, inf2).
  Intros e.
  forward.
  Exists e. entailer!.
Qed.

Lemma body_gej_eq_ge_var_impl :
  semax_body Vprog Gprog f_secp521r1_gej_impl_eq_ge_var gej_eq_ge_var_impl_spec.
Proof.
  start_function.
  forward_call (v_tmp, a, Tsh, sha, X1, Y1, Z1, inf1, false); [ fe_side .. | ].
  forward_call (v_tmp, v_tmp, b, nullval, Tsh, Tsh, shb, Tsh,
                X1, - Y1, Z1, inf1, mx2, nx2, my2, ny2, x2, y2, inf2, true, false);
    [ fe_side .. | ].
  Intros v. destruct v as [[[[X3 Y3] Z3] inf3] zr]. simpl fst in *. simpl snd in *.
  forward_call (v_tmp, Tsh, X3, Y3, Z3, inf3).
  sep_apply (gej_rep_forget Tsh X3 Y3 Z3 inf3 v_tmp).
  assert (HP : forall P Q, gej_pt P X1 Y1 Z1 inf1 -> ge_pt Q x2 y2 inf2 ->
                           on_curve P -> on_curve Q -> pt_odd P -> pt_odd Q ->
                           (inf3 = true <-> pt_eq P Q)).
  { intros P Q HP HQ HcP HcQ HoP HoQ.
    apply (gej_eq_from_sum P Q X3 Y3 Z3 inf3 HcP HcQ).
    auto using gej_pt_neg, pt_odd_neg. }
  forward.
  Exists inf3. entailer!.
Qed.

Lemma body_gej_eq_ge_var :
  semax_body Vprog Gprog f_secp521r1_gej_eq_ge_var gej_eq_ge_var_spec.
Proof.
  start_function.
  assert_PROP (isptr a /\ isptr b) as Hp by entailer!.
  destruct Hp as [Ha Hb].
  forward_call (a).
  forward_call (b).
  forward_call (a, b, sha, shb, X1, Y1, Z1, inf1, mx2, nx2, my2, ny2, x2, y2, inf2).
  Intros e.
  forward.
  Exists e. entailer!.
Qed.
