(** secp521r1_gej_add_ge: the sum of a point in Jacobian coordinates and a point in affine
    coordinates that is not infinity, without branches. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.group_tac.
Require Import fv521.gc_lemmas.

Definition Gprog : funspecs := fe_specs ++ group_specs.

(** The value of !x for a flag x. *)
Lemma notbool_bool_int : forall b, eval_unop Onotbool tint (bool_int b) = bool_int (negb b).
Proof. destruct b; reflexivity. Qed.

(** The call of secp521r1_fe_impl_cmov with the flag !x for a temporary x. *)
Ltac cmov_not_call :=
  let fa := next_call in
  lazymatch fa with
  | (_secp521r1_fe_impl_cmov, [?er; ?ea; Eunop Onotbool (Etempvar ?id _) _]) =>
      let r := expr_val er in let a := expr_val ea in
      let tr := fe_at_ptr r in let ta := fe_at_ptr a in
      let fl := lazymatch local_temp id with bool_int ?b => b end in
      lazymatch tr with (?shr, ?mr, ?nr, ?xr) =>
        lazymatch ta with (?sha, ?ma, ?na, ?xa) =>
          forward_call (r, a, shr, sha, mr, nr, xr, ma, na, xa, negb fl) end end
  end;
  [ rewrite notbool_bool_int; entailer! | norm_mag ].

(** The call of secp521r1_fe_impl_negate_unchecked with a magnitude that is a sum of two
    constants. The result is not the argument. *)
Ltac negate_sum_call :=
  let fa := next_call in
  lazymatch fa with
  | (_secp521r1_fe_impl_negate_unchecked,
     [?er; ?ea; Ebinop Oadd (Econst_int (Int.repr ?k1) _) (Econst_int (Int.repr ?k2) _) _]) =>
      let r := expr_val er in let a := expr_val ea in
      let m' := eval compute in (k1 + k2) in
      fe_forget r;
      let shr := fe_uninit_share r in
      let t := fe_at_ptr a in
      lazymatch t with (?sh, ?m, ?n, ?x) =>
        forward_call (r, a, shr, sh, m, n, x, m', false) end
  end;
  norm_mag.

Ltac gc_step := first [ fe_step | cmov_not_call | negate_sum_call ].

(** The value of the field element that is the local variable [id]. *)
Ltac lvar_fe_val id :=
  lazymatch goal with
  | |- context [lvar id _ ?v] => fe_val v
  end.

(** The postcondition, from the values at the end of the function. *)
Ltac gc_finish r a b X1 Y1 Z1 inf1 x2 y2 :=
  lazymatch goal with
  | |- context [temp _degenerate (bool_int ?d)] =>
    let x3 := fe_val (offset_val 0 r) in
    let y3 := fe_val (offset_val 72 r) in
    let z3 := fe_val (offset_val 144 r) in
    let m := lvar_fe_val _m in
    let rr := lvar_fe_val _rr in
    let ralt := lvar_fe_val _rr_alt in
    let malt := lvar_fe_val _m_alt in
    let q := lvar_fe_val _q in
    let n := lvar_fe_val _n in
    assert (HP : forall P Q, gej_pt P X1 Y1 Z1 inf1 -> ge_pt Q x2 y2 false ->
                             on_curve P -> on_curve Q ->
                             gej_pt (pt_add P Q) x3 y3 z3 (z3 mod p521 =? 0))
      by (intros P Q HP HQ HcP HcQ;
          apply (gej_add_ge_correct P Q X1 Y1 Z1 inf1 x2 y2 d m rr ralt malt q n x3 y3 z3
                   HP HQ HcP HcQ);
          [ ring | ring | reflexivity
          | destruct d; cbn [negb]; ring | destruct d; cbn [negb]; ring
          | ring | destruct d; cbn [negb]; ring
          | destruct inf1; ring | destruct inf1; ring | destruct inf1; ring ]);
    forget_local_fes; gej_fold r; try gej_fold a; ge_fold_m b;
    Exists x3 y3 z3 (z3 mod p521 =? 0)
  end.

Lemma body_gej_add_ge_impl :
  semax_body Vprog Gprog f_secp521r1_gej_impl_add_ge gej_add_ge_impl_spec.
Proof.
  start_function.
  destruct alias.
  - rewrite (H1 eq_refl) in *. clear H1.
    unfold gej_rep, ge_rep_m, fe_one_rep. Intros.
    repeat gc_step.
    forward.
    gc_finish r r b X1 Y1 Z1 inf1 x2 y2.
    entailer!.
  - rewrite gej_uninit_eq. unfold gej_uninit, gej_rep, ge_rep_m, fe_one_rep. Intros.
    repeat gc_step.
    forward.
    gc_finish r a b X1 Y1 Z1 inf1 x2 y2.
    entailer!.
Qed.

(** The function that calls it. *)
Lemma body_gej_add_ge : semax_body Vprog Gprog f_secp521r1_gej_add_ge gej_add_ge_spec.
Proof.
  start_function.
  assert_PROP (isptr a /\ isptr r /\ isptr b) as Hp.
  { destruct alias; [rewrite (H1 eq_refl) | ]; entailer!. }
  destruct Hp as (Ha & Hr & Hb).
  forward_call (a).
  forward_call (b).
  forward_call (r, a, b, shr, sha, shb, X1, Y1, Z1, inf1, mx2, nx2, my2, ny2, x2, y2, alias, gv).
  Intros v. destruct v as [[[X3 Y3] Z3] inf3]. simpl fst in *. simpl snd in *.
  forward_call (r).
  Exists X3 Y3 Z3 inf3. entailer!.
Qed.
