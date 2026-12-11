(** secp521r1_ge_eq_var: a comparison of coordinates. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.group_tac.
Require Import fv521.gm_lemmas.

Opaque finv fsqrt.

Definition Gprog : funspecs := fe_specs ++ group_specs.

(** A branch whose condition is false. *)
Ltac absurd_branch := solve [contradiction | discriminate | congruence].

(** The end of secp521r1_ge_eq_var with the result [e]: the hypotheses [Hx] and [Hy], if there
    are any, give the results of the comparisons of the coordinates. *)
Ltac ge_eq_return a b e :=
  forget_local_fes; ge_fold_m a; ge_fold_m b;
  forward;
  Exists e;
  lazymatch goal with
  | |- context [ge_rep_m _ _ _ _ _ ?x1 ?y1 ?inf1 a] =>
    lazymatch goal with
    | |- context [ge_rep_m _ _ _ _ _ ?x2 ?y2 ?inf2 b] =>
      assert (HP : forall P Q, ge_pt P x1 y1 inf1 -> ge_pt Q x2 y2 inf2 ->
                               (e = true <-> pt_eq P Q))
        by (intros P Q HP HQ; apply (ge_eq_correct P Q x1 y1 inf1 x2 y2 inf2 e);
            [ cbn [Bool.eqb];
              repeat match goal with H : feqb _ _ = _ |- _ => rewrite H end;
              reflexivity
            | assumption | assumption ])
    end
  end;
  entailer!.

Lemma body_ge_eq_var_impl :
  semax_body Vprog Gprog f_secp521r1_ge_impl_eq_var ge_eq_var_impl_spec.
Proof.
  start_function.
  unfold ge_rep_m. Intros.
  do 2 forward.
  destruct inf1, inf2.
  - forward_if; [absurd_branch|].
    forward.
    forward_if; [|absurd_branch].
    ge_eq_return a b true.
  - forward_if; [|absurd_branch].
    ge_eq_return a b false.
  - forward_if; [|absurd_branch].
    ge_eq_return a b false.
  - forward_if; [absurd_branch|].
    forward.
    forward_if; [absurd_branch|].
    do 3 fe_step.
    change (x1 mod p521 =? x2 mod p521) with (feqb x1 x2).
    destruct (feqb x1 x2) eqn:Hx.
    + forward_if; [absurd_branch|].
      do 3 fe_step.
      change (y1 mod p521 =? y2 mod p521) with (feqb y1 y2).
      destruct (feqb y1 y2) eqn:Hy.
      * forward_if; [absurd_branch|].
        ge_eq_return a b true.
      * forward_if; [|absurd_branch].
        ge_eq_return a b false.
    + forward_if; [|absurd_branch].
      ge_eq_return a b false.
Qed.

Lemma body_ge_eq_var : semax_body Vprog Gprog f_secp521r1_ge_eq_var ge_eq_var_spec.
Proof.
  start_function.
  assert_PROP (isptr a /\ isptr b) as Hp by entailer!.
  destruct Hp as [Ha Hb].
  forward_call (a).
  forward_call (b).
  forward_call (a, b, sha, shb, mx1, nx1, my1, ny1, x1, y1, inf1,
                mx2, nx2, my2, ny2, x2, y2, inf2).
  Intros e.
  forward.
  Exists e. entailer!.
Qed.
