(** secp521r1_ge_set_xo_var: the point with a given x coordinate and parity of y. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.group_tac.
Require Import fv521.gm_lemmas.

Opaque finv fsqrt.

Definition Gprog : funspecs := fe_specs ++ group_specs.

(** A branch whose condition is false. *)
Ltac absurd_branch := solve [contradiction | discriminate | congruence].

(** Whether the candidate square root is kept, from its parity. *)
Lemma xo_keeps_eq : forall c vx (odd o : bool),
  feq c (vx ^ 3 - 3 * vx + b521) -> Z.odd (fsqrt c mod p521) = o ->
  xo_keeps vx odd = Bool.eqb o odd.
Proof.
  intros c vx odd o Hc Ho. unfold xo_keeps. rewrite <- (fsqrt_feq c _ Hc), Ho. reflexivity.
Qed.

(** The end of the function. The y coordinate is the candidate square root of [c], whose
    parity [Ho] is known, or its opposite; its magnitude is the one of the postcondition. *)
Ltac xo_return r vx c Hc Ho odd :=
  lazymatch goal with
  | |- context [fe_rep _ _ _ ?y (offset_val 72 r)] =>
      assert (HP : feq (y ^ 2) (fsqrt (vx ^ 3 - 3 * vx + b521) ^ 2) /\
                   (~ feq y 0 -> Z.odd (y mod p521) = odd))
        by first [ exact (set_xo_same c _ odd Hc Ho)
                 | apply (set_xo_opp c _ odd Hc); rewrite Ho; discriminate ];
      destruct HP as [HP1 HP2];
      pose proof (xo_keeps_eq c vx odd _ Hc Ho) as Hk; cbn [Bool.eqb] in Hk;
      forget_local_fes; ge_fold_m r;
      lazymatch goal with
      | |- context [ge_rep_m ?sh ?mx ?nx ?my ?ny vx y false r] =>
          replace (ge_rep_m sh mx nx my ny vx y false r)
            with (ge_rep_m sh mx nx (if xo_keeps vx odd then 1 else 2) (xo_keeps vx odd)
                    vx y false r)
            by (rewrite Hk; reflexivity)
      end;
      forward; Exists y; unfold fe_const_b_rep; entailer!
  end.

Lemma body_ge_set_xo_var_impl :
  semax_body Vprog Gprog f_secp521r1_ge_impl_set_xo_var ge_set_xo_var_impl_spec.
Proof.
  start_function.
  rewrite ge_uninit_eq. unfold ge_uninit, fe_const_b_rep. Intros.
  repeat fe_step.
  (* x3 = x^3 - 3 x + b *)
  lazymatch goal with
  | |- context [fe_rep _ _ _ ?c0 v_x3] =>
      assert (Hc : feq c0 (vx ^ 3 - 3 * vx + b521)) by ring;
      remember c0 as c eqn:Ec; clear Ec
  end.
  lazymatch goal with
  | |- context [fe_rep ?sh ?m ?n c v_x3] =>
      forward_call (offset_val 72 r, v_x3, shr, sh, m, n, c)
  end.
  rewrite (fsqrt_ret c _ Hc).
  fe_step.
  forward_call (offset_val 72 r, shr, 1, fsqrt c).
  (* The return statement goes into both branches of the conditional. *)
  apply semax_if_seq.
  destruct (Z.odd (fsqrt c mod p521)) eqn:Ho; destruct odd.
  - forward_if; [absurd_branch|].
    xo_return r vx c Hc Ho true.
  - forward_if; [|absurd_branch].
    fe_step.
    xo_return r vx c Hc Ho false.
  - forward_if; [|absurd_branch].
    fe_step.
    xo_return r vx c Hc Ho true.
  - forward_if; [absurd_branch|].
    xo_return r vx c Hc Ho false.
Qed.

Lemma body_ge_set_xo_var :
  semax_body Vprog Gprog f_secp521r1_ge_set_xo_var ge_set_xo_var_spec.
Proof.
  start_function.
  assert_PROP (isptr r) as Hr by entailer!.
  forward_call (x).
  forward_call (r, x, shr, shx, mx, nx, vx, odd, gv).
  Intros y.
  forward_call (r).
  forward.
  Exists y. entailer!.
Qed.
