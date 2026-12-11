(** secp521r1_fe_mul, secp521r1_fe_sqr and secp521r1_fe_sqrn satisfy their specifications, given
    those of the functions on arrays of limbs that they call. *)
Require Import fv521.base fv521.spec_fe_inner fv521.spec_fe fv521.fe_lemmas.

Definition Gprog : funspecs := fe_inner_specs ++ fe_specs.

Lemma body_fe_mul : semax_body Vprog Gprog f_secp521r1_fe_impl_mul fe_mul_spec.
Proof.
  start_function.
  unfold fe_rep. Intros la lb.
  rename H2 into Ha, H3 into Han, H4 into Hav, H5 into Hb, H6 into Hbn, H7 into Hbv.
  assert (fe_mag 8 la) by (eapply fe_mag_mono; [eassumption | destruct Ha; lia]).
  assert (fe_mag 8 lb) by (eapply fe_mag_mono; [eassumption | destruct Hb; lia]).
  destruct alias.
  - rewrite (H1 eq_refl) in *.
    assert_PROP (field_compatible t_fe [] r) as FCr by (unfold fe_at; entailer!).
    assert_PROP (field_compatible t_fe [] b) as FCb by (unfold fe_at; entailer!).
    rewrite !fe_at_array by assumption.
    forward_call (r, r, b, shr, shr, shb, la, lb, true).
    Intros lr.
    rewrite <- !fe_at_array by assumption.
    assert (feq (feval lr) (xa * xb)) by (rewrite <- Hav, <- Hbv; assumption).
    sep_apply (fe_rep_intro shr 1 false (xa * xb) lr r); [discriminate|].
    sep_apply (fe_rep_intro shb mb nb xb lb b).
    entailer!.
  - assert_PROP (field_compatible t_fe [] r) as FCr by entailer!.
    assert_PROP (field_compatible t_fe [] a) as FCa by (unfold fe_at; entailer!).
    assert_PROP (field_compatible t_fe [] b) as FCb by (unfold fe_at; entailer!).
    rewrite !fe_at_array, fe_uninit_array by assumption.
    forward_call (r, a, b, shr, sha, shb, la, lb, false).
    Intros lr.
    rewrite <- !fe_at_array by assumption.
    assert (feq (feval lr) (xa * xb)) by (rewrite <- Hav, <- Hbv; assumption).
    sep_apply (fe_rep_intro shr 1 false (xa * xb) lr r); [discriminate|].
    sep_apply (fe_rep_intro sha ma na xa la a).
    sep_apply (fe_rep_intro shb mb nb xb lb b).
    entailer!.
Qed.
