(** secp521r1_fe_sqr and secp521r1_fe_sqrn satisfy their specifications, given those of the
    functions on arrays of limbs that they call. *)
Require Import fv521.base fv521.spec_fe_inner fv521.spec_fe fv521.fe_lemmas.
Require Import fv521.sqr_lemmas.

Definition Gprog : funspecs := fe_inner_specs ++ fe_specs.

Lemma body_fe_sqr : semax_body Vprog Gprog f_secp521r1_fe_impl_sqr fe_sqr_spec.
Proof.
  start_function.
  unfold fe_rep. Intros la.
  rename H into Hma, H0 into Halias, H1 into Ha, H2 into Han, H3 into Hav.
  assert (fe_mag 8 la) by (eapply fe_mag_mono; [eassumption | destruct Ha; lia]).
  destruct alias.
  - rewrite (Halias eq_refl) in *.
    assert_PROP (field_compatible t_fe [] r) as FCr by (unfold fe_at; entailer!).
    rewrite !fe_at_array by assumption.
    forward_call (r, r, shr, shr, la, true).
    Intros lr.
    rewrite <- !fe_at_array by assumption.
    assert (feq (feval lr) (xa * xa)).
    { etransitivity; [eassumption|]. apply feq_mul; assumption. }
    sep_apply (fe_rep_intro shr 1 false (xa * xa) lr r); [discriminate|].
    entailer!.
  - assert_PROP (field_compatible t_fe [] r) as FCr by entailer!.
    assert_PROP (field_compatible t_fe [] a) as FCa by (unfold fe_at; entailer!).
    rewrite !fe_at_array, fe_uninit_array by assumption.
    forward_call (r, a, shr, sha, la, false).
    Intros lr.
    rewrite <- !fe_at_array by assumption.
    assert (feq (feval lr) (xa * xa)).
    { etransitivity; [eassumption|]. apply feq_mul; assumption. }
    sep_apply (fe_rep_intro shr 1 false (xa * xa) lr r); [discriminate|].
    sep_apply (fe_rep_intro sha ma na xa la a).
    entailer!.
Qed.

Lemma body_fe_sqrn : semax_body Vprog Gprog f_secp521r1_fe_impl_sqrn fe_sqrn_spec.
Proof.
  start_function.
  unfold fe_rep. Intros la.
  rename H into Hma, H0 into Hk, H1 into Halias, H2 into Ha, H3 into Han, H4 into Hav.
  assert (fe_mag 8 la) by (eapply fe_mag_mono; [eassumption | destruct Ha; lia]).
  destruct alias.
  - rewrite (Halias eq_refl) in *.
    assert_PROP (field_compatible t_fe [] r) as FCr by (unfold fe_at; entailer!).
    rewrite !fe_at_array by assumption.
    forward_call (r, r, shr, shr, la, k, true).
    Intros lr.
    rewrite <- !fe_at_array by assumption.
    assert (feq (feval lr) (xa ^ (2 ^ k))).
    { etransitivity; [eassumption|]. apply feq_pow; assumption. }
    sep_apply (fe_rep_intro shr 1 false (xa ^ (2 ^ k)) lr r); [discriminate|].
    entailer!.
  - assert_PROP (field_compatible t_fe [] r) as FCr by entailer!.
    assert_PROP (field_compatible t_fe [] a) as FCa by (unfold fe_at; entailer!).
    rewrite !fe_at_array, fe_uninit_array by assumption.
    forward_call (r, a, shr, sha, la, k, false).
    Intros lr.
    rewrite <- !fe_at_array by assumption.
    assert (feq (feval lr) (xa ^ (2 ^ k))).
    { etransitivity; [eassumption|]. apply feq_pow; assumption. }
    sep_apply (fe_rep_intro shr 1 false (xa ^ (2 ^ k)) lr r); [discriminate|].
    sep_apply (fe_rep_intro sha ma na xa la a).
    entailer!.
Qed.
