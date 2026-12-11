(** secp521r1_scalar_mul (src/secp521r1/scalar_9x64_impl.h) satisfies its specification, given
    those of secp521r1_scalar_mul_512 and secp521r1_scalar_reduce_512. *)
Require Import fv521.base fv521.Sc fv521.spec_int128 fv521.spec_scalar.
Require Import fv521.sc_lemmas fv521.scg_reduce.

Definition Gprog : funspecs := int128_specs ++ sc_helper_specs ++ scalar_specs.

(** A scalar that is both arguments of the multiplication: its share in two readable parts. *)
Lemma sc_at_split : forall sh1 sh2 sh l p, sepalg.join sh1 sh2 sh ->
  sc_at sh l p |-- sc_at sh1 l p * sc_at sh2 l p.
Proof.
  intros sh1 sh2 sh l p Hj. unfold sc_at.
  rewrite (data_at_share_join sh1 sh2 sh) by assumption. apply derives_refl.
Qed.

Lemma sc_at_join : forall sh1 sh2 sh l p, sepalg.join sh1 sh2 sh ->
  sc_at sh1 l p * sc_at sh2 l p |-- sc_at sh l p.
Proof.
  intros sh1 sh2 sh l p Hj. unfold sc_at.
  rewrite (data_at_share_join sh1 sh2 sh) by assumption. apply derives_refl.
Qed.

(** The limbs of a scalar again, for the arguments that are not the result. *)
Lemma sc_at_scalar_rep : forall sh x p, 0 <= x < n521 ->
  sc_at sh (sc_limbs x) p |-- scalar_rep sh x p.
Proof. intros sh x p Hx. unfold scalar_rep. entailer!. Qed.

Lemma body_scalar_mul : semax_body Vprog Gprog f_secp521r1_scalar_mul scalar_mul_spec.
Proof.
  start_function.
  rename H into Hal.
  assert (Rr : readable_share shr) by auto.
  destruct al; cbn [sc_alias_ok] in Hal; cbn [sc_args].
  - (* r, a and b are three scalars *)
    unfold scalar_rep. Intros.
    match goal with H : 0 <= xa < n521 |- _ => rename H into Hxa end.
    match goal with H : 0 <= xb < n521 |- _ => rename H into Hxb end.
    forward_call a. forward_call b.
    forward_call (v_l, a, b, Tsh, sha, shb, sc_limbs xa, sc_limbs xb).
    { split; apply sc_limbs_is_u64. }
    Intros ll. rename H into Hll, H0 into Ull, H1 into Vll.
    rewrite !limbs_val_scalar in Vll by assumption.
    forward_call (r, v_l, shr, Tsh, ll, gv).
    { rewrite Vll. apply scalar_product_bound; assumption. }
    forward_call r.
    rewrite Vll.
    sep_apply (sc_at_scalar_rep sha xa a Hxa). sep_apply (sc_at_scalar_rep shb xb b Hxb).
    cbn [sc_result]. entailer!.
  - (* a is r *)
    subst a. unfold scalar_rep. Intros.
    match goal with H : 0 <= xa < n521 |- _ => rename H into Hxa end.
    match goal with H : 0 <= xb < n521 |- _ => rename H into Hxb end.
    forward_call r. forward_call b.
    forward_call (v_l, r, b, Tsh, shr, shb, sc_limbs xa, sc_limbs xb).
    { split; apply sc_limbs_is_u64. }
    Intros ll. rename H into Hll, H0 into Ull, H1 into Vll.
    rewrite !limbs_val_scalar in Vll by assumption.
    sep_apply (sc_at_data_at_ shr (sc_limbs xa) r).
    forward_call (r, v_l, shr, Tsh, ll, gv).
    { rewrite Vll. apply scalar_product_bound; assumption. }
    forward_call r.
    rewrite Vll.
    sep_apply (sc_at_scalar_rep shb xb b Hxb).
    cbn [sc_result]. entailer!.
  - (* b is r *)
    subst b. unfold scalar_rep. Intros.
    match goal with H : 0 <= xa < n521 |- _ => rename H into Hxa end.
    match goal with H : 0 <= xb < n521 |- _ => rename H into Hxb end.
    forward_call a. forward_call r.
    forward_call (v_l, a, r, Tsh, sha, shr, sc_limbs xa, sc_limbs xb).
    { split; apply sc_limbs_is_u64. }
    Intros ll. rename H into Hll, H0 into Ull, H1 into Vll.
    rewrite !limbs_val_scalar in Vll by assumption.
    sep_apply (sc_at_data_at_ shr (sc_limbs xb) r).
    forward_call (r, v_l, shr, Tsh, ll, gv).
    { rewrite Vll. apply scalar_product_bound; assumption. }
    forward_call r.
    rewrite Vll.
    sep_apply (sc_at_scalar_rep sha xa a Hxa).
    cbn [sc_result]. entailer!.
  - (* a and b are r: two readable parts of the share of r for the two arguments *)
    destruct Hal as (-> & -> & ->).
    unfold scalar_rep. Intros.
    match goal with H : 0 <= xa < n521 |- _ => rename H into Hxa end.
    destruct (VST.veric.slice.split_readable_share shr Rr) as (sh1 & sh2 & R1 & R2 & J).
    forward_call r. forward_call r.
    sep_apply (sc_at_split sh1 sh2 shr (sc_limbs xa) r J).
    forward_call (v_l, r, r, Tsh, sh1, sh2, sc_limbs xa, sc_limbs xa).
    { cancel. }
    { split; apply sc_limbs_is_u64. }
    Intros ll. rename H into Hll, H0 into Ull, H1 into Vll.
    rewrite !limbs_val_scalar in Vll by assumption.
    sep_apply (sc_at_join sh1 sh2 shr (sc_limbs xa) r J).
    sep_apply (sc_at_data_at_ shr (sc_limbs xa) r).
    forward_call (r, v_l, shr, Tsh, ll, gv).
    { rewrite Vll. apply scalar_product_bound; assumption. }
    forward_call r.
    rewrite Vll.
    cbn [sc_result]. entailer!.
Qed.
