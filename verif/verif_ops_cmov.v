(** secp521r1_fe_cmov satisfies its specification. *)
Require Import fv521.base fv521.spec_fe fv521.ops_lemmas fv521.ops_base.

(** The masks: mask0 = flag + ~0 and mask1 = ~mask0. *)
Lemma cmov_mask0_true :
  Int64.add (Int64.repr (Int.signed (Int.repr 1)))
            (Int64.not (Int64.repr (Int.signed (Int.repr 0)))) = Int64.zero.
Proof. apply Int64.same_if_eq. reflexivity. Qed.

Lemma cmov_mask0_false :
  Int64.add (Int64.repr (Int.signed (Int.repr 0)))
            (Int64.not (Int64.repr (Int.signed (Int.repr 0)))) = Int64.mone.
Proof. apply Int64.same_if_eq. reflexivity. Qed.

(** [(r & mask0) | (a & mask1)] *)
Lemma cmov_limb_true : forall r a,
  Int64.or (Int64.and r Int64.zero) (Int64.and a (Int64.not Int64.zero)) = a.
Proof.
  intros. rewrite Int64.and_zero, Int64.not_zero, Int64.and_mone, Int64.or_zero_l. reflexivity.
Qed.

Lemma cmov_limb_false : forall r a,
  Int64.or (Int64.and r Int64.mone) (Int64.and a (Int64.not Int64.mone)) = r.
Proof.
  intros. rewrite Int64.and_mone, Int64.not_mone, Int64.and_zero, Int64.or_zero. reflexivity.
Qed.

Ltac cmov_step :=
  forward; norm_upd; norm_znth; rewrite ?cmov_limb_true, ?cmov_limb_false.

Lemma body_fe_cmov : semax_body Vprog fe_specs f_secp521r1_fe_impl_cmov fe_cmov_spec.
Proof.
  start_function.
  unfold fe_rep, fe_at. Intros lr la.
  rename H into Hr, H0 into Hrn, H1 into Hrv, H2 into Ha, H3 into Han, H4 into Hav.
  pose proof (fe_cmov_limbs flag mr ma nr na lr la xr xa Hr Ha Hrn Han Hrv Hav) as Hres.
  pose proof Hr as Hr'. pose proof Ha as Ha'.
  destruct_fe_mag Hr'. destruct_fe_mag Ha'.
  unfold u64s; simpl map. unfold bool_int.
  destruct flag; cbv beta iota zeta in Hres; destruct Hres as (Hmag & Hnorm & Hval).
  - forward.
    skip_empty_loop.
    forward. rewrite cmov_mask0_true.
    forward.
    repeat cmov_step.
    unfold fe_rep, fe_at.
    Exists [a9; a10; a11; a12; a13; a14; a15; a16; a17]
           [a9; a10; a11; a12; a13; a14; a15; a16; a17].
    unfold u64s; simpl map.
    entailer!.
  - forward.
    skip_empty_loop.
    forward. rewrite cmov_mask0_false.
    forward.
    repeat cmov_step.
    unfold fe_rep, fe_at.
    Exists [a0; a1; a2; a3; a4; a5; a6; a7; a8]
           [a9; a10; a11; a12; a13; a14; a15; a16; a17].
    unfold u64s; simpl map.
    entailer!.
Qed.
