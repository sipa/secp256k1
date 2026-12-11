(** The limbs that secp521r1_fe_impl_get_bounds writes. *)
From Stdlib Require Import ZArith List Lia.
Require Import fv521.Word fv521.Fe.
Import ListNotations.
Local Open Scope Z_scope.

(** The largest limbs of magnitude [m]. *)
Definition fe_bounds_limbs (m : Z) : list Z :=
  [limb_bound * m; limb_bound * m; limb_bound * m; limb_bound * m; limb_bound * m;
   limb_bound * m; limb_bound * m; limb_bound * m; limb8_bound * m].

Lemma fe_bounds_limbs_mag : forall m, 0 <= m <= 32 -> fe_mag m (fe_bounds_limbs m).
Proof.
  intros m Hm. split; [assumption|]. do 9 eexists. split; [reflexivity|].
  unfold limb_bound, limb8_bound. lia.
Qed.

(** For magnitude 0 they are normalized. *)
Lemma fe_bounds_limbs_norm : forall m, m = 0 -> fe_norm (fe_bounds_limbs m).
Proof.
  intros m ->. do 9 eexists. split; [reflexivity|].
  unfold fe_bounds_limbs, feval, p521, limb_bound, limb8_bound. lia.
Qed.
