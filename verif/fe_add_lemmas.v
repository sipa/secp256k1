(** secp521r1_fe_add on limbs. *)
From Stdlib Require Import ZArith List Lia.
Require Import fv521.Word fv521.Fe fv521.word_lemmas.
Import ListNotations.
Local Open Scope Z_scope.

Lemma fe_add_limbs : forall mr ma lr la,
  fe_mag mr lr -> fe_mag ma la -> mr + ma <= 32 ->
  exists r0 r1 r2 r3 r4 r5 r6 r7 r8 a0 a1 a2 a3 a4 a5 a6 a7 a8,
    lr = [r0; r1; r2; r3; r4; r5; r6; r7; r8] /\ la = [a0; a1; a2; a3; a4; a5; a6; a7; a8] /\
    let l := [u64_add r0 a0; u64_add r1 a1; u64_add r2 a2; u64_add r3 a3; u64_add r4 a4;
              u64_add r5 a5; u64_add r6 a6; u64_add r7 a7; u64_add r8 a8] in
    fe_mag (mr + ma) l /\ feval l = feval lr + feval la.
Proof.
  intros mr ma lr la (Hmr & r0 & r1 & r2 & r3 & r4 & r5 & r6 & r7 & r8 & -> & Hr)
         (Hma & a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & -> & Ha) Hm.
  exists r0, r1, r2, r3, r4, r5, r6, r7, r8, a0, a1, a2, a3, a4, a5, a6, a7, a8.
  split; [reflexivity|]. split; [reflexivity|]. cbv zeta.
  unfold limb_bound, limb8_bound in *.
  rewrite !u64_add_small by lia.
  split.
  - split; [lia|]. do 9 eexists. split; [reflexivity|].
    unfold limb_bound, limb8_bound. lia.
  - unfold feval. ring.
Qed.
