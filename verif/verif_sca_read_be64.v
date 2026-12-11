(** secp256k1_read_be64 satisfies its specification. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_scalar.
Require Import fv521.conv_base fv521.sca_be64.

Definition Gprog : funspecs := sc_helper_specs.

(** Replaces a list of known length 8 by its 8 elements. *)
Ltac destruct_list8 l :=
  let H := fresh in
  assert (H : Zlength l = 8) by assumption;
  do 8 (destruct l as [|? l];
        [exfalso; revert H; clear; intro H; autorewrite with sublist in H; lia|]);
  destruct l; [|exfalso; revert H; clear; intro H; autorewrite with sublist in H; rep_lia];
  clear H.

Lemma body_read_be64 : semax_body Vprog Gprog f_secp256k1_read_be64 read_be64_spec.
Proof.
  start_function.
  rename H into Lbs, H0 into Hbs.
  unfold bytes_at. rewrite Lbs.
  destruct_list8 bs. clear Lbs.
  unfold is_bytes in Hbs. split_Forall.
  simpl map.
  do 8 (fwd_byte; norm64).
  forward.
  cnorm64.
  rewrite read_be64_val by assumption.
  apply prop_right. reflexivity.
Qed.
