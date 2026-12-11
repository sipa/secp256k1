(** secp521r1_scalar_copy satisfies its specification. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_scalar fv521.sc_lemmas.
Require Import fv521.ops_base.

Definition Gprog : funspecs := scalar_specs.

Lemma body_scalar_copy : semax_body Vprog Gprog f_secp521r1_scalar_copy scalar_copy_spec.
Proof.
  start_function.
  rename H into Ll, H0 into Ul, H1 into Halias.
  destruct_list9 l. clear Ll.
  unfold sc_at, u64s; simpl map.
  destruct alias.
  - rewrite (Halias eq_refl) in *.
    repeat fwdu.
    unfold sc_at, u64s; simpl map.
    entailer!.
  - change (data_at_ shr t_scalar r) with
      (data_at shr t_scalar
         [Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef] r).
    repeat fwdu.
    unfold sc_at, u64s; simpl map.
    entailer!.
Qed.
