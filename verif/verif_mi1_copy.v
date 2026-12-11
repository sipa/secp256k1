(** secp256k1_modinv64_521_signed62_copy (src/modinv64_impl.h) satisfies its specification. *)
Require Import fv521.base fv521.spec_modinv_inner.

Definition Gprog : funspecs := [signed62_copy_spec].

Lemma body_signed62_copy :
  semax_body Vprog Gprog f_secp256k1_modinv64_521_signed62_copy signed62_copy_spec.
Proof.
  start_function.
  rename H into Hlen.
  destruct_list9 v.
  unfold signed62_at; simpl map.
  change (data_at_ shr t_signed62 r)
    with (data_at shr t_signed62
            [Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef] r).
  do 18 forward.
  unfold signed62_at; simpl map.
  entailer!.
Qed.
