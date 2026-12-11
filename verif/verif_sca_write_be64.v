(** secp256k1_write_be64 satisfies its specification. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_scalar.
Require Import fv521.conv_b66_lemmas fv521.conv_base fv521.sca_be64.

Definition Gprog : funspecs := sc_helper_specs.

(** The byte that [p[j] = x >> k] stores, as the symbolic execution leaves it. *)
Lemma write_be64_byte : forall x k, is_u64 x -> 0 <= k ->
  Int.zero_ext 8 (Int.repr (Int64.Z_mod_modulus (Z.shiftr (Int64.Z_mod_modulus x) k))) =
  Int.repr ((x / 2^k) mod 256).
Proof.
  intros x k Hx Hk.
  pose proof (is_u64_shiftr x k Hx Hk) as Hs. unfold is_u64 in Hx, Hs.
  rewrite !Int64.Z_mod_modulus_eq. change Int64.modulus with (2^64).
  rewrite (Z.mod_small x) by assumption. rewrite (Z.mod_small (Z.shiftr x k)) by assumption.
  rewrite Z.shiftr_div_pow2 by assumption.
  rewrite Int.zero_ext_and by lia. change (two_p 8 - 1) with 255.
  rewrite and_repr, land_255_r. reflexivity.
Qed.

Lemma write_be64_byte0 : forall x, is_u64 x ->
  Int.zero_ext 8 (Int.repr (Int64.Z_mod_modulus x)) = Int.repr (x mod 256).
Proof.
  intros x Hx. unfold is_u64 in Hx.
  rewrite Int64.Z_mod_modulus_eq. change Int64.modulus with (2^64).
  rewrite (Z.mod_small x) by assumption.
  rewrite Int.zero_ext_and by lia. change (two_p 8 - 1) with 255.
  rewrite and_repr, land_255_r. reflexivity.
Qed.

(** With [Z.shiftr] transparent, [forward] on [p[j] = x >> k] unfolds the shift, in a time that
    grows exponentially with [k]. *)
#[local] Opaque Z.shiftr.

Lemma body_write_be64 : semax_body Vprog Gprog f_secp256k1_write_be64 write_be64_spec.
Proof.
  start_function.
  rename H into Hx.
  change (data_at_ sh (tarray tuchar 8) p) with
    (data_at sh (tarray tuchar 8)
       [Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef] p).
  do 7 (forward; simpl_upd).
  forward.
  simpl_upd.
  rewrite !write_be64_byte by first [assumption | lia].
  rewrite write_be64_byte0 by assumption.
  unfold bytes_at. rewrite Zlength_be_bytes, be_bytes_8.
  entailer!.
Qed.
