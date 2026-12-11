(** secp521r1_fe_verify, secp521r1_fe_verify_magnitude and secp521r1_fe_equal satisfy their
    specifications. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.ops_lemmas.

Lemma body_fe_verify : semax_body Vprog fe_specs f_secp521r1_fe_verify fe_verify_spec.
Proof. start_function. forward. entailer!. Qed.

Lemma body_fe_verify_magnitude :
  semax_body Vprog fe_specs f_secp521r1_fe_verify_magnitude fe_verify_magnitude_spec.
Proof. start_function. forward. entailer!. Qed.

(** A field element is memory that can be given back. *)
Lemma fe_rep_data_at_ : forall sh m n x p, fe_rep sh m n x p |-- data_at_ sh t_fe p.
Proof. intros. unfold fe_rep, fe_at. Intros l. cancel. Qed.

Lemma body_fe_equal : semax_body Vprog fe_specs f_secp521r1_fe_equal fe_equal_spec.
Proof.
  start_function.
  forward_call (a).
  forward_call (b).
  forward_call (a, Vint (Int.repr 1)).
  forward_call (b, Vint (Int.repr 30)).
  forward_call (v_na, a, Tsh, sha, ma, na, xa, 1, false).
  forward_call (v_na, b, Tsh, shb, 1 + 1, false, - xa, mb, nb, xb).
  forward_call (v_na, Tsh, 1 + 1 + mb, false, - xa + xb).
  forward.
  rewrite fe_equal_iff.
  sep_apply (fe_rep_data_at_ Tsh (1 + 1 + mb) false (- xa + xb) v_na).
  entailer!.
Qed.
