(** secp521r1_fe_sqrt satisfies its specification, given those of the functions that it calls.

    The specification states that the result is a^(2^519) and that the return value tells whether
    its square is a. That this is the case exactly for the squares modulo p is
    inv_sqrt_theory.v. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.inv_lemmas fv521.inv_base.

Lemma body_fe_sqrt : semax_body Vprog fe_specs f_secp521r1_fe_sqrt fe_sqrt_spec.
Proof.
  start_function.
  forward_call (a).                         (* secp521r1_fe_verify *)
  forward_call (a, Vint (Int.repr 8)).      (* secp521r1_fe_verify_magnitude *)
  (* r = a^(2^519) *)
  forward_call (r, a, shr, sha, ma, na, xa, 519, false).
  sep_apply (fe_rep_feq shr 1 false (xa ^ (2 ^ 519)) (fsqrt xa) r).
  { apply fsqrt_feq_pow. }
  (* t1 = r^2; ret = (t1 == a) *)
  forward_call (v_t1, r, Tsh, shr, 1, false, fsqrt xa, false).
  forward_call (v_t1, a, Tsh, sha, 1, false, fsqrt xa * fsqrt xa, ma, na, xa).
  forward.
  sep_apply (fe_rep_data_at_ Tsh 1 false (fsqrt xa * fsqrt xa) v_t1).
  entailer!.
Qed.
