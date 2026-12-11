(** secp521r1_ecmult: r = na A + ng G, with Strauss' algorithm for one point. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.gb_spec.
Require Import fv521.gb_array fv521.spec_modinv fv521.spec_scalar fv521.sc_lemmas.
Require Import fv521.spec_ecmult fv521.ecm_lemmas fv521.cg_group fv521.ec_mem.

Definition Gprog : funspecs := [ecmult_strauss_wnaf_spec].

Lemma body_ecmult : semax_body Vprog Gprog f_secp521r1_ecmult ecmult_spec.
Proof.
  start_function.
  rename H into HA. rename H0 into HoA. rename H1 into Hal.
  forward. forward. forward.
  (* the point and the scalar as arrays of one element *)
  sep_apply (gej_array_1 (if alias then shr else sha) X Y Zc inf a).
  sep_apply (sc_array_1 shn x na).
  change (tarray (Tstruct _secp521r1_gej noattr) 8) with (tarray t_gej (8 * Zlength [(X, Y, Zc, inf)])).
  change (tarray (Tstruct _secp521r1_ge noattr) 8) with (tarray t_ge (8 * Zlength [(X, Y, Zc, inf)])).
  change (tarray (Tstruct _secp521r1_strauss_point_state noattr) 1)
    with (tarray t_strauss_point_state (Zlength [(X, Y, Zc, inf)])).
  forward_call (v_state, r, a, na, ng, v_prej, v_pre_a, v_ps, Tsh, shr, sha, shn, shg,
                [(X, Y, Zc, inf)], [A], [x], g, alias, has_ng, gv).
  change (8 * Zlength [(X, Y, Zc, inf)]) with 8.
  change (Zlength [(X, Y, Zc, inf)]) with 1.
  sep_apply (gej_is_eq shr
               (pt_add (msm (combine [x] [A])) (pt_mul (if has_ng then g else 0) G521))
               (pt_add (pt_mul x A) (pt_mul (if has_ng then g else 0) G521)) r).
  { cbn [combine msm fold_right fst snd]. rewrite pt_add_Inf_r. reflexivity. }
  sep_apply (sc_array_1_inv shn x na).
  destruct alias; [|sep_apply (gej_array_1_inv sha X Y Zc inf a)]; entailer!.
Qed.
