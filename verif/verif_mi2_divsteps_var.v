(** secp256k1_modinv64_divsteps_62_var (src/modinv64_impl.h) satisfies its specification. *)
Require Import fv521.base fv521.spec_modinv_inner fv521.mi2_lemmas fv521.mi2_base.

Definition Gprog : funspecs := [ctz64_var_spec].

Local Opaque edivsteps.

(** Sums, products and negations of 64-bit values as one [Int64.repr]. *)
Ltac ring64 :=
  repeat first [rewrite mul64_repr | rewrite add64_repr | rewrite sub64_repr | rewrite neg64_repr].

(** An assignment with a shift by a variable or computed amount: the amount is below 64. *)
Ltac fwd_shift :=
  forward; [entailer!; change (Int.unsigned Int64.iwordsize') with 64; lia|].

(** [limit = ((int)eta + 1) > i ? i : ((int)eta + 1)] for an eta = [e1] that is not negative:
    the temporary [tid] of the conditional expression gets min(e1 + 1, i). *)
Ltac fwd_limit tid e1 i :=
  forward_if (temp tid (Vint (Int.repr (Z.min (e1 + 1) i))));
  [ entailer!; rewrite Zmm64_small by rep_lia; rewrite !Int.signed_repr by rep_lia; rep_lia
  | match goal with H : _ < Int.signed _ |- _ =>
      rewrite Zmm64_small in H by rep_lia; rewrite Int.signed_repr in H by rep_lia end;
    forward; entailer!; rewrite Z.min_r by lia; reflexivity
  | match goal with H : _ >= Int.signed _ |- _ =>
      rewrite Zmm64_small in H by rep_lia; rewrite Int.signed_repr in H by rep_lia end;
    forward;
    [ entailer!; rewrite Zmm64_small by rep_lia; rewrite !Int.signed_repr by rep_lia; rep_lia
    | entailer!; rewrite ?Int64.unsigned_repr by rep_lia; rewrite ?add_repr;
      rewrite Z.min_l by lia; reflexivity ]
  | ].

Lemma body_divsteps_62_var :
  semax_body Vprog Gprog f_secp256k1_modinv64_divsteps_62_var divsteps_62_var_spec.
Proof.
  start_function.
  rename H into Heta, H0 into Hf, H1 into Hf0, H2 into Hg0.
  do 7 forward.
  (* The invariant at the top of the loop is [top_inv]; the loop is left from the state
     [mid_inv] with i = 0. *)
  forward_loop
    (EX i : Z, EX e : Z, EX cf : Z, EX cg : Z, EX u : Z, EX v : Z, EX q : Z, EX r : Z,
     PROP (top_inv eta f g i e cf cg u v q r)
     LOCAL (temp _i (Vint (Int.repr i)); temp _eta (u64 e); temp _f (u64 cf); temp _g (u64 cg);
            temp _u (u64 u); temp _v (u64 v); temp _q (u64 q); temp _r (u64 r); temp _t t; gvars gv)
     SEP (data_at_ sh t_trans t; ctz64_table_at gv))%assert
    break:
    (EX e : Z, EX cf : Z, EX cg : Z, EX u : Z, EX v : Z, EX q : Z, EX r : Z,
     PROP (mid_inv eta f g 0 e cf cg u v q r)
     LOCAL (temp _eta (u64 e); temp _u (u64 u); temp _v (u64 v); temp _q (u64 q);
            temp _r (u64 r); temp _t t; gvars gv)
     SEP (data_at_ sh t_trans t; ctz64_table_at gv))%assert.
  - Exists 62 eta (f0 mod 2^64) (g0 mod 2^64) 1 0 0 1.
    rewrite !repr64_mod. entailer!. apply top_inv_init; assumption.
  - Intros i e cf cg u v q r. rename H into Hinv.
    pose proof (top_inv_eta _ _ _ _ _ _ _ _ _ _ _ Hinv) as He.
    assert (Hi : 0 <= i <= 62) by (destruct Hinv as (? & _); assumption).
    assert (Ucf : is_u64 cf) by (destruct Hinv as (_ & ? & _); assumption).
    assert (Ucg : is_u64 cg) by (destruct Hinv as (_ & _ & ? & _); assumption).
    (* zeros = secp256k1_ctz64_var(g | (UINT64_MAX << i)) *)
    forward_call (Z.lor cg (2^64 - 2^i), gv).
    { change (Int.unsigned Int64.iwordsize') with 64. lia. }
    { entailer!. simpl. rewrite sentinel_repr by lia. reflexivity. }
    { apply sentinel_range; [assumption|lia]. }
    Intros z. rename H into Hz, H0 into Hzd, H1 into Hzo.
    (* The shifts by zeros, and eta and i. *)
    fwd_shift. fwd_shift. fwd_shift. forward. forward.
    rewrite (Int.signed_repr z), (Int.unsigned_repr z) by rep_lia.
    rewrite !shl64_repr_int, shru64_repr_int, sub64_repr, sub_repr by (assumption || lia).
    destruct (top_to_mid eta f g _ _ _ _ _ _ _ _ z Hinv ltac:(lia) Hzd Hzo) as (Hzi & Hmid).
    clear Hinv He Hzd Hzo Ucg. revert Hmid.
    generalize (i - z) (e - z) (cg / 2^z) (u * 2^z) (v * 2^z).
    clear i e cg u v Hi Hzi.
    intros i e cg u v Hmid.
    pose proof (mid_inv_eta _ _ _ _ _ _ _ _ _ _ _ Hmid) as He.
    assert (Hi : 0 <= i <= 62) by (destruct Hmid as (? & _); assumption).
    assert (Ucg : is_u64 cg) by (destruct Hmid as (_ & _ & ? & _); assumption).
    (* if (i == 0) break *)
    forward_if (i <> 0).
    { forward. Exists e cf cg u v q r. entailer!. }
    { forward. entailer!. }
    Intros. rename H into Hi0.
    (* The two branches end with a w for which the rest of the iteration gives [top_inv]. *)
    forward_if
      (EX e1 : Z, EX f1 : Z, EX g1 : Z, EX u1 : Z, EX v1 : Z, EX q1 : Z, EX r1 : Z, EX w : Z,
       PROP (0 <= w < 64;
             top_inv eta f g i e1 f1 ((g1 + f1 * w) mod 2^64) u1 v1 (q1 + u1 * w) (r1 + v1 * w))
       LOCAL (temp _i (Vint (Int.repr i)); temp _eta (u64 e1); temp _f (u64 f1);
              temp _g (u64 g1); temp _u (u64 u1); temp _v (u64 v1); temp _q (u64 q1);
              temp _r (u64 r1); temp _w (Vint (Int.repr w)); temp _t t; gvars gv)
       SEP (data_at_ sh t_trans t; ctz64_table_at gv))%assert.
    { (* eta < 0: swap *)
      rename H into Hneg.
      forward. { entailer!. rewrite Int64.signed_zero. rep_lia. }
      do 9 forward.
      rewrite !neg64_repr.
      assert (He1 : 0 < - e <= 2^30 + 62) by lia.
      fwd_limit _t'2 (- e) i.
      forward.
      fwd_shift.
      forward.
      rewrite mask63_repr by lia.
      rewrite (Int.signed_repr 2) by rep_lia.
      ring64. rewrite and_mask_unsigned by lia.
      destruct (mid_to_top_swap eta f g i e cf cg u v q r _ Hmid Hi0 Hneg eq_refl)
        as (Hw & Htop).
      Exists (- e) cg (- cf) q r (- u) (- v)
             ((cg * - cf * (cg * cg - 2)) mod 2^(Z.min (Z.min (- e + 1) i) 6)).
      entailer!. }
    { (* eta >= 0 *)
      rename H into Hpos.
      assert (He1 : 0 <= e <= 2^30 + 62) by lia.
      fwd_limit _t'3 e i.
      forward.
      fwd_shift.
      rewrite mask15_repr by lia.
      forward. forward.
      rewrite !(Int.signed_repr 1), !(Int.signed_repr 4) by rep_lia.
      rewrite add64_repr, and64_repr, shl1_repr, add64_repr.
      rewrite w4_unsigned by lia.
      destruct (mid_to_top_noswap eta f g i e cf cg u v q r _ Hmid Hi0 ltac:(lia) eq_refl)
        as (Hw & Htop).
      Exists e cf cg u v q r
             ((- (cf + 2 * Z.land (cf + 1) 4) * cg) mod 2^(Z.min (Z.min (e + 1) i) 4)).
      entailer!. }
    (* g += f * w; q += u * w; r += v * w *)
    Intros e1 f1 g1 u1 v1 q1 r1 w. rename H into Hw, H0 into Htop.
    do 3 forward.
    rewrite (Int.unsigned_repr w) by rep_lia. ring64.
    Exists i e1 f1 ((g1 + f1 * w) mod 2^64) u1 v1 (q1 + u1 * w) (r1 + v1 * w).
    rewrite repr64_mod. entailer!.
  - Intros e cf cg u v q r. rename H into Hmid.
    destruct (mid_inv_final _ _ _ _ _ _ _ _ _ _ Hmid) as (He & Hok & Huv & Hqr).
    do 5 forward.
    Exists u v q r. unfold trans_at. entailer!.
Qed.
