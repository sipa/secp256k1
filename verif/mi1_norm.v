(** The values that the signed functions of int128_struct_impl.h compute, as the symbolic
    execution leaves them: arithmetic shifts of int64_t values, and the two members of a
    secp256k1_int128. *)
Require Import fv521.base fv521.spec_modinv_inner.
Require Import fv521.i128_lemmas fv521.i128_norm fv521.mi1_lemmas.

Lemma signed_i64 : forall x, is_i64 x -> Int64.signed (Int64.repr x) = x.
Proof. unfold is_i64; intros. apply Int64.signed_repr. rep_lia. Qed.

(** [x >> n] for an int64_t [x]. *)
Lemma shr64_i64 : forall x n, is_i64 x -> 0 <= n < 64 ->
  Int64.shr (Int64.repr x) (Int64.repr n) = Int64.repr (Z.shiftr x n).
Proof.
  unfold is_i64; intros. unfold Int64.shr.
  rewrite Int64.signed_repr by rep_lia. rewrite Int64.unsigned_repr by rep_lia. reflexivity.
Qed.

Lemma is_i64_hi64 : forall c, - 2^127 <= c < 2^127 -> is_i64 (hi64 c).
Proof. exact hi64_signed_range. Qed.

(** The members of a secp256k1_int128. *)
Lemma i128_at_eq : forall sh c p,
  i128_at sh c p =
  !! (- 2^127 <= c < 2^127) && data_at sh t_u128 (u64 (lo64 c), u64 (hi64 c)) p.
Proof. intros. unfold i128_at. rewrite lo64_eq, hi64_eq. reflexivity. Qed.

Lemma i128_at_intro_mod : forall sh c lo hi p,
  - 2^127 <= c < 2^127 -> lo mod 2^64 = c mod 2^64 -> hi = c / 2^64 ->
  data_at sh t_u128 (u64 lo, u64 hi) p |-- i128_at sh c p.
Proof.
  intros sh c lo hi p Hc Hlo Hhi. unfold i128_at.
  rewrite <- (repr64_mod lo), Hlo, Hhi. entailer!.
Qed.

(** The same with the high half modulo 2^64 as well. *)
Lemma i128_at_intro_mod2 : forall sh c lo hi p,
  - 2^127 <= c < 2^127 -> lo mod 2^64 = c mod 2^64 -> hi mod 2^64 = (c / 2^64) mod 2^64 ->
  data_at sh t_u128 (u64 lo, u64 hi) p |-- i128_at sh c p.
Proof.
  intros sh c lo hi p Hc Hlo Hhi.
  rewrite <- (repr64_mod hi), Hhi, repr64_mod. apply i128_at_intro_mod; auto.
Qed.

(** [norm128] of i128_norm.v, and the arithmetic shifts. *)
Ltac normi128 :=
  norm128;
  repeat first [ rewrite shr64_i64 by first [assumption | lia] | progress norm128 ].

(** *** secp256k1_mul128

    The function mixes signed and unsigned operations, none of which wraps around except the
    last addition: its values are plain integer operations under [Int64.repr]. *)

Lemma is_i64_shiftr : forall x n, is_i64 x -> 0 <= n -> is_i64 (Z.shiftr x n).
Proof. unfold is_i64. intros. apply shiftr_signed_range; assumption. Qed.

(** What Verifiable C asks for a signed operation with the result [x]. *)
Lemma i64_tc : forall x, is_i64 x -> Int64.min_signed <= x <= Int64.max_signed.
Proof. unfold is_i64. intros. rep_lia. Qed.

(** [(uint32_t)x], in the two other forms that occur. *)
Lemma cast32_zmod : forall x, Int.unsigned (Int.repr (Int64.Z_mod_modulus x)) = lo32 x.
Proof. exact cast32_u64. Qed.
Lemma unsigned_repr_lo32 : forall x, Int.unsigned (Int.repr x) = lo32 x.
Proof. intro. rewrite Int.unsigned_repr_eq. rewrite lo32_eq. reflexivity. Qed.

Lemma repr64_eq_mod : forall x y, x mod 2^64 = y mod 2^64 -> Int64.repr x = Int64.repr y.
Proof. intros x y H. rewrite <- (repr64_mod x), H. apply repr64_mod. Qed.

(** Proves [is_i64 e], [is_u64 e] or the range of a shift count from the hypotheses. *)
Ltac solve_i64 :=
  first [ assumption | apply is_i64_shiftr; [assumption | lia] | lia ].

(** Brings the values into that form. The ranges that the shifts need have to be
    hypotheses. *)
Ltac normp :=
  repeat first
    [ rewrite cast32_u64
    | rewrite (Int.unsigned_repr 32) by rep_lia
    | rewrite unsigned_repr_lo32
    | rewrite mul64_repr
    | rewrite add64_repr
    | rewrite shr64_i64 by solve_i64
    | rewrite shru64_u64' by solve_i64
    | rewrite shl64_u64' by solve_i64 ].

(** Proves that the signed operations of an expression do not overflow, from hypotheses
    [is_i64 e] for their results [e]. *)
Ltac tc_i64 :=
  go_lower;
  repeat first
    [ rewrite cast32_zmod
    | rewrite (Int.unsigned_repr 32) by rep_lia
    | rewrite add64_repr
    | rewrite shr64_i64 by solve_i64
    | rewrite signed_i64 by solve_i64 ];
  repeat apply andp_right; try apply TT_right; apply prop_right; apply i64_tc; assumption.

(** Gives the name [x] to the value of the temporary [id]: the following steps then do not
    look into its value. *)
Ltac name_temp id x :=
  match goal with
  | |- semax _ (PROPx _ (LOCALx ?Q _)) _ _ =>
      match Q with context [temp id (Vlong (Int64.repr ?v))] => remember v as x end
  end.
