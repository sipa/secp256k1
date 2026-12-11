(** Common definitions of the Verifiable C proofs: the program, its types, and how 64-bit values
    and the emulated 128-bit integers are represented in memory. *)
Require Export VST.floyd.proofauto.
Require Export fv521.generated.fe_ge.
Require Export fv521.Word fv521.Fe fv521.ctz_lemmas.

#[export] Instance CompSpecs : compspecs. make_compspecs prog. Defined.
Definition Vprog : varspecs. mk_varspecs prog. Defined.

(** The structure types of the C code. *)
Definition t_u128 := Tstruct _secp256k1_uint128 noattr.       (* also secp256k1_int128 *)
Definition t_signed62 := Tstruct _secp256k1_modinv64_521_signed62 noattr.
Definition t_modinfo := Tstruct _secp256k1_modinv64_521_modinfo noattr.
Definition t_fe := Tstruct _secp521r1_fe noattr.
Definition t_fe_storage := Tstruct _secp521r1_fe_storage noattr.
Definition t_scalar := Tstruct _secp521r1_scalar noattr.
Definition t_ge := Tstruct _secp521r1_ge noattr.
Definition t_gej := Tstruct _secp521r1_gej noattr.
Definition t_ge_storage := Tstruct _secp521r1_ge_storage noattr.
Definition t_strauss_point_state := Tstruct _secp521r1_strauss_point_state noattr.
Definition t_strauss_state := Tstruct _secp521r1_strauss_state noattr.

(** A uint64_t with value [x], and an array of them. *)
Abbreviation u64 x := (Vlong (Int64.repr x)).
Definition u64s (l : list Z) : list val := map Vlong (map Int64.repr l).

(** The table of secp256k1_ctz64_var_debruijn (src/util.h), the array debruijn of that
    function. The modular inverse in variable time counts trailing zero bits with it. *)
Definition ctz64_table_at (gv : globals) : mpred :=
  data_at Ers (tarray tuchar 64) (map Vint (map Int.repr ctz64_table)) (gv _debruijn).

(** [is_u64 x]: [x] is the value of a uint64_t. *)
Definition is_u64 (x : Z) : Prop := 0 <= x < 2^64.

Create HintDb u64.

Lemma is_u64_add : forall x y, is_u64 (u64_add x y).
Proof. exact u64_add_range. Qed.
Lemma is_u64_sub : forall x y, is_u64 (u64_sub x y).
Proof. exact u64_sub_range. Qed.
Lemma is_u64_mul : forall x y, is_u64 (u64_mul x y).
Proof. exact u64_mul_range. Qed.
Lemma is_u64_to_u64 : forall c, is_u64 (u128_to_u64 c).
Proof. exact u128_to_u64_range. Qed.
Lemma is_u64_land : forall x y, is_u64 x -> 0 <= y -> is_u64 (Z.land x y).
Proof.
  unfold is_u64; intros x y [Hx Hx'] Hy. split; [apply Z.land_nonneg; auto|].
  destruct (Z.eq_dec x 0) as [->|]; [rewrite Z.land_0_l; reflexivity|].
  assert (Z.log2 (Z.land x y) < 64).
  { eapply Z.le_lt_trans; [apply Z.log2_land; lia|].
    apply Z.min_lt_iff. left. apply Z.log2_lt_pow2; lia. }
  destruct (Z.eq_dec (Z.land x y) 0) as [->|]; [reflexivity|].
  apply Z.log2_lt_pow2; [|assumption]. pose proof (Z.land_nonneg x y). lia.
Qed.
Lemma is_u64_shiftr : forall x n, is_u64 x -> 0 <= n -> is_u64 (Z.shiftr x n).
Proof.
  unfold is_u64; intros x n [Hx Hx'] Hn. rewrite Z.shiftr_div_pow2 by assumption.
  apply u128_rshift_range_gen; lia.
Qed.
#[export] Hint Resolve is_u64_add is_u64_sub is_u64_mul is_u64_to_u64 is_u64_land is_u64_shiftr : u64.

Lemma is_u64_const : forall x, andb (0 <=? x) (x <? 2^64) = true -> is_u64 x.
Proof. unfold is_u64; intros x H. apply andb_true_iff in H. lia. Qed.

(** Proves goals [is_u64 e] and [0 <= k] for constants. *)
Ltac solve_u64 :=
  solve [ auto 20 with u64
        | apply is_u64_const; reflexivity
        | (repeat first [ apply is_u64_add | apply is_u64_sub | apply is_u64_mul | apply is_u64_to_u64
                        | apply is_u64_land | apply is_u64_shiftr
                        | assumption | apply is_u64_const; reflexivity | lia ]) ].

(** Splits a hypothesis [Forall is_u64 [x0; ...]] into one hypothesis for each element. *)
Ltac split_Forall :=
  repeat match goal with
  | H : Forall _ (_ :: _) |- _ => apply Forall_cons_iff in H; destruct H as [? H]
  | H : Forall _ [] |- _ => clear H
  end.

(** Replaces a list of known length 9 by its 9 elements. *)
Ltac destruct_list9 l :=
  let H := fresh in
  assert (H : Zlength l = 9) by assumption;
  do 9 (destruct l as [|? l]; [exfalso; revert H; clear; intro H; autorewrite with sublist in H; lia|]);
  destruct l; [|exfalso; revert H; clear; intro H; autorewrite with sublist in H; rep_lia];
  clear H.

(** *** 64-bit operations, as the symbolic execution leaves them, in terms of Word.v *)

Lemma repr64_mod : forall x, Int64.repr (x mod 2^64) = Int64.repr x.
Proof.
  intro. apply Int64.eqm_samerepr, Int64.eqm_sym. apply Zbits.eqmod_mod. reflexivity.
Qed.

Lemma mul64_u64 : forall x y, Int64.mul (Int64.repr x) (Int64.repr y) = Int64.repr (u64_mul x y).
Proof. intros. unfold u64_mul. rewrite repr64_mod. apply mul64_repr. Qed.
Lemma add64_u64 : forall x y, Int64.add (Int64.repr x) (Int64.repr y) = Int64.repr (u64_add x y).
Proof. intros. unfold u64_add. rewrite repr64_mod. apply add64_repr. Qed.
Lemma sub64_u64 : forall x y, Int64.sub (Int64.repr x) (Int64.repr y) = Int64.repr (u64_sub x y).
Proof. intros. unfold u64_sub. rewrite repr64_mod. apply sub64_repr. Qed.
Lemma and64_u64 : forall x y, Int64.and (Int64.repr x) (Int64.repr y) = Int64.repr (Z.land x y).
Proof. intros. apply and64_repr. Qed.
Lemma or64_u64 : forall x y, Int64.or (Int64.repr x) (Int64.repr y) = Int64.repr (Z.lor x y).
Proof. intros. apply or64_repr. Qed.
Lemma shru64_u64 : forall x n, is_u64 x -> 0 <= n < 64 ->
  Int64.shru' (Int64.repr x) (Int.repr n) = Int64.repr (Z.shiftr x n).
Proof.
  unfold is_u64; intros. unfold Int64.shru'.
  rewrite Int64.unsigned_repr by rep_lia. rewrite Int.unsigned_repr by rep_lia. reflexivity.
Qed.
Lemma shl64_u64 : forall x n, is_u64 x -> 0 <= n < 64 ->
  Int64.shl' (Int64.repr x) (Int.repr n) = Int64.repr (Z.shiftl x n).
Proof.
  unfold is_u64; intros. unfold Int64.shl'.
  rewrite Int64.unsigned_repr by rep_lia. rewrite Int.unsigned_repr by rep_lia. reflexivity.
Qed.

(** Picks element [i] of a list that is written out. *)
Ltac nth_of i l :=
  lazymatch l with
  | ?x :: ?l' => lazymatch i with
                 | 0 => x
                 | _ => let j := eval compute in (i - 1) in nth_of j l'
                 end
  end.

(** Brings the 64-bit values of the precondition into the form [u64 e], with [e] in terms of the
    operations of Word.v. To be used after each [forward]. *)
Ltac norm64 :=
  repeat match goal with
  | |- context [@Znth ?A ?d ?i (?x :: ?l)] =>
      let v := nth_of i (x :: l) in change (@Znth A d i (x :: l)) with v
  end;
  repeat match goal with
  | |- context [Int.signed (Int.repr ?k)] =>
      rewrite (Int.signed_repr k) by rep_lia
  | |- context [Int.unsigned (Int.repr ?k)] =>
      rewrite (Int.unsigned_repr k) by rep_lia
  end;
  repeat first
    [ rewrite mul64_u64 | rewrite add64_u64 | rewrite sub64_u64 | rewrite and64_u64
    | rewrite or64_u64
    | rewrite shru64_u64 by first [solve_u64 | lia]
    | rewrite shl64_u64 by first [solve_u64 | lia] ].

Ltac fwd := forward; norm64.

(** A secp256k1_uint128 at [p] with value [c]. *)
Definition u128_at (sh : share) (c : Z) (p : val) : mpred :=
  !! (0 <= c < 2^128) &&
  data_at sh t_u128 (u64 (c mod 2^64), u64 (c / 2^64)) p.

Lemma u128_at_data_at_ : forall sh c p, u128_at sh c p |-- data_at_ sh t_u128 p.
Proof. intros. unfold u128_at. Intros. cancel. Qed.

Lemma u128_at_range : forall sh c p, u128_at sh c p |-- !! (0 <= c < 2^128).
Proof. intros. unfold u128_at. entailer!. Qed.
#[export] Hint Resolve u128_at_range : saturate_local.

Lemma u128_at_valid_pointer : forall sh c p,
  sepalg.nonidentity sh -> u128_at sh c p |-- valid_pointer p.
Proof. intros. unfold u128_at. Intros. auto with valid_pointer. Qed.
#[export] Hint Resolve u128_at_valid_pointer : valid_pointer.

(** *** Calls of the int128 functions *)

(** The value [v] of a temporary that holds [u64 v]. *)
Ltac temp_val id :=
  lazymatch goal with
  | |- semax _ (PROPx _ (LOCALx ?Q _)) _ _ =>
      lazymatch Q with context [temp id (Vlong (Int64.repr ?v))] => v end
  end.

Ltac arg_val e :=
  lazymatch e with
  | Etempvar ?id _ => temp_val id
  | Econst_int (Int.repr ?n) _ => n
  end.

(** The function and the arguments of the call that comes next. *)
Ltac next_call :=
  lazymatch goal with
  | |- semax _ _ ?stmt _ =>
      lazymatch stmt with
      | Ssequence (Scall _ (Evar ?f _) ?args) _ => constr:((f, args))
      | Ssequence (Ssequence (Scall _ (Evar ?f _) ?args) _) _ => constr:((f, args))
      | Scall _ (Evar ?f _) ?args => constr:((f, args))
      end
  end.

(** Executes a call of a function of int128.h on the secp256k1_uint128 of the precondition. The
    specifications of spec_int128.v have to be in the function context. *)
Ltac call128 :=
  let fa := next_call in
  lazymatch goal with
  | |- semax _ (PROPx _ (LOCALx _ (SEPx ?R))) _ _ =>
    lazymatch fa with
    | (_secp256k1_u128_mul, [_; ?e1; ?e2]) =>
        let a := arg_val e1 in let b := arg_val e2 in
        lazymatch R with context [data_at_ ?sh (Tstruct _secp256k1_uint128 noattr) ?p] =>
          forward_call (p, sh, a, b); [ solve_u64 .. | ] end
    | (_secp256k1_u128_accum_mul, [_; ?e1; ?e2]) =>
        let a := arg_val e1 in let b := arg_val e2 in
        lazymatch R with context [u128_at ?sh ?c ?p] =>
          forward_call (p, sh, c, a, b); [ solve_u64 .. | ] end
    | (_secp256k1_u128_accum_u64, [_; ?e1]) =>
        let a := arg_val e1 in
        lazymatch R with context [u128_at ?sh ?c ?p] =>
          forward_call (p, sh, c, a); [ solve_u64 .. | ] end
    | (_secp256k1_u128_rshift, [_; ?e1]) =>
        let n := arg_val e1 in
        lazymatch R with context [u128_at ?sh ?c ?p] =>
          forward_call (p, sh, c, n); [ lia .. | ] end
    | (_secp256k1_u128_to_u64, [_]) =>
        lazymatch R with context [u128_at ?sh ?c ?p] =>
          forward_call (p, sh, c) end
    end
  end.

(** One step of the symbolic execution of straight-line code with calls of int128 functions.
    Variables that are not used any more are dropped: every load from an array has its own
    temporary variable, and the steps get slower with the number of variables. *)
Ltac step128 :=
  lazymatch goal with
  | |- semax _ _ (Ssequence _ _) _ => first [ call128; try deadvars! | fwd ]
  end.

(** The last statement of a function and its return, which leave the postcondition to prove. *)
Ltac fwd_last :=
  repeat lazymatch goal with |- semax _ _ _ _ => forward end.

(** *** Field elements *)

(** Replaces a hypothesis [fe_mag m l] by the limbs of [l] and their bounds. *)
Ltac destruct_fe_mag H :=
  let Hm := fresh "Hm" in
  destruct H as (Hm & ?a0 & ?a1 & ?a2 & ?a3 & ?a4 & ?a5 & ?a6 & ?a7 & ?a8 & -> &
                 ?Ha0 & ?Ha1 & ?Ha2 & ?Ha3 & ?Ha4 & ?Ha5 & ?Ha6 & ?Ha7 & ?Ha8).

Lemma fe_mag_is_u64 : forall m l, fe_mag m l -> Forall is_u64 l.
Proof. exact fe_mag_limbs_range. Qed.

(** The operations of Word.v stay folded in the Verifiable C proofs: their properties are used
    through lemmas. *)
#[global] Opaque u64_add u64_sub u64_mul u128_mul u128_accum_mul u128_accum_u64 u128_rshift
  u128_to_u64.
