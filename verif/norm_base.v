(** 64-bit operations of the normalization functions that base.v does not cover, and the
    tactics for them. *)
Require Import fv521.base.

Lemma shru64_shru : forall x n, is_u64 x -> 0 <= n < 64 ->
  Int64.shru (Int64.repr x) (Int64.repr n) = Int64.repr (Z.shiftr x n).
Proof.
  unfold is_u64; intros. unfold Int64.shru.
  rewrite !Int64.unsigned_repr by rep_lia. reflexivity.
Qed.

Lemma xor64_u64 : forall x y, is_u64 x -> is_u64 y ->
  Int64.xor (Int64.repr x) (Int64.repr y) = Int64.repr (Z.lxor x y).
Proof.
  unfold is_u64; intros. unfold Int64.xor.
  rewrite !Int64.unsigned_repr by rep_lia. reflexivity.
Qed.

(** [norm64] with the shifts as [forward] leaves them here, and exclusive or. *)
Ltac norm64' :=
  norm64;
  repeat first
    [ rewrite mul64_u64 | rewrite add64_u64 | rewrite sub64_u64 | rewrite and64_u64
    | rewrite or64_u64
    | rewrite shru64_shru by first [solve_u64 | lia]
    | rewrite xor64_u64 by solve_u64 ].

Ltac fwd' := forward; norm64'.

(** Symbolic execution up to the last statement. *)
Ltac fwd_seq := repeat lazymatch goal with |- semax _ _ (Ssequence _ _) _ => fwd' end.

(** Comparisons of uint64_t values, and [|] and [&] of two results of comparisons. *)
Lemma eq64_u64 : forall x y, is_u64 x -> is_u64 y ->
  Int64.eq (Int64.repr x) (Int64.repr y) = (x =? y).
Proof.
  unfold is_u64; intros. unfold Int64.eq. rewrite !Int64.unsigned_repr by rep_lia.
  destruct (zeq x y) as [->|]; [rewrite Z.eqb_refl; reflexivity|].
  symmetry. apply Z.eqb_neq. assumption.
Qed.

Lemma b2z_lor : forall a b : bool, Z.lor (Z.b2z a) (Z.b2z b) = Z.b2z (a || b).
Proof. destruct a, b; reflexivity. Qed.

Lemma and_b2z_nonzero : forall a b : bool,
  Int.and (Int.repr (Z.b2z a)) (Int.repr (Z.b2z b)) <> Int.zero -> a = true /\ b = true.
Proof. destruct a, b; intro H; try (contradiction H; reflexivity); split; reflexivity. Qed.

Lemma zeq_eqb : forall a b : Z, proj_sumbool (zeq a b) = (a =? b).
Proof.
  intros. destruct (zeq a b); simpl; symmetry; [apply Z.eqb_eq | apply Z.eqb_neq]; assumption.
Qed.

(** [&] of two results of comparisons, converted to uint64_t. *)
Lemma signed_and_b2z : forall a b : bool,
  Int.signed (Int.and (Int.repr (Z.b2z a)) (Int.repr (Z.b2z b))) = Z.b2z (a && b).
Proof. destruct a, b; reflexivity. Qed.

(** Brings comparisons of uint64_t values into the form [x =? y]. *)
Ltac norm_eq64 :=
  repeat match goal with
  | |- context [Int64.cmpu Ceq ?a ?b] => change (Int64.cmpu Ceq a b) with (Int64.eq a b)
  end;
  rewrite ?zeq_eqb.

Lemma repr64_zero : forall x, is_u64 x -> Int64.repr x = Int64.zero -> x = 0.
Proof.
  unfold is_u64; intros x Hx H. apply (f_equal Int64.unsigned) in H.
  rewrite Int64.unsigned_repr, Int64.unsigned_zero in H by rep_lia. exact H.
Qed.

(** The list [l], written out, with element [i] replaced by [v]. *)
Ltac upd_of i l v :=
  lazymatch l with
  | ?x :: ?l' => lazymatch i with
                 | 0 => constr:(v :: l')
                 | _ => let j := eval compute in (i - 1) in
                        let r := upd_of j l' v in constr:(x :: r)
                 end
  end.

(** Carries out the stores into arrays that are written out. *)
Ltac simpl_upd :=
  repeat match goal with
  | |- context [@upd_Znth ?A ?i (?x :: ?l) ?v] =>
      let r := upd_of i (x :: l) v in change (@upd_Znth A i (x :: l) v) with r
  end.

(** [fwd'] for code that loads from an array after stores into it. *)
Ltac fwda := forward; simpl_upd; norm64'.
