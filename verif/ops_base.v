(** Tactics and lemmas for the proofs of the limb-wise field operations. *)
Require Import fv521.base.

(** ** Arrays that are written out *)

(** The list [l], written out, with element [i] replaced by [v]. *)
Ltac upd_of i l v :=
  lazymatch l with
  | ?x :: ?l' => lazymatch i with
                 | 0 => constr:(v :: l')
                 | _ => let j := eval compute in (i - 1) in
                        let r := upd_of j l' v in constr:(x :: r)
                 end
  end.

(** Carries out the updates of lists that are written out. *)
Ltac norm_upd :=
  repeat match goal with
  | |- context [@upd_Znth ?A ?i (?x :: ?l) ?v] =>
      let r := upd_of i (x :: l) v in change (@upd_Znth A i (x :: l) v) with r
  end.

(** Carries out the reads of lists that are written out. *)
Ltac norm_znth :=
  repeat match goal with
  | |- context [@Znth ?A ?d ?i (?x :: ?l)] =>
      let v := nth_of i (x :: l) in change (@Znth A d i (x :: l)) with v
  end.

(** An uninitialized secp521r1_fe as a list of limbs. *)
Lemma fe_uninit_eq : forall sh p,
  data_at_ sh t_fe p =
  data_at sh t_fe [Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef] p.
Proof. intros. reflexivity. Qed.

(** ** 64-bit operations *)

(** Shifts by a constant, as the symbolic execution leaves them when the shifted value is not in
    a temporary of its own. *)
Lemma shru64_repr : forall x n, is_u64 x -> 0 <= n < 64 ->
  Int64.shru (Int64.repr x) (Int64.repr n) = Int64.repr (Z.shiftr x n).
Proof.
  unfold is_u64; intros. unfold Int64.shru. rewrite !Int64.unsigned_repr by rep_lia. reflexivity.
Qed.
Lemma shl64_repr : forall x n, is_u64 x -> 0 <= n < 64 ->
  Int64.shl (Int64.repr x) (Int64.repr n) = Int64.repr (Z.shiftl x n).
Proof.
  unfold is_u64; intros. unfold Int64.shl. rewrite !Int64.unsigned_repr by rep_lia. reflexivity.
Qed.

(** [z == 0] for a uint64_t. *)
Lemma eq64_zero : forall z, is_u64 z -> Int64.eq (Int64.repr z) (Int64.repr 0) = (z =? 0).
Proof.
  unfold is_u64; intros z Hz. unfold Int64.eq. rewrite !Int64.unsigned_repr by rep_lia.
  destruct (zeq z 0), (Z.eqb_spec z 0); auto; lia.
Qed.

(** [x < y] for two uint64_t. *)
Lemma ltu64_repr : forall x y, is_u64 x -> is_u64 y ->
  Int64.ltu (Int64.repr x) (Int64.repr y) = (x <? y).
Proof.
  unfold is_u64; intros x y Hx Hy. unfold Int64.ltu. rewrite !Int64.unsigned_repr by rep_lia.
  destruct (zlt x y), (Z.ltb_spec x y); auto; lia.
Qed.

(** ** Symbolic execution *)

(** [fwd] for stores into arrays that are written out. *)
Ltac fwdu := forward; norm_upd; norm64.

(** [fwdu] for code with the shifts above. *)
Ltac fwds :=
  forward; norm_upd; norm64;
  repeat first [ rewrite shru64_repr by first [solve_u64 | lia]
               | rewrite shl64_repr by first [solve_u64 | lia] ];
  norm64.

(** Steps over a statement [do { } while (0)], which clightgen translates into a loop with an
    empty body that ends after one iteration. *)
Ltac skip_empty_loop :=
  lazymatch goal with
  | |- semax _ ?P (Ssequence (Sloop Sskip Sbreak) _) _ =>
      forward_loop P break: P; [ entailer! | forward; entailer! | ]
  end.
