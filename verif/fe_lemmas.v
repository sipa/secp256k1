(** Lemmas about the representation of field elements in memory. *)
Require Import fv521.base fv521.spec_fe.

(** The address of the array of limbs of the secp521r1_fe at [p]. *)
Definition fe_limbs_ptr (p : val) : val := field_address t_fe [StructField _n] p.

Lemma fe_at_limbs : forall sh l p,
  fe_at sh l p = data_at sh (tarray tulong 9) (u64s l) (fe_limbs_ptr p).
Proof.
  intros. unfold fe_at, fe_limbs_ptr.
  unfold_data_at (data_at sh t_fe _ p). rewrite field_at_data_at. reflexivity.
Qed.

Lemma fe_uninit_limbs : forall sh p,
  data_at_ sh t_fe p = data_at_ sh (tarray tulong 9) (fe_limbs_ptr p).
Proof.
  intros. unfold fe_limbs_ptr. unfold data_at_, field_at_.
  unfold_data_at (field_at sh t_fe [] _ p). rewrite field_at_data_at. reflexivity.
Qed.

Lemma fe_limbs_ptr_eq : forall p, field_compatible t_fe [] p -> fe_limbs_ptr p = p.
Proof.
  intros p FC. unfold fe_limbs_ptr. rewrite field_address_offset by auto with field_compatible.
  simpl. apply isptr_offset_val_zero. destruct FC as [? _]. assumption.
Qed.

(** A field element as its array of limbs, for the calls of the functions that take a pointer to
    the limbs. *)
Lemma fe_at_array : forall sh l p, field_compatible t_fe [] p ->
  fe_at sh l p = data_at sh (tarray tulong 9) (u64s l) p.
Proof. intros. rewrite fe_at_limbs, fe_limbs_ptr_eq by assumption. reflexivity. Qed.

Lemma fe_uninit_array : forall sh p, field_compatible t_fe [] p ->
  data_at_ sh t_fe p = data_at_ sh (tarray tulong 9) p.
Proof. intros. rewrite fe_uninit_limbs, fe_limbs_ptr_eq by assumption. reflexivity. Qed.

(** Introducing and eliminating [fe_rep]. *)
Lemma fe_rep_intro : forall sh m (n : bool) x l p,
  fe_mag m l -> (n = true -> fe_norm l) -> feq (feval l) x ->
  fe_at sh l p |-- fe_rep sh m n x p.
Proof. intros. unfold fe_rep. Exists l. entailer!. Qed.

(** A field element also has every larger magnitude. *)
Lemma fe_rep_weaken : forall sh m m' (n : bool) x p,
  m <= m' <= 32 -> fe_rep sh m n x p |-- fe_rep sh m' n x p.
Proof.
  intros. unfold fe_rep. Intros l. Exists l. entailer!.
  eapply fe_mag_mono; eauto.
Qed.

(** The value only matters modulo p. *)
Lemma fe_rep_feq : forall sh m (n : bool) x y p,
  feq x y -> fe_rep sh m n x p |-- fe_rep sh m n y p.
Proof.
  intros. unfold fe_rep. Intros l. Exists l. entailer!.
  all: try (etransitivity; eassumption).
Qed.

Lemma fe_rep_not_normalized : forall sh m (n : bool) x p,
  fe_rep sh m n x p |-- fe_rep sh m false x p.
Proof. intros. unfold fe_rep. Intros l. Exists l. entailer!. Qed.

Lemma fe_rep_valid_pointer : forall sh m n x p,
  sepalg.nonidentity sh -> fe_rep sh m n x p |-- valid_pointer p.
Proof. intros. unfold fe_rep, fe_at. Intros l. auto with valid_pointer. Qed.
#[export] Hint Resolve fe_rep_valid_pointer : valid_pointer.

Lemma fe_rep_local_facts : forall sh m n x p,
  fe_rep sh m n x p |-- !! (isptr p /\ 0 <= m <= 32).
Proof.
  intros. unfold fe_rep, fe_at. Intros l. entailer!. destruct H as [? _]. assumption.
Qed.
#[export] Hint Resolve fe_rep_local_facts : saturate_local.
