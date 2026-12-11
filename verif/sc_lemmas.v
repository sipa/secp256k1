(** Lemmas about the representation of scalars in memory, and about the constants of the
    scalar code. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_scalar.

(** ** Lists of limbs *)

Lemma sc_limbs_Zlength : forall x, Zlength (sc_limbs x) = 9.
Proof. intro. rewrite Zlength_correct, sc_limbs_length. reflexivity. Qed.

Lemma sc_limbs_is_u64 : forall x, Forall is_u64 (sc_limbs x).
Proof. intro. exact (sc_limbs_range x). Qed.

Lemma limbs_of_Zlength : forall k x, Zlength (limbs_of k x) = Z.of_nat k.
Proof. intros. rewrite Zlength_correct, limbs_of_length. reflexivity. Qed.

Lemma limbs_of_is_u64 : forall k x, Forall is_u64 (limbs_of k x).
Proof. intros. exact (limbs_of_range k x). Qed.

(** Limb [i] of [x]. *)
Lemma Znth_limbs_of : forall k x i, 0 <= i < Z.of_nat k ->
  Znth i (limbs_of k x) = (x / 2^(64 * i)) mod 2^64.
Proof.
  intros k x i Hi. rewrite <- nth_Znth by (rewrite limbs_of_Zlength; lia).
  rewrite limbs_of_nth by lia. rewrite Z2Nat.id by lia. reflexivity.
Qed.

Lemma Znth_sc_limbs : forall x i, 0 <= i < 9 ->
  Znth i (sc_limbs x) = (x / 2^(64 * i)) mod 2^64.
Proof. intros. unfold sc_limbs. apply Znth_limbs_of. simpl. lia. Qed.

(** The limbs of the value of nine limbs are these limbs. *)
Lemma sc_limbs_limbs_val_Z : forall l, Zlength l = 9 -> Forall is_u64 l ->
  sc_limbs (limbs_val l) = l.
Proof.
  intros l Hlen Hl. apply sc_limbs_limbs_val; [|exact Hl].
  rewrite Zlength_correct in Hlen. lia.
Qed.

Lemma limbs_val_range_Z : forall l, Forall is_u64 l -> 0 <= limbs_val l < 2^(64 * Zlength l).
Proof. intros l Hl. rewrite Zlength_correct. apply limbs_val_range. exact Hl. Qed.

Lemma limbs_val_app_Z : forall l1 l2,
  limbs_val (l1 ++ l2) = limbs_val l1 + 2^(64 * Zlength l1) * limbs_val l2.
Proof. intros. rewrite Zlength_correct. apply limbs_val_app. Qed.

(** ** A scalar as its array of limbs *)

(** The address of the array of limbs of the secp521r1_scalar at [p]. *)
Definition sc_limbs_ptr (p : val) : val := field_address t_scalar [StructField _d] p.

Lemma sc_at_limbs : forall sh l p,
  sc_at sh l p = data_at sh (tarray tulong 9) (u64s l) (sc_limbs_ptr p).
Proof.
  intros. unfold sc_at, sc_limbs_ptr.
  unfold_data_at (data_at sh t_scalar _ p). rewrite field_at_data_at. reflexivity.
Qed.

Lemma sc_uninit_limbs : forall sh p,
  data_at_ sh t_scalar p = data_at_ sh (tarray tulong 9) (sc_limbs_ptr p).
Proof.
  intros. unfold sc_limbs_ptr. unfold data_at_, field_at_.
  unfold_data_at (field_at sh t_scalar [] _ p). rewrite field_at_data_at. reflexivity.
Qed.

Lemma sc_limbs_ptr_eq : forall p, field_compatible t_scalar [] p -> sc_limbs_ptr p = p.
Proof.
  intros p FC. unfold sc_limbs_ptr. rewrite field_address_offset by auto with field_compatible.
  simpl. apply isptr_offset_val_zero. destruct FC as [? _]. assumption.
Qed.

(** For the calls of the functions that take a pointer to the limbs. *)
Lemma sc_at_array : forall sh l p, field_compatible t_scalar [] p ->
  sc_at sh l p = data_at sh (tarray tulong 9) (u64s l) p.
Proof. intros. rewrite sc_at_limbs, sc_limbs_ptr_eq by assumption. reflexivity. Qed.

Lemma sc_uninit_array : forall sh p, field_compatible t_scalar [] p ->
  data_at_ sh t_scalar p = data_at_ sh (tarray tulong 9) p.
Proof. intros. rewrite sc_uninit_limbs, sc_limbs_ptr_eq by assumption. reflexivity. Qed.

Lemma sc_at_data_at_ : forall sh l p, sc_at sh l p |-- data_at_ sh t_scalar p.
Proof. intros. unfold sc_at. apply data_at_data_at_. Qed.

Lemma sc_at_local_facts : forall sh l p,
  sc_at sh l p |-- !! (field_compatible t_scalar [] p).
Proof. intros. unfold sc_at. entailer!. Qed.
#[export] Hint Resolve sc_at_local_facts : saturate_local.

Lemma sc_at_valid_pointer : forall sh l p,
  sepalg.nonidentity sh -> sc_at sh l p |-- valid_pointer p.
Proof. intros. unfold sc_at. auto with valid_pointer. Qed.
#[export] Hint Resolve sc_at_valid_pointer : valid_pointer.

(** ** Introducing and eliminating [scalar_rep] *)

Lemma scalar_rep_intro : forall sh l x p,
  Zlength l = 9 -> Forall is_u64 l -> limbs_val l = x -> 0 <= x < n521 ->
  sc_at sh l p |-- scalar_rep sh x p.
Proof.
  intros sh l x p Hlen Hl Hv Hx. unfold scalar_rep.
  rewrite <- Hv, sc_limbs_limbs_val_Z by assumption. rewrite Hv. entailer!.
Qed.

Lemma scalar_rep_sc_at : forall sh x p,
  scalar_rep sh x p |-- !! (0 <= x < n521) && sc_at sh (sc_limbs x) p.
Proof. intros. unfold scalar_rep. apply derives_refl. Qed.

(** The value of the limbs of a scalar. *)
Lemma limbs_val_scalar : forall x, 0 <= x < n521 -> limbs_val (sc_limbs x) = x.
Proof.
  intros x Hx. apply limbs_val_sc_limbs. pose proof n521_range.
  assert (2^521 < 2^576) by reflexivity. lia.
Qed.

Lemma scalar_rep_data_at_ : forall sh x p, scalar_rep sh x p |-- data_at_ sh t_scalar p.
Proof. intros. unfold scalar_rep. Intros. apply sc_at_data_at_. Qed.

Lemma scalar_rep_local_facts : forall sh x p,
  scalar_rep sh x p |-- !! (field_compatible t_scalar [] p /\ 0 <= x < n521).
Proof. intros. unfold scalar_rep. entailer!. Qed.
#[export] Hint Resolve scalar_rep_local_facts : saturate_local.

Lemma scalar_rep_valid_pointer : forall sh x p,
  sepalg.nonidentity sh -> scalar_rep sh x p |-- valid_pointer p.
Proof. intros. unfold scalar_rep. Intros. auto with valid_pointer. Qed.
#[export] Hint Resolve scalar_rep_valid_pointer : valid_pointer.

(** ** The constants *)

Lemma sc_order_limbs_val : limbs_val sc_order_limbs = n521.
Proof. reflexivity. Qed.
Lemma sc_order_c_limbs_val : limbs_val sc_order_c_limbs = sc_c.
Proof. reflexivity. Qed.
Lemma sc_order_half_limbs_val : limbs_val sc_order_half_limbs = n521 / 2.
Proof. reflexivity. Qed.

Lemma sc_order_limbs_is_u64 : Forall is_u64 sc_order_limbs.
Proof. rewrite sc_order_limbs_eq. apply sc_limbs_is_u64. Qed.
Lemma sc_order_c_limbs_is_u64 : Forall is_u64 sc_order_c_limbs.
Proof. rewrite sc_order_c_limbs_eq. apply limbs_of_is_u64. Qed.
Lemma sc_order_half_limbs_is_u64 : Forall is_u64 sc_order_half_limbs.
Proof. rewrite sc_order_half_limbs_eq. apply sc_limbs_is_u64. Qed.
