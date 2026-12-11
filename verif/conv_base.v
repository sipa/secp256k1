(** Lemmas and tactics for the Verifiable C proofs of the conversion functions, in addition to
    those of base.v. *)
Require Import fv521.base fv521.spec_fe fv521.word_lemmas.

(** ** 64-bit operations in the forms that the symbolic execution leaves them *)

Lemma shl64_repr : forall x n, 0 <= n < 64 ->
  Int64.shl (Int64.repr x) (Int64.repr n) = Int64.repr (Z.shiftl x n).
Proof.
  intros. unfold Int64.shl. rewrite (Int64.unsigned_repr n) by rep_lia.
  apply Int64.eqm_samerepr. rewrite !Z.shiftl_mul_pow2 by lia.
  apply Int64.eqm_mult; [apply Int64.eqm_sym, Int64.eqm_unsigned_repr | apply Int64.eqm_refl].
Qed.

Lemma shru64_repr : forall x n, is_u64 x -> 0 <= n < 64 ->
  Int64.shru (Int64.repr x) (Int64.repr n) = Int64.repr (Z.shiftr x n).
Proof.
  unfold is_u64; intros. unfold Int64.shru.
  rewrite !Int64.unsigned_repr by rep_lia. reflexivity.
Qed.

(** [norm64], and the shifts as an assignment to memory leaves them. *)
Ltac cnorm64 :=
  norm64;
  repeat first
    [ rewrite shl64_repr by lia
    | rewrite shru64_repr by first [solve_u64 | unfold is_u64; lia | lia]
    | rewrite and64_u64 | rewrite or64_u64 | rewrite add64_u64 | rewrite sub64_u64
    | rewrite mul64_u64 ].

(** A 64-bit value is determined by its remainder modulo 2^64. *)
Lemma repr64_of_mod : forall w e, w = e mod 2^64 -> Int64.repr e = Int64.repr w.
Proof. intros; subst. symmetry. apply repr64_mod. Qed.

(** [8 * i / 58] and [8 * i % 58] on int. *)
Lemma divs_repr : forall x y, 0 <= x <= Int.max_signed -> 0 < y <= Int.max_signed ->
  Int.divs (Int.repr x) (Int.repr y) = Int.repr (x / y).
Proof.
  intros. unfold Int.divs. rewrite !Int.signed_repr by rep_lia.
  rewrite Z.quot_div_nonneg by lia. reflexivity.
Qed.

Lemma mods_repr : forall x y, 0 <= x <= Int.max_signed -> 0 < y <= Int.max_signed ->
  Int.mods (Int.repr x) (Int.repr y) = Int.repr (x mod y).
Proof.
  intros. unfold Int.mods. rewrite !Int.signed_repr by rep_lia.
  rewrite Z.rem_mod_nonneg by lia. reflexivity.
Qed.

(** The value that [r[k] = v & 0xFF] stores in an array of unsigned char, for a 64-bit [v]. *)
Lemma byte_store_val : forall v,
  Int.zero_ext 8 (Int.repr (Int64.Z_mod_modulus (Z.land (Int64.Z_mod_modulus v) 255))) =
  Int.repr (v mod 256).
Proof.
  intro v. rewrite !Int64.Z_mod_modulus_eq. change Int64.modulus with (2^64).
  assert (E : Z.land (v mod 2^64) 255 = v mod 256).
  { rewrite (land_ones (v mod 2^64) 8 ltac:(lia) : Z.land (v mod 2^64) 255 = _).
    apply Z.mod_mod_divide. exists (2^56). reflexivity. }
  rewrite E. pose proof (Z.mod_pos_bound v 256 ltac:(lia)).
  rewrite Z.mod_small by lia.
  rewrite Int.zero_ext_and by lia. change (two_p 8 - 1) with 255. rewrite and_repr.
  rewrite (land_ones (v mod 256) 8 ltac:(lia) : Z.land (v mod 256) 255 = _).
  rewrite Z.mod_small by lia. reflexivity.
Qed.

(** The value of [(a[0] > 1) | ((a[0] == 1) & (all == 0xFF))]. *)
Lemma overflow_val : forall b1 b2 b3 : bool,
  Int.or (Int.repr (Z.b2z b1)) (Int.and (Int.repr (Z.b2z b2)) (Int.repr (Z.b2z b3))) =
  Int.repr (Z.b2z (b1 || (b2 && b3))).
Proof. intros [] [] []; apply Int.same_if_eq; vm_compute; reflexivity. Qed.

(** The value of [!overflow]. *)
Lemma b2z_eq_zero : forall b : bool, Int.eq (Int.repr (Z.b2z b)) Int.zero = negb b.
Proof. intros []; reflexivity. Qed.

Lemma zlt_ltb : forall x y, proj_sumbool (zlt x y) = (x <? y).
Proof. intros. destruct (zlt x y); destruct (Z.ltb_spec x y); try lia; reflexivity. Qed.

Lemma zeq_eqb : forall x y, proj_sumbool (zeq x y) = (x =? y).
Proof. intros. destruct (zeq x y); destruct (Z.eqb_spec x y); try lia; reflexivity. Qed.

Lemma int_eq_255 : forall x, 0 <= x <= 255 -> Int.eq (Int.repr x) (Int.repr 255) = (x =? 255).
Proof.
  intros. destruct (Z.eqb_spec x 255) as [->|N].
  - apply Int.eq_true.
  - apply Int.eq_false. intro E. apply N. apply (f_equal Int.unsigned) in E.
    rewrite !Int.unsigned_repr in E by rep_lia. exact E.
Qed.

(** ** Lists *)

Lemma is_u64_Znth : forall l i, Forall is_u64 l -> 0 <= i < Zlength l -> is_u64 (Znth i l).
Proof. intros l i H Hi. rewrite Forall_forall in H. apply H, Znth_In, Hi. Qed.

Lemma is_bytes_Znth : forall bs i, is_bytes bs -> 0 <= i < Zlength bs -> 0 <= Znth i bs < 256.
Proof.
  intros bs i H Hi. unfold is_bytes in H. rewrite Forall_forall in H. apply H, Znth_In, Hi.
Qed.

Lemma fe_mag_Zlength : forall m l, fe_mag m l -> Zlength l = 9.
Proof. intros m l H. destruct_fe_mag H. reflexivity. Qed.

(** Writing the last element of the part of an array that is not written yet. *)
Lemma upd_Znth_fill : forall {A : Type} (d w : A) (k : Z) (l : list A), 0 < k ->
  upd_Znth (k - 1) (Zrepeat d k ++ l) w = Zrepeat d (k - 1) ++ w :: l.
Proof.
  intros A d w k l Hk.
  replace (Zrepeat d k) with (Zrepeat d (k - 1) ++ [d]).
  - rewrite <- app_assoc. apply upd_Znth_char. apply Zlength_Zrepeat. lia.
  - change [d] with (Zrepeat d 1). rewrite Zrepeat_app by lia. f_equal. lia.
Qed.

(** The same for an array of bytes that is filled from its end with the bytes [bs]. *)
Lemma upd_Znth_fill_bytes : forall (bs : list Z) k n,
  0 < k <= n -> Zlength bs = n ->
  upd_Znth (k - 1) (Zrepeat Vundef k ++ map Vint (map Int.repr (sublist k n bs)))
    (Vint (Int.repr (Znth (k - 1) bs))) =
  Zrepeat Vundef (k - 1) ++ map Vint (map Int.repr (sublist (k - 1) n bs)).
Proof.
  intros bs k n Hk Hn. rewrite upd_Znth_fill by lia. f_equal.
  rewrite (sublist_split (k - 1) k n) by lia.
  replace (sublist (k - 1) k bs) with [Znth (k - 1) bs]; [reflexivity|].
  symmetry. replace k with (k - 1 + 1) at 2 by lia. apply sublist_len_1. lia.
Qed.

(** Proves [Forall P [x0; ...]] from hypotheses for the elements. *)
Ltac prove_Forall := repeat (apply Forall_cons; [assumption|]); apply Forall_nil.

(** Range facts for the bytes [lo] to [lo + n - 1] of [bs], and their removal. *)
Ltac pose_ranges bs Hbs lo n :=
  lazymatch n with
  | O => idtac
  | S ?n' => pose proof (is_bytes_Znth bs lo Hbs ltac:(lia));
             let lo' := eval compute in (lo + 1) in pose_ranges bs Hbs lo' n'
  end.

Ltac clear_ranges bs :=
  repeat match goal with H : 0 <= Znth _ bs < 256 |- _ => clear H end.

(** [l] with its element [i] replaced by [v], for a list that is written out. *)
Ltac upd_of i l v :=
  lazymatch l with
  | ?x :: ?l' => lazymatch i with
                 | 0 => constr:(v :: l')
                 | _ => let j := eval compute in (i - 1) in
                        let r := upd_of j l' v in constr:(x :: r)
                 end
  end.

(** Evaluates the updates of lists that are written out. *)
Ltac simpl_upd :=
  repeat match goal with
  | |- context [@upd_Znth ?A ?i (?x :: ?l) ?v] =>
      let r := upd_of i (x :: l) v in change (@upd_Znth A i (x :: l) v) with r
  end.

(** ** Symbolic execution *)

(** A secp521r1_fe that is not initialized, as its 9 limbs. *)
Lemma fe_uninit : forall sh p,
  data_at_ sh t_fe p =
  data_at sh t_fe [Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef] p.
Proof. reflexivity. Qed.

(** A load from an array of bytes: the byte has to be in the range of unsigned char, which
    follows from a hypothesis about its range. *)
Ltac fwd_byte :=
  forward;
  lazymatch goal with
  | |- semax _ _ _ _ => idtac
  | |- _ => entailer!; rep_lia
  end.

(** The statement that is left of VERIFY_CHECK and of SECP256K1_CHECKMEM_CHECK_VERIFY:
    do { } while(0). *)
Ltac do_while0 :=
  lazymatch goal with
  | |- semax _ ?P (Ssequence (Sloop Sskip Sbreak) _) _ =>
      forward_loop P break: P; [ entailer! | forward; entailer! | ]
  end.

(** The side condition of a division or a remainder by 58. *)
Ltac tc_div58 :=
  entailer!;
  match goal with
  | H : _ /\ Int.repr 58 = Int.mone |- _ =>
      let E := fresh in
      destruct H as [_ E]; apply (f_equal Int.unsigned) in E; vm_compute in E; discriminate E
  end.

(** The side condition of a shift of a 64-bit value by a variable. *)
Ltac tc_shift64 := entailer!; change (Int.unsigned Int64.iwordsize') with 64; lia.
