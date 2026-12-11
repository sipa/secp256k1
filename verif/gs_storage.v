(** A stored group element (secp521r1_ge_storage) as its members. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group.

Lemma ges_addr_x : forall p, field_compatible t_ge_storage [] p ->
  field_address t_ge_storage [StructField _x] p = offset_val 0 p.
Proof. intros. rewrite field_address_offset by auto with field_compatible. reflexivity. Qed.

Lemma ges_addr_y : forall p, field_compatible t_ge_storage [] p ->
  field_address t_ge_storage [StructField _y] p = offset_val 72 p.
Proof. intros. rewrite field_address_offset by auto with field_compatible. reflexivity. Qed.

Lemma ges_data_split : forall sh (xl yl : list val) p,
  field_compatible t_ge_storage [] p ->
  data_at sh t_ge_storage (xl, yl) p =
  (data_at sh t_fe_storage xl (offset_val 0 p) * data_at sh t_fe_storage yl (offset_val 72 p))%logic.
Proof.
  intros.
  unfold_data_at (data_at sh t_ge_storage _ p).
  rewrite (field_at_data_at sh t_ge_storage [StructField _x]).
  rewrite (field_at_data_at sh t_ge_storage [StructField _y]).
  rewrite ges_addr_x, ges_addr_y by assumption.
  reflexivity.
Qed.

(** The struct has no padding: two members that are where they have to be make up the struct. *)
Lemma ges_field_compatible : forall p,
  field_compatible t_fe_storage [] (offset_val 0 p) ->
  field_compatible t_fe_storage [] (offset_val 72 p) ->
  field_compatible t_ge_storage [] p.
Proof.
  intros p (Hp & _ & Hs1 & Ha1 & _) (_ & _ & Hs2 & Ha2 & _).
  destruct p; try contradiction.
  unfold offset_val, size_compatible, align_compatible in *.
  rewrite Ptrofs.add_zero in *.
  change (sizeof t_fe_storage) with 72 in *.
  assert (Hi : Ptrofs.unsigned (Ptrofs.add i (Ptrofs.repr 72)) = Ptrofs.unsigned i + 72).
  { unfold Ptrofs.add. rewrite (Ptrofs.unsigned_repr 72) by rep_lia.
    apply Ptrofs.unsigned_repr. pose proof (Ptrofs.unsigned_range i). rep_lia. }
  rewrite Hi in *.
  repeat split; auto.
  - unfold size_compatible. change (sizeof t_ge_storage) with 144. lia.
  - unfold align_compatible. eapply align_compatible_rec_Tstruct; [reflexivity | reflexivity | ].
    intros i0 t0 z0 Ht Hz.
    cbn in Ht. simpl co_members in Hz.
    destruct (ident_eq i0 _x) as [-> | _]; [ | destruct (ident_eq i0 _y) as [-> | _]].
    + assert (Hz' : Ctypes.field_offset cenv_cs _x
                      [Member_plain _x t_fe_storage; Member_plain _y t_fe_storage] =
                    Errors.OK (0, Full)) by reflexivity.
      unfold t_fe_storage in Hz'. rewrite Hz' in Hz.
      inversion Ht. inversion Hz. subst. rewrite Z.add_0_r. exact Ha1.
    + assert (Hz' : Ctypes.field_offset cenv_cs _y
                      [Member_plain _x t_fe_storage; Member_plain _y t_fe_storage] =
                    Errors.OK (72, Full)) by reflexivity.
      unfold t_fe_storage in Hz'. rewrite Hz' in Hz.
      inversion Ht. inversion Hz. subst. exact Ha2.
    + discriminate.
Qed.

(** An uninitialized stored group element, as its members. *)
Lemma ge_storage_uninit_eq : forall sh p,
  data_at_ sh t_ge_storage p = ge_storage_uninit sh p.
Proof.
  intros.
  change (data_at_ sh t_ge_storage p) with
    (data_at sh t_ge_storage (default_val t_fe_storage, default_val t_fe_storage) p).
  apply pred_ext.
  - assert_PROP (field_compatible t_ge_storage [] p) by entailer!.
    rewrite ges_data_split by assumption. apply derives_refl.
  - unfold ge_storage_uninit.
    assert_PROP (field_compatible t_ge_storage [] p).
    { entailer!. apply ges_field_compatible; assumption. }
    rewrite ges_data_split by assumption. apply derives_refl.
Qed.

Lemma fe_storage_rep_forget : forall sh x p,
  fe_storage_rep sh x p |-- data_at_ sh t_fe_storage p.
Proof. intros. unfold fe_storage_rep. Intros w. cancel. Qed.

Lemma ge_storage_rep_forget : forall sh x y p,
  ge_storage_rep sh x y p |-- data_at_ sh t_ge_storage p.
Proof.
  intros. rewrite ge_storage_uninit_eq. unfold ge_storage_rep, ge_storage_uninit.
  sep_apply (fe_storage_rep_forget sh x (offset_val 0 p)).
  sep_apply (fe_storage_rep_forget sh y (offset_val 72 p)).
  cancel.
Qed.

Lemma ge_storage_rep_local_facts : forall sh x y p,
  ge_storage_rep sh x y p |-- !! isptr p.
Proof.
  intros. unfold ge_storage_rep, fe_storage_rep. Intros w w'. entailer!.
Qed.
