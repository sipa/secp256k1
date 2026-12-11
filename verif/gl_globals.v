(** The initial memory of the read-only global constants of the C code gives the predicates
    that the specifications take as preconditions: [fe_one_rep] (and [fe_one_at]),
    [fe_const_b_rep] (and [fe_const_b_at]) and [modinfo_fe_at] for the field,
    [sc_order_at], [sc_order_c_at] and [sc_order_half_at] for the scalars, and
    [ctz64_table_at] for the table of secp256k1_ctz64_var_debruijn.

    The tables secp521r1_pre_g and secp521r1_pre_g_261 are declared extern in this translation
    unit, without an initializer: the initial memory of this program says nothing about them,
    and [pre_g_at] and [pre_g_261_at] are not among the predicates here (pre_g_table.v is
    about the translation unit that has the tables).

    Verifiable C describes the initial memory of a global variable [(i, v)] as
    [globvar2pred gv (i, v)], and the precondition of main contains
    [globvars2pred gv (prog_vars prog)], the separating conjunction over all of them. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group.
Require Import fv521.Sc fv521.spec_scalar fv521.sc_lemmas.
Require VST.floyd.VSU.

Local Open Scope logic.

(** ** Initializers that are lists of 64-bit integers *)

Lemma mapsto_tlong_sign : forall sh s,
  mapsto sh (Tlong Unsigned noattr) = mapsto sh (Tlong s noattr).
Proof. intros. destruct s; [|reflexivity]. extensionality v1 v2. reflexivity. Qed.

(** A list of [Init_int64] at an address that is aligned to 8 is an array of [int64_t] or
    [uint64_t]. *)
Lemma init_int64_array : forall gv sh s b xs i,
  (8 | Ptrofs.unsigned i) ->
  Ptrofs.unsigned i + 8 * Zlength xs < Ptrofs.modulus ->
  init_data_list2pred gv (map Init_int64 xs) sh (Vptr b i)
  |-- data_at sh (tarray (Tlong s noattr) (Zlength xs)) (map Vlong xs) (Vptr b i).
Proof.
  induction xs; intros i Hi Hxs; simpl.
  - rewrite data_at_zero_array_eq; auto; reflexivity.
  - replace (8 * Zlength (a :: xs))%Z with (8 + (8 * Zlength xs)) in Hxs by list_solve.
    rewrite (mapsto_tlong_sign sh s).
    specialize (Zlength_nonneg xs); intros L.
    unfold Ptrofs.add. rewrite ! Ptrofs.unsigned_repr; try rep_lia.
    rewrite (split2_data_at_Tarray sh (Tlong s noattr) (Zlength (a :: xs)) 1
            (Vlong a :: map Vlong xs) (Vlong a :: map Vlong xs)
            (sublist 0 1 (Vlong a :: map Vlong xs))
            (sublist 1 (Zlength (a :: xs)) (Vlong a :: map Vlong xs)) (Vptr b i)); try list_solve.
    apply sepcon_derives.
    + rewrite (data_at_singleton_array_eq sh (Tlong s noattr) (Vlong a)) by trivial.
      erewrite mapsto_data_at'; auto; trivial.
      red; simpl; intuition auto with *.
      econstructor. reflexivity. simpl; trivial.
    + eapply derives_trans. apply IHxs; clear IHxs.
      * rewrite ! Ptrofs.unsigned_repr; try rep_lia.
        apply Z.divide_add_r; [ trivial | apply Z.divide_refl].
      * rewrite ! Ptrofs.unsigned_repr; rep_lia.
      * rewrite Zlength_cons.
        replace (Z.succ (Zlength xs) - 1) with (Zlength xs) by lia.
        apply derives_refl'. f_equal. list_solve.
        unfold field_address0. rewrite if_true; simpl; trivial.
        red; intuition auto with *.
        -- reflexivity.
        -- red. rewrite sizeof_Tarray, Z.max_r. simpl sizeof; rep_lia. list_solve.
        -- eapply align_compatible_rec_Tarray; intros.
           econstructor. reflexivity.
           apply Z.divide_add_r; [ trivial | exists i0; rewrite Z.mul_comm; reflexivity].
Qed.

(** A global variable is at offset 0 of its block, so it is aligned and fits. *)
Lemma headptr_fe_compatible : forall p, headptr p -> field_compatible t_fe [] p.
Proof.
  intros. apply headptr_field_compatible; auto.
  - exact I.
  - reflexivity.
  - apply la_env_cs_sound; reflexivity.
Qed.

Lemma headptr_modinfo_compatible : forall p, headptr p -> field_compatible t_modinfo [] p.
Proof.
  intros. apply headptr_field_compatible; auto.
  - exact I.
  - reflexivity.
  - apply la_env_cs_sound; reflexivity.
Qed.

(** A read-only global variable of type secp521r1_fe that is initialized with the limbs [l]. *)
Lemma fe_init_at : forall gv i v l,
  headptr (gv i) ->
  gvar_volatile v = false -> gvar_readonly v = true ->
  gvar_init v = map Init_int64 (map Int64.repr l) -> Zlength l = 9 ->
  globvar2pred gv (i, v) |-- fe_at Ers l (gv i).
Proof.
  intros gv i v l Hp Hvol Hro Hinit Hlen.
  unfold globvar2pred. cbn [fst snd]. rewrite Hvol, Hro, Hinit.
  rewrite fe_at_array by (apply headptr_fe_compatible; assumption).
  destruct Hp as [b ->].
  eapply derives_trans; [apply (init_int64_array gv _ Unsigned)|].
  - rewrite Ptrofs.unsigned_zero. apply Z.divide_0_r.
  - rewrite Ptrofs.unsigned_zero, Zlength_map, Hlen. reflexivity.
  - rewrite Zlength_map, Hlen. apply derives_refl.
Qed.

Lemma fe_one_init_at : forall gv, headptr (gv _secp521r1_fe_one) ->
  globvar2pred gv (_secp521r1_fe_one, v_secp521r1_fe_one) |-- fe_one_at gv.
Proof. intros. apply fe_init_at; auto. Qed.

Lemma fe_const_b_init_at : forall gv, headptr (gv _secp521r1_fe_const_b) ->
  globvar2pred gv (_secp521r1_fe_const_b, v_secp521r1_fe_const_b) |-- fe_const_b_at gv.
Proof. intros. apply fe_init_at; auto. Qed.

Lemma fe_one_init_rep : forall gv, headptr (gv _secp521r1_fe_one) ->
  globvar2pred gv (_secp521r1_fe_one, v_secp521r1_fe_one) |-- fe_one_rep gv.
Proof.
  intros. eapply derives_trans; [apply fe_one_init_at; assumption | apply fe_one_at_rep].
Qed.

Lemma fe_const_b_init_rep : forall gv, headptr (gv _secp521r1_fe_const_b) ->
  globvar2pred gv (_secp521r1_fe_const_b, v_secp521r1_fe_const_b) |-- fe_const_b_rep gv.
Proof.
  intros. eapply derives_trans; [apply fe_const_b_init_at; assumption | apply fe_const_b_at_rep].
Qed.

(** A read-only global array of [n] uint64_t that is initialized with [l]. *)
Lemma u64_array_init_at : forall gv i v l n,
  headptr (gv i) ->
  gvar_volatile v = false -> gvar_readonly v = true ->
  gvar_init v = map Init_int64 (map Int64.repr l) -> Zlength l = n ->
  8 * n < Ptrofs.modulus ->
  globvar2pred gv (i, v) |-- data_at Ers (tarray tulong n) (u64s l) (gv i).
Proof.
  intros gv i v l n Hp Hvol Hro Hinit Hlen Hn.
  unfold globvar2pred. cbn [fst snd]. rewrite Hvol, Hro, Hinit.
  destruct Hp as [b ->].
  eapply derives_trans; [apply (init_int64_array gv _ Unsigned)|].
  - rewrite Ptrofs.unsigned_zero. apply Z.divide_0_r.
  - rewrite Ptrofs.unsigned_zero, Zlength_map, Hlen. lia.
  - rewrite Zlength_map, Hlen. apply derives_refl.
Qed.

(** clightgen writes a 64-bit constant of 2^63 or more as the negative number that is
    congruent to it modulo 2^64. *)
Lemma repr64_mod : forall x y,
  x mod Int64.modulus = y mod Int64.modulus -> Int64.repr x = Int64.repr y.
Proof.
  intros x y H. apply Int64.eqm_samerepr. unfold Int64.eqm.
  eapply Zbits.eqmod_trans; [apply Zbits.eqmod_mod; reflexivity |].
  rewrite H. apply Zbits.eqmod_sym. apply Zbits.eqmod_mod. reflexivity.
Qed.

Ltac init64_eq :=
  cbn [gvar_init map];
  repeat (apply f_equal2; [apply f_equal; apply repr64_mod; reflexivity |]);
  reflexivity.

Lemma sc_order_init : forall gv, headptr (gv _secp521r1_scalar_order) ->
  globvar2pred gv (_secp521r1_scalar_order, v_secp521r1_scalar_order) |-- sc_order_at gv.
Proof.
  intros. apply u64_array_init_at; auto; try reflexivity.
  unfold v_secp521r1_scalar_order, sc_order_limbs. init64_eq.
Qed.

Lemma sc_order_c_init : forall gv, headptr (gv _secp521r1_scalar_order_c) ->
  globvar2pred gv (_secp521r1_scalar_order_c, v_secp521r1_scalar_order_c) |-- sc_order_c_at gv.
Proof.
  intros. apply u64_array_init_at; auto; try reflexivity.
  unfold v_secp521r1_scalar_order_c, sc_order_c_limbs. init64_eq.
Qed.

Lemma sc_order_half_init : forall gv, headptr (gv _secp521r1_scalar_order_half) ->
  globvar2pred gv (_secp521r1_scalar_order_half, v_secp521r1_scalar_order_half)
  |-- sc_order_half_at gv.
Proof.
  intros. apply u64_array_init_at; auto; try reflexivity.
  unfold v_secp521r1_scalar_order_half, sc_order_half_limbs. init64_eq.
Qed.

(** ** The constant of the modular inverse *)

(** secp521r1_const_modinfo_fe is initialized with nine words for the member modulus and
    one for the member modulus_inv62. *)
Lemma init_data_list2pred_app : forall gv sh b l1 l2 i,
  init_data_list2pred gv (l1 ++ l2) sh (Vptr b i) =
  init_data_list2pred gv l1 sh (Vptr b i) *
  init_data_list2pred gv l2 sh (offset_val (init_data_list_size l1) (Vptr b i)).
Proof.
  induction l1; intros; simpl.
  - rewrite emp_sepcon, Ptrofs.add_zero. reflexivity.
  - rewrite IHl1, sepcon_assoc. simpl. rewrite Ptrofs.add_assoc, ptrofs_add_repr. reflexivity.
Qed.

Lemma modinfo_fe_init : forall gv, headptr (gv _secp521r1_const_modinfo_fe) ->
  globvar2pred gv (_secp521r1_const_modinfo_fe, v_secp521r1_const_modinfo_fe)
  |-- modinfo_fe_at gv.
Proof.
  intros gv Hp. pose proof (headptr_modinfo_compatible _ Hp) as FC.
  unfold globvar2pred, modinfo_fe_at. cbn [fst snd].
  change (gvar_volatile v_secp521r1_const_modinfo_fe) with false. cbv iota.
  change (gvar_init v_secp521r1_const_modinfo_fe) with
    (map Init_int64 (map Int64.repr [-1; 0; 0; 0; 0; 0; 0; 0; 33554432]) ++
     [Init_int64 (Int64.repr 4611686018427387903)]).
  change (readonly2share (gvar_readonly v_secp521r1_const_modinfo_fe)) with Ers.
  unfold_data_at (data_at Ers t_modinfo _ _).
  unfold_data_at (field_at _ _ [StructField _modulus] _ _).
  rewrite field_at_data_at.
  assert (FC1 : field_compatible t_modinfo [StructField _v; StructField _modulus]
                  (gv _secp521r1_const_modinfo_fe)) by auto with field_compatible.
  assert (FC2 : field_compatible t_modinfo [StructField _modulus_inv62]
                  (gv _secp521r1_const_modinfo_fe)) by auto with field_compatible.
  erewrite <- (mapsto_field_at Ers t_modinfo [StructField _modulus_inv62])
    by (try apply JMeq_refl; auto).
  rewrite !field_address_offset by assumption.
  change (nested_field_type t_modinfo [StructField _v; StructField _modulus])
    with (tarray tlong 9).
  change (nested_field_type t_modinfo [StructField _modulus_inv62]) with tulong.
  change (nested_field_offset t_modinfo [StructField _v; StructField _modulus]) with 0.
  change (nested_field_offset t_modinfo [StructField _modulus_inv62]) with 72.
  destruct Hp as [b ->].
  rewrite init_data_list2pred_app.
  apply sepcon_derives.
  - rewrite isptr_offset_val_zero by exact I.
    apply (init_int64_array gv Ers Signed b
             (map Int64.repr [-1; 0; 0; 0; 0; 0; 0; 0; 33554432]) Ptrofs.zero).
    + rewrite Ptrofs.unsigned_zero. apply Z.divide_0_r.
    + reflexivity.
  - change (init_data_list_size
              (map Init_int64 (map Int64.repr [-1; 0; 0; 0; 0; 0; 0; 0; 33554432]))) with 72.
    cbn [init_data_list2pred init_data2pred]. rewrite sepcon_emp. apply derives_refl.
Qed.

(** ** The table of secp256k1_ctz64_var_debruijn *)

(** A list of [Init_int8] is an array of unsigned char. *)
Lemma init_int8_array : forall gv sh b xs i,
  Ptrofs.unsigned i + Zlength xs < Ptrofs.modulus ->
  init_data_list2pred gv (map Init_int8 xs) sh (Vptr b i)
  |-- data_at sh (tarray tuchar (Zlength xs)) (map Vint (map (Int.zero_ext 8) xs)) (Vptr b i).
Proof.
  induction xs; intros i Hxs; simpl.
  - rewrite data_at_zero_array_eq; auto; first [reflexivity | apply derives_refl].
  - replace (Zlength (a :: xs)) with (1 + Zlength xs) in Hxs by list_solve.
    specialize (Zlength_nonneg xs); intros L.
    unfold Ptrofs.add. rewrite ! Ptrofs.unsigned_repr; try rep_lia.
    set (v := Vint (Int.zero_ext 8 a)). set (vs := map Vint (map (Int.zero_ext 8) xs)).
    rewrite (split2_data_at_Tarray sh tuchar (Zlength (a :: xs)) 1
            (v :: vs) (v :: vs) (sublist 0 1 (v :: vs))
            (sublist 1 (Zlength (a :: xs)) (v :: vs)) (Vptr b i));
      try (subst v vs; list_solve).
    apply sepcon_derives.
    + rewrite (data_at_singleton_array_eq sh tuchar v) by trivial.
      erewrite mapsto_data_at'; auto; trivial.
      * apply derives_refl.
      * red; simpl; intuition auto with *.
        econstructor. reflexivity. apply Z.divide_1_l.
    + eapply derives_trans. apply IHxs; clear IHxs.
      * rewrite ! Ptrofs.unsigned_repr; rep_lia.
      * rewrite Zlength_cons.
        replace (Z.succ (Zlength xs) - 1) with (Zlength xs) by lia.
        apply derives_refl'. f_equal. subst v vs; list_solve.
        unfold field_address0. rewrite if_true; simpl; trivial.
        red; intuition auto with *.
        -- reflexivity.
        -- red. rewrite sizeof_Tarray, Z.max_r. simpl sizeof; rep_lia. list_solve.
        -- eapply align_compatible_rec_Tarray; intros.
           econstructor. reflexivity. apply Z.divide_1_l.
Qed.

Lemma ctz64_table_init : forall gv, headptr (gv _debruijn) ->
  globvar2pred gv (_debruijn, v_debruijn) |-- ctz64_table_at gv.
Proof.
  intros gv [b Hb]. unfold globvar2pred, ctz64_table_at. cbn [fst snd]. rewrite Hb.
  change (gvar_volatile v_debruijn) with false. cbv iota.
  change (gvar_init v_debruijn) with (map Init_int8 (map Int.repr ctz64_table)).
  change (readonly2share (gvar_readonly v_debruijn)) with Ers.
  eapply derives_trans; [apply (init_int8_array gv); reflexivity|].
  apply derives_refl.
Qed.

(** ** All global variables of the program *)

(** The global variables of the program, in its order: the list of the pairs
    [(_name, v_name)] of generated/fe_ge.v, computed from the definitions of the program. *)
Definition prog_var_list : list (ident * globvar type) :=
  ltac:(let l := eval cbv beta iota zeta delta [prog_vars' global_definitions]
                 in (prog_vars' global_definitions) in
        exact l).

Lemma prog_vars_eq : prog_vars prog = prog_var_list.
Proof. unfold prog_vars, prog. rewrite prog_defs_Clight_mkprogram. reflexivity. Qed.

(** An initialized global variable has an address. *)
Lemma globvar2pred_headptr' : forall gv i v,
  Component.globals_ok gv -> gvar_init v <> nil -> gvar_volatile v = false ->
  globvar2pred gv (i, v) |-- !! headptr (gv i) && globvar2pred gv (i, v).
Proof.
  intros. apply andp_right; [apply VSU.globvar2pred_headptr; assumption | apply derives_refl].
Qed.

(** The constants of the scalar code together. *)
Definition sc_consts (gv : globals) : mpred :=
  sc_order_at gv * sc_order_c_at gv * sc_order_half_at gv.

(** The initial memory of the program gives the constants. [globals_ok gv] says that every
    [gv i] is the address of a global variable (offset 0 of a block) or undefined. *)
Lemma globals_init : forall gv, Component.globals_ok gv ->
  globvars2pred gv (prog_vars prog)
  |-- fe_one_rep gv * fe_const_b_rep gv * modinfo_fe_at gv * sc_consts gv *
      ctz64_table_at gv * TT.
Proof.
  intros gv Hgv. rewrite prog_vars_eq. unfold prog_var_list, globvars2pred.
  cbn [map fold_right].
  sep_apply (globvar2pred_headptr' gv _secp521r1_fe_one v_secp521r1_fe_one Hgv
               ltac:(discriminate) eq_refl).
  sep_apply (globvar2pred_headptr' gv _secp521r1_const_modinfo_fe v_secp521r1_const_modinfo_fe
               Hgv ltac:(discriminate) eq_refl).
  sep_apply (globvar2pred_headptr' gv _secp521r1_fe_const_b v_secp521r1_fe_const_b Hgv
               ltac:(discriminate) eq_refl).
  sep_apply (globvar2pred_headptr' gv _secp521r1_scalar_order v_secp521r1_scalar_order Hgv
               ltac:(discriminate) eq_refl).
  sep_apply (globvar2pred_headptr' gv _secp521r1_scalar_order_c v_secp521r1_scalar_order_c Hgv
               ltac:(discriminate) eq_refl).
  sep_apply (globvar2pred_headptr' gv _secp521r1_scalar_order_half
               v_secp521r1_scalar_order_half Hgv ltac:(discriminate) eq_refl).
  sep_apply (globvar2pred_headptr' gv _debruijn v_debruijn Hgv ltac:(discriminate) eq_refl).
  Intros.
  sep_apply fe_one_init_rep. sep_apply fe_const_b_init_rep. sep_apply modinfo_fe_init.
  sep_apply sc_order_init. sep_apply sc_order_c_init. sep_apply sc_order_half_init.
  sep_apply ctz64_table_init.
  unfold sc_consts. cancel.
Qed.

(** The same from the precondition of main. *)
Lemma main_pre_globals : forall {Z : Type} (ora : Z) gv gargs,
  main_pre prog ora gv gargs
  |-- fe_one_rep gv * fe_const_b_rep gv * modinfo_fe_at gv * sc_consts gv *
      ctz64_table_at gv * TT.
Proof.
  intros. unfold main_pre. Intros. subst gv.
  sep_apply (globals_init (initialize.genviron2globals (fst gargs))
               (VSU.globals_ok_genviron2globals _)).
  cancel.
Qed.

(** The same in the form that [start_function] gives the precondition of main before it
    expands the global variables. *)
Lemma main_pre_old_globals : forall {Z : Type} (ora : Z) gv,
  main_pre_old prog ora gv
  |-- PROP () LOCAL (gvars gv)
      SEP (has_ext ora; fe_one_rep gv; fe_const_b_rep gv; modinfo_fe_at gv; sc_consts gv;
           ctz64_table_at gv; TT).
Proof.
  intros. rewrite main_pre_start_old. go_lowerx. Intros.
  assert (Hgv : Component.globals_ok gv).
  { match goal with H : gvars_denote gv rho |- _ => rewrite H end.
    apply VSU.globals_ok_genviron2globals. }
  sep_apply (globals_init gv Hgv). entailer!.
Qed.

(** For the proof of a main function: with
      [Ltac expand_main_pre ::= expand_main_pre_consts.]
    before [start_function], the precondition has
      [SEP (has_ext tt; fe_one_rep gv; fe_const_b_rep gv; modinfo_fe_at gv; sc_consts gv;
            ctz64_table_at gv; TT)]
    instead of one [mapsto] for each word of the global variables (gl_main_example.v). *)
Ltac expand_main_pre_consts :=
  eapply semax_pre;
  [ apply andp_left2;
    first [ apply sepcon_derives; [apply main_pre_old_globals | apply derives_refl]
          | apply main_pre_old_globals ]
  | ].
