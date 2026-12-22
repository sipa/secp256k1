(** The initial memory of the read-only global constants of the Schnorr signature code gives
    the predicates that the specifications take as preconditions, in addition to those of
    gl_globals.v: [sc_one_at] for the scalar 1, [hash_consts] for the padding of SHA256,
    [midstate_aux_at], [midstate_nonce_at] and [midstate_challenge_at] for the SHA256 states of
    the three tags, and [zero_aux_at] for the array of 32 zero bytes (spec_schnorr.v,
    spec_hash.v). [schnorr_globals_init] has
    them together with the constants of gl_globals.v.

    The three tables secp521r1_pre_g, secp521r1_pre_g_261 and secp521r1_ecmult_gen_prec_table
    are declared extern in this translation unit, without an initializer: the initial memory
    of this program says nothing about them, and [pre_g_at], [pre_g_261_at] and
    [ecmult_gen_table_at] are not among the predicates here, as in gl_globals.v. All other
    constants of [schnorr_consts] of spec_schnorr.v are.

    The arrays pad and zero_aux have one byte in their initializers; the compiler fills the
    rest with zeros ([Init_space]), which Verifiable C describes as memory that
    holds zero bytes ([mapsto_zeros]). *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group.
Require Import fv521.Sc fv521.spec_scalar fv521.sc_lemmas.
Require Import fv521.spec_hash fv521.mem_bytes fv521.spec_schnorr fv521.gl_globals.
Require VST.floyd.VSU fv521.sn_lemmas.

Local Open Scope logic.

(** ** Initializers that are lists of bytes *)

(** One [Init_int8] is an array of one byte. *)
Lemma init_int8_byte : forall sh x b i, 0 <= x < 256 ->
  Ptrofs.unsigned i + 1 < Ptrofs.modulus ->
  mapsto sh tuchar (Vptr b i) (Vint (Int.zero_ext 8 (Int.repr x))) |-- bytes_at sh [x] (Vptr b i).
Proof.
  intros sh x b i Hx Hi. rewrite sn_lemmas.zero_ext8_byte by exact Hx.
  unfold bytes_at. change (Zlength [x]) with 1. cbn [map].
  rewrite (data_at_singleton_array_eq sh tuchar (Vint (Int.repr x))) by reflexivity.
  erewrite <- mapsto_data_at';
    [apply derives_refl | reflexivity | reflexivity | apply uchar_field_compatible; exact Hi
    | apply JMeq_refl].
Qed.

(** A list of [Init_int8] is an array of unsigned char with these bytes. *)
Lemma init_int8_bytes : forall gv sh bs b i, is_bytes bs ->
  Ptrofs.unsigned i + Zlength bs < Ptrofs.modulus ->
  init_data_list2pred gv (map Init_int8 (map Int.repr bs)) sh (Vptr b i)
  |-- bytes_at sh bs (Vptr b i).
Proof.
  intros gv sh. induction bs as [|x bs IH]; intros b i Hbs Hi.
  - cbn [map init_data_list2pred]. unfold bytes_at. cbn [map].
    rewrite data_at_zero_array_eq by (reflexivity || exact I). apply derives_refl.
  - rewrite Zlength_cons in Hi. pose proof (Zlength_nonneg bs) as Hn.
    inversion Hbs as [|x' bs' Hx Hbs']; subst.
    cbn [map init_data_list2pred init_data2pred init_data_size].
    change (x :: bs) with ([x] ++ bs). rewrite bytes_at_app. change (Zlength [x]) with 1.
    apply sepcon_derives.
    + apply init_int8_byte; [exact Hx | lia].
    + cbn [offset_val]. apply IH; [exact Hbs'|].
      unfold Ptrofs.add. rewrite (Ptrofs.unsigned_repr 1) by rep_lia.
      rewrite Ptrofs.unsigned_repr by rep_lia. lia.
Qed.

(** The size of such an initializer. *)
Lemma init_int8_size : forall l : list int,
  init_data_list_size (map Init_int8 l) = Zlength l.
Proof.
  induction l as [|x l IH]; [reflexivity|].
  cbn [map init_data_list_size init_data_size]. rewrite IH, Zlength_cons. lia.
Qed.

(** An array of unsigned char whose elements are the zero of the type. *)
Lemma zero_val_uchars : forall n, zero_val (tarray tuchar n) = Zrepeat (Vint (Int.repr 0)) n.
Proof.
  intro n. unfold zero_val, zero_val', reptype_gen0; simpl.
  unfold eq_rect_r. rewrite <- eq_rect_eq. reflexivity.
Qed.

(** [Init_space n] is an array of [n] zero bytes. *)
Lemma init_space_bytes : forall sh n b i, readable_share sh -> 0 <= n ->
  Ptrofs.unsigned i + n < Ptrofs.modulus ->
  mapsto_zeros n sh (Vptr b i) |-- bytes_at sh (Zrepeat 0 n) (Vptr b i).
Proof.
  intros sh n b i Hsh Hn Hi. rewrite bytes_at_Zrepeat by exact Hn.
  rewrite <- zero_val_uchars. rewrite <- (sizeof_tarray_tuchar n Hn) at 1.
  apply mapsto_zero_data_at_zero; [exact Hsh | reflexivity | reflexivity |].
  apply uchars_field_compatible; assumption.
Qed.

(** A read-only global array of unsigned char that is initialized with the bytes [bs]. *)
Lemma bytes_init_at : forall gv i v bs,
  headptr (gv i) ->
  gvar_volatile v = false -> gvar_readonly v = true ->
  gvar_init v = map Init_int8 (map Int.repr bs) -> is_bytes bs ->
  Zlength bs < Ptrofs.modulus ->
  globvar2pred gv (i, v) |-- bytes_at Ers bs (gv i).
Proof.
  intros gv i v bs Hp Hvol Hro Hinit Hbs Hlen.
  unfold globvar2pred. cbn [fst snd]. rewrite Hvol, Hro, Hinit.
  destruct Hp as [b ->].
  apply init_int8_bytes; [exact Hbs | rewrite Ptrofs.unsigned_zero; lia].
Qed.

(** A read-only global array of unsigned char whose initializer has the bytes [bs] and leaves
    the [z] bytes after them to be zero. *)
Lemma bytes_zeros_init_at : forall gv i v bs z,
  headptr (gv i) ->
  gvar_volatile v = false -> gvar_readonly v = true ->
  gvar_init v = map Init_int8 (map Int.repr bs) ++ [Init_space z] -> is_bytes bs ->
  0 <= z -> Zlength bs + z < Ptrofs.modulus ->
  globvar2pred gv (i, v) |-- bytes_at Ers (bs ++ Zrepeat 0 z) (gv i).
Proof.
  intros gv i v bs z Hp Hvol Hro Hinit Hbs Hz Hlen.
  pose proof (Zlength_nonneg bs) as Hn.
  unfold globvar2pred. cbn [fst snd]. rewrite Hvol, Hro, Hinit.
  destruct Hp as [b ->].
  rewrite init_data_list2pred_app, bytes_at_app.
  apply sepcon_derives.
  - apply init_int8_bytes; [exact Hbs | rewrite Ptrofs.unsigned_zero; lia].
  - cbn [init_data_list2pred init_data2pred]. rewrite sepcon_emp.
    rewrite init_int8_size, Zlength_map. cbn [offset_val].
    apply init_space_bytes; [apply readable_Ers | exact Hz |].
    rewrite Ptrofs.add_zero_l, Ptrofs.unsigned_repr by rep_lia. exact Hlen.
Qed.

(** ** Initializers that are lists of 32-bit integers *)

(** A list of [Init_int32] at an address that is aligned to 4 is an array of [uint32_t]. *)
Lemma init_int32_array : forall gv sh b xs i,
  (4 | Ptrofs.unsigned i) ->
  Ptrofs.unsigned i + 4 * Zlength xs < Ptrofs.modulus ->
  init_data_list2pred gv (map Init_int32 xs) sh (Vptr b i)
  |-- data_at sh (tarray tuint (Zlength xs)) (map Vint xs) (Vptr b i).
Proof.
  induction xs; intros i Hi Hxs; simpl.
  - rewrite data_at_zero_array_eq; auto; first [reflexivity | apply derives_refl].
  - replace (4 * Zlength (a :: xs))%Z with (4 + (4 * Zlength xs)) in Hxs by list_solve.
    specialize (Zlength_nonneg xs); intros L.
    unfold Ptrofs.add. rewrite ! Ptrofs.unsigned_repr; try rep_lia.
    rewrite (split2_data_at_Tarray sh tuint (Zlength (a :: xs)) 1
            (Vint a :: map Vint xs) (Vint a :: map Vint xs)
            (sublist 0 1 (Vint a :: map Vint xs))
            (sublist 1 (Zlength (a :: xs)) (Vint a :: map Vint xs)) (Vptr b i)); try list_solve.
    apply sepcon_derives.
    + rewrite (data_at_singleton_array_eq sh tuint (Vint a)) by trivial.
      erewrite mapsto_data_at'; auto; trivial.
      * apply derives_refl.
      * red; simpl; intuition auto with *.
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

(** A read-only global array of [n] uint32_t that is initialized with [l]. *)
Lemma u32_array_init_at : forall gv i v l n,
  headptr (gv i) ->
  gvar_volatile v = false -> gvar_readonly v = true ->
  gvar_init v = map Init_int32 (map Int.repr l) -> Zlength l = n ->
  4 * n < Ptrofs.modulus ->
  globvar2pred gv (i, v) |-- data_at Ers (tarray tuint n) (u32s l) (gv i).
Proof.
  intros gv i v l n Hp Hvol Hro Hinit Hlen Hn.
  unfold globvar2pred. cbn [fst snd]. rewrite Hvol, Hro, Hinit.
  destruct Hp as [b ->].
  eapply derives_trans; [apply (init_int32_array gv)|].
  - rewrite Ptrofs.unsigned_zero. apply Z.divide_0_r.
  - rewrite Ptrofs.unsigned_zero, Zlength_map, Hlen. lia.
  - rewrite Zlength_map, Hlen. apply derives_refl.
Qed.

(** clightgen writes a 32-bit constant of 2^31 or more as the negative number that is
    congruent to it modulo 2^32. *)
Lemma repr32_mod : forall x y,
  x mod Int.modulus = y mod Int.modulus -> Int.repr x = Int.repr y.
Proof.
  intros x y H. apply Int.eqm_samerepr. unfold Int.eqm.
  eapply Zbits.eqmod_trans; [apply Zbits.eqmod_mod; reflexivity |].
  rewrite H. apply Zbits.eqmod_sym. apply Zbits.eqmod_mod. reflexivity.
Qed.

Ltac init32_eq :=
  cbn [gvar_init map];
  repeat (apply f_equal2; [apply f_equal; apply repr32_mod; reflexivity |]);
  reflexivity.

(** ** The constants *)

Lemma midstate_aux_init : forall gv, headptr (gv _midstate_aux) ->
  globvar2pred gv (_midstate_aux, v_midstate_aux) |-- midstate_aux_at gv.
Proof.
  intros. apply u32_array_init_at; auto; try reflexivity.
  unfold v_midstate_aux, midstate_aux. init32_eq.
Qed.

Lemma midstate_nonce_init : forall gv, headptr (gv _midstate_nonce) ->
  globvar2pred gv (_midstate_nonce, v_midstate_nonce) |-- midstate_nonce_at gv.
Proof.
  intros. apply u32_array_init_at; auto; try reflexivity.
  unfold v_midstate_nonce, midstate_nonce. init32_eq.
Qed.

Lemma midstate_challenge_init : forall gv, headptr (gv _midstate_challenge) ->
  globvar2pred gv (_midstate_challenge, v_midstate_challenge) |-- midstate_challenge_at gv.
Proof.
  intros. apply u32_array_init_at; auto; try reflexivity.
  unfold v_midstate_challenge, midstate_challenge. init32_eq.
Qed.

Lemma zero_aux_init : forall gv, headptr (gv _zero_aux) ->
  globvar2pred gv (_zero_aux, v_zero_aux) |-- zero_aux_at gv.
Proof.
  intros gv Hp. unfold zero_aux_at. change (Zrepeat 0 32) with ([0] ++ Zrepeat 0 31).
  apply bytes_zeros_init_at; auto; try reflexivity; try lia.
  apply Forall_cons; [lia | apply Forall_nil].
Qed.

(** The array pad of secp256k1_sha256_finalize: the byte 0x80 and 63 zero bytes. *)
Lemma hash_consts_init : forall gv, headptr (gv _pad) ->
  globvar2pred gv (_pad, v_pad) |-- hash_consts gv.
Proof.
  intros gv Hp. unfold hash_consts.
  rewrite <- (bytes_at_eq Ers sha256_pad_bytes 64 (gv _pad) eq_refl).
  change sha256_pad_bytes with ([128] ++ Zrepeat 0 63).
  apply bytes_zeros_init_at; auto; try reflexivity; try lia.
  apply Forall_cons; [lia | apply Forall_nil].
Qed.

(** A global variable of type secp521r1_scalar is aligned and fits. *)
Lemma headptr_scalar_compatible : forall p, headptr p -> field_compatible t_scalar [] p.
Proof.
  intros. apply headptr_field_compatible; auto.
  - exact I.
  - reflexivity.
  - apply la_env_cs_sound; reflexivity.
Qed.

(** A read-only global variable of type secp521r1_scalar that is initialized with the limbs of
    the scalar [x]. *)
Lemma scalar_init_at : forall gv i v x,
  headptr (gv i) ->
  gvar_volatile v = false -> gvar_readonly v = true ->
  gvar_init v = map Init_int64 (map Int64.repr (sc_limbs x)) -> 0 <= x < n521 ->
  globvar2pred gv (i, v) |-- scalar_rep Ers x (gv i).
Proof.
  intros gv i v x Hp Hvol Hro Hinit Hx. unfold scalar_rep.
  apply andp_right; [apply prop_right; exact Hx|].
  rewrite sc_at_array by (apply headptr_scalar_compatible; exact Hp).
  apply u64_array_init_at; auto. reflexivity.
Qed.

Lemma sc_one_init : forall gv, headptr (gv _secp521r1_scalar_one) ->
  globvar2pred gv (_secp521r1_scalar_one, v_secp521r1_scalar_one) |-- sc_one_at gv.
Proof. intros. apply scalar_init_at; auto; split; reflexivity || lia. Qed.

(** ** All global variables of the program *)

(** The initial memory of the program gives the constants of gl_globals.v and those of the
    Schnorr signature code. [globals_ok gv] says that every [gv i] is the address of a global
    variable (offset 0 of a block) or undefined. *)
Lemma schnorr_globals_init : forall gv, Component.globals_ok gv ->
  globvars2pred gv (prog_vars prog)
  |-- fe_one_rep gv * fe_const_b_rep gv * modinfo_fe_at gv * sc_consts gv *
      ctz64_table_at gv * sc_one_at gv * hash_consts gv *
      midstate_aux_at gv * midstate_nonce_at gv * midstate_challenge_at gv *
      zero_aux_at gv * TT.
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
  sep_apply (globvar2pred_headptr' gv _secp521r1_scalar_one v_secp521r1_scalar_one Hgv
               ltac:(discriminate) eq_refl).
  sep_apply (globvar2pred_headptr' gv _pad v_pad Hgv ltac:(discriminate) eq_refl).
  sep_apply (globvar2pred_headptr' gv _zero_aux v_zero_aux Hgv ltac:(discriminate) eq_refl).
  sep_apply (globvar2pred_headptr' gv _midstate_aux v_midstate_aux Hgv
               ltac:(discriminate) eq_refl).
  sep_apply (globvar2pred_headptr' gv _midstate_nonce v_midstate_nonce Hgv
               ltac:(discriminate) eq_refl).
  sep_apply (globvar2pred_headptr' gv _midstate_challenge v_midstate_challenge Hgv
               ltac:(discriminate) eq_refl).
  Intros.
  sep_apply fe_one_init_rep. sep_apply fe_const_b_init_rep. sep_apply modinfo_fe_init.
  sep_apply sc_order_init. sep_apply sc_order_c_init. sep_apply sc_order_half_init.
  sep_apply ctz64_table_init. sep_apply sc_one_init. sep_apply hash_consts_init.
  sep_apply midstate_aux_init. sep_apply midstate_nonce_init.
  sep_apply midstate_challenge_init.
  sep_apply zero_aux_init.
  unfold sc_consts. cancel.
Qed.

(** The same from the precondition of main. *)
Lemma schnorr_main_pre_globals : forall {Z : Type} (ora : Z) gv gargs,
  main_pre prog ora gv gargs
  |-- fe_one_rep gv * fe_const_b_rep gv * modinfo_fe_at gv * sc_consts gv *
      ctz64_table_at gv * sc_one_at gv * hash_consts gv *
      midstate_aux_at gv * midstate_nonce_at gv * midstate_challenge_at gv *
      zero_aux_at gv * TT.
Proof.
  intros. unfold main_pre. Intros. subst gv.
  sep_apply (schnorr_globals_init (initialize.genviron2globals (fst gargs))
               (VSU.globals_ok_genviron2globals _)).
  cancel.
Qed.

(** The same in the form that [start_function] gives the precondition of main before it
    expands the global variables. *)
Lemma schnorr_main_pre_old_globals : forall {Z : Type} (ora : Z) gv,
  main_pre_old prog ora gv
  |-- PROP () LOCAL (gvars gv)
      SEP (has_ext ora; fe_one_rep gv; fe_const_b_rep gv; modinfo_fe_at gv; sc_consts gv;
           ctz64_table_at gv; sc_one_at gv; hash_consts gv;
           midstate_aux_at gv; midstate_nonce_at gv; midstate_challenge_at gv;
           zero_aux_at gv; TT).
Proof.
  intros. rewrite main_pre_start_old. go_lowerx. Intros.
  assert (Hgv : Component.globals_ok gv).
  { match goal with H : gvars_denote gv rho |- _ => rewrite H end.
    apply VSU.globals_ok_genviron2globals. }
  sep_apply (schnorr_globals_init gv Hgv). entailer!.
Qed.

(** For the proof of a main function: with
      [Ltac expand_main_pre ::= expand_main_pre_schnorr_consts.]
    before [start_function], the precondition has
      [SEP (has_ext tt; fe_one_rep gv; fe_const_b_rep gv; modinfo_fe_at gv; sc_consts gv;
            ctz64_table_at gv; sc_one_at gv; hash_consts gv; midstate_aux_at gv;
            midstate_nonce_at gv; midstate_challenge_at gv; zero_aux_at gv; TT)]
    instead of one [mapsto] for each word and each byte of the global variables, as with
    [expand_main_pre_consts] of gl_globals.v for the constants of that file. *)
Ltac expand_main_pre_schnorr_consts :=
  eapply semax_pre;
  [ apply andp_left2;
    first [ apply sepcon_derives; [apply schnorr_main_pre_old_globals | apply derives_refl]
          | apply schnorr_main_pre_old_globals ]
  | ].
