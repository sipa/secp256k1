(** What all_correct.v and its parts all_part_*.v share. Written by gen_all.py; do not edit.

    [Gall] has the specifications of the functions of the program: those of the shared
    lists, of the other lemmas, and of the external functions that are assumed. [Gfull] is
    [Gall] with a specification that says nothing ([vacuous_funspec]) for all other
    functions. FUNCTIONS.md says which functions have a proof.

    [prog_ext] is the program [prog] of fe_ge.v in which the function that is not
    verified (secp256k1_memzero_explicit) is
    an external function: its definition is replaced by a declaration. *)
Require Import fv521.base.
Require Import VST.floyd.extcall_lemmas.
Require Import fv521.spec_int128.
Require Import fv521.spec_fe_inner.
Require Import fv521.spec_modinv_inner.
Require Import fv521.spec_modinv.
Require Import fv521.spec_fe.
Require Import fv521.spec_group.
Require Import fv521.cl_spec.
Require Import fv521.by_spec.
Require Import fv521.spec_scalar.
Require Import fv521.spec_ecmult.
Require Import fv521.spec_rotr32.
Require Import fv521.spec_ecmult_gen.
Require Import fv521.spec_hash.
Require Import fv521.spec_schnorr.
Require Import fv521.by_memvals.
Require Import fv521.mem_bytes.
Require fv521.i128_spec.
Require fv521.spec_inv_signed62.
Require fv521.gb_spec.
Require fv521.verif_gs_clear.
Require fv521.verif_gs_storage.

(** * Lemmas that do not depend on the program *)

(** [semax_func] for a list of functions, from [semax_func] for the slices of the list. *)
Lemma semax_func_slice_app {Espec : OracleKind} {cs : compspecs} (V : varspecs) (G : funspecs)
    (ge : Genv.t Clight.fundef type) (fs : list (ident * Clight.fundef)) (Gs : funspecs)
    (off n : nat) :
  length fs = length Gs ->
  semax_func V G ge (firstn n (skipn off fs)) (firstn n (skipn off Gs)) ->
  semax_func V G ge (skipn (n + off) fs) (skipn (n + off) Gs) ->
  semax_func V G ge (skipn off fs) (skipn off Gs).
Proof.
  intros Hlen H1 H2.
  rewrite <- (List.firstn_skipn n (skipn off fs)), <- (List.firstn_skipn n (skipn off Gs)).
  rewrite !List.skipn_skipn.
  apply semax_func_app; auto.
  rewrite !List.length_firstn, !List.length_skipn, Hlen. reflexivity.
Qed.

Lemma semax_func_slice_end {Espec : OracleKind} {cs : compspecs} (V : varspecs) (G : funspecs)
    (ge : Genv.t Clight.fundef type) (fs : list (ident * Clight.fundef)) (Gs : funspecs)
    (off : nat) :
  length fs = length Gs -> length fs = off ->
  semax_func V G ge (skipn off fs) (skipn off Gs).
Proof.
  intros Hlen Hoff.
  rewrite (List.skipn_all2 fs) by lia. rewrite (List.skipn_all2 Gs) by lia.
  apply semax_func_nil.
Qed.

(** The function [snd x] is in the global environment under the name [fst x]. The rules for
    [semax_func] ask for this. Verifiable C's own tactics compute the whole global environment
    for it and look every function up in the result, which contains all function bodies; that
    made the time and the memory grow with the square of the size of the program. Here it
    follows, without any computation, from the function being in the program
    ([prog_funct_in_ge]). *)
Definition fun_in_ge (ge : Genv.t Clight.fundef type) (x : ident * Clight.fundef) : Prop :=
  exists b, Genv.find_symbol ge (fst x) = Some b /\ Genv.find_funct_ptr ge b = Some (snd x).

Lemma prog_funct'_In {F V : Type} (l : list (ident * globdef F V)) (x : ident * F) :
  In x (prog_funct' l) -> In (fst x, Gfun (snd x)) l.
Proof.
  induction l as [|[i [f|v]] l IH]; simpl; intros H.
  - contradiction.
  - destruct H as [H|H]; [subst x; left; reflexivity | right; auto].
  - right; auto.
Qed.

Lemma prog_funct_in_ge (p : Clight.program) :
  list_norepet (prog_defs_names p) ->
  Forall (fun_in_ge (Genv.globalenv p)) (prog_funct p).
Proof.
  intros Hn. apply Forall_forall. intros x Hin.
  apply prog_funct'_In in Hin.
  apply (prog_defmap_norepet p _ _ Hn) in Hin.
  apply Genv.find_def_symbol in Hin. destruct Hin as (b & Hs & Hd).
  exists b. split; [exact Hs | apply Genv.find_funct_ptr_iff; exact Hd].
Qed.

Lemma In_firstn_skipn {A : Type} (x : A) (off n : nat) (l : list A) :
  In x (firstn n (skipn off l)) -> In x l.
Proof.
  intros H.
  rewrite <- (List.firstn_skipn off l). apply in_or_app. right.
  rewrite <- (List.firstn_skipn n (skipn off l)). apply in_or_app. left. exact H.
Qed.

Lemma fun_in_ge_cons (ge : Genv.t Clight.fundef type) (x : ident * Clight.fundef)
    (fs : list (ident * Clight.fundef)) :
  Forall (fun_in_ge ge) (x :: fs) ->
  (exists b, Genv.find_symbol ge (fst x) = Some b /\ Genv.find_funct_ptr ge b = Some (snd x)) /\
  Forall (fun_in_ge ge) fs.
Proof. intros H. inversion H; subst. split; assumption. Qed.

(** A proof against the specifications [G1] is one against [G], if [G] has every
    specification of [G1]. Verifiable C's own tactic ([try_prove_tycontext_subVG]) computes
    the two maps of all of [G] for every [G1]; here every specification of [G1] is looked up
    in [G]. *)
Lemma subVG_part (V : varspecs) (G1 G : funspecs) :
  list_norepet (map fst V ++ map fst G) ->
  Forall (fun x => initial_world.find_id (fst x) G = Some (snd x)) G1 ->
  tycontext_subVG V G1 V G.
Proof.
  intros Hn H1. split; intro id.
  - induction H1 as [|[i f] G1 Hi H1 IH].
    + rewrite semax_prog.make_tycontext_g_nilG_find_id.
      destruct (initial_world.find_id id V) as [t|] eqn:E; [|exact I].
      simpl. apply semax_prog.make_context_g_mk_findV_mk; assumption.
    + change (make_tycontext_g V ((i, f) :: G1))
        with (Maps.PTree.set i (type_of_funspec f) (make_tycontext_g V G1)).
      rewrite Maps.PTree.gsspec. destruct (peq id i) as [->|]; [|exact IH].
      simpl. apply semax_prog.make_tycontext_s_g.
      rewrite initial_world.make_tycontext_s_find_id. exact Hi.
  - rewrite !initial_world.make_tycontext_s_find_id.
    destruct (initial_world.find_id id G1) as [f|] eqn:E; [|exact I].
    apply initial_world.find_id_e in E.
    rewrite Forall_forall in H1. apply H1 in E. simpl in E. rewrite E.
    apply subsumespec_refl.
Qed.

Lemma subVG_refl (V : varspecs) (G : funspecs) : tycontext_subVG V G V G.
Proof. split; intro id; [apply sub_option_refl | apply subsumespec_refl]. Qed.

(** An external function satisfies a specification. *)
Definition external_ok {Espec : OracleKind} (ef : external_function) (fs : funspec) : Prop :=
  match fs with
  | mk_funspec _ _ A P Q _ _ => semax_external ef A P Q
  end.

(** [typecheck_return_value] of VST, for a property of the result that follows from the
    memory of the postcondition. *)
Lemma typecheck_return_value_sep :
  forall (f : val -> Prop) t (v : val) (gx : genviron) (ret : option val) P R,
  fold_right_sepcon R |-- !! f v ->
  (PROPx P (LOCALx (temp ret_temp v :: nil) (SEPx R))) (make_ext_rval gx t ret)
    |-- !! f (force_val ret).
Proof.
  intros.
  rewrite <- insert_local.
  rewrite lower_andp.
  apply derives_extract_prop; intro.
  hnf in H0. unfold_lift in H0.
  destruct H0.
  assert (force_val ret = v) as ->.
  { unfold make_ext_rval in H0.
    destruct (xtype_eq t Xvoid).
    - subst t. unfold eval_id in H0; simpl in H0. contradiction.
    - destruct t; try contradiction;
      destruct ret; try (change (v = v0) in H0; subst v0; auto);
      change (v = Vundef) in H0; contradiction. }
  unfold PROPx, LOCALx, SEPx. simpl.
  apply andp_left2. apply andp_left2. exact H.
Qed.

(** * The program *)

Definition global_definitions_ext : list (ident * globdef Clight.fundef type) :=
((___compcert_va_int32,
   Gfun(Ctypes.External (EF_runtime "__compcert_va_int32"
                   (mksignature (AST.Xptr :: nil) AST.Xint cc_default))
     ((tptr tvoid) :: nil) tuint cc_default)) ::
 (___compcert_va_int64,
   Gfun(Ctypes.External (EF_runtime "__compcert_va_int64"
                   (mksignature (AST.Xptr :: nil) AST.Xlong cc_default))
     ((tptr tvoid) :: nil) tulong cc_default)) ::
 (___compcert_va_float64,
   Gfun(Ctypes.External (EF_runtime "__compcert_va_float64"
                   (mksignature (AST.Xptr :: nil) AST.Xfloat cc_default))
     ((tptr tvoid) :: nil) tdouble cc_default)) ::
 (___compcert_va_composite,
   Gfun(Ctypes.External (EF_runtime "__compcert_va_composite"
                   (mksignature (AST.Xptr :: AST.Xlong :: nil) AST.Xptr
                     cc_default)) ((tptr tvoid) :: tulong :: nil)
     (tptr tvoid) cc_default)) ::
 (___compcert_i64_dtos,
   Gfun(Ctypes.External (EF_runtime "__compcert_i64_dtos"
                   (mksignature (AST.Xfloat :: nil) AST.Xlong cc_default))
     (tdouble :: nil) tlong cc_default)) ::
 (___compcert_i64_dtou,
   Gfun(Ctypes.External (EF_runtime "__compcert_i64_dtou"
                   (mksignature (AST.Xfloat :: nil) AST.Xlong cc_default))
     (tdouble :: nil) tulong cc_default)) ::
 (___compcert_i64_stod,
   Gfun(Ctypes.External (EF_runtime "__compcert_i64_stod"
                   (mksignature (AST.Xlong :: nil) AST.Xfloat cc_default))
     (tlong :: nil) tdouble cc_default)) ::
 (___compcert_i64_utod,
   Gfun(Ctypes.External (EF_runtime "__compcert_i64_utod"
                   (mksignature (AST.Xlong :: nil) AST.Xfloat cc_default))
     (tulong :: nil) tdouble cc_default)) ::
 (___compcert_i64_stof,
   Gfun(Ctypes.External (EF_runtime "__compcert_i64_stof"
                   (mksignature (AST.Xlong :: nil) AST.Xsingle cc_default))
     (tlong :: nil) tfloat cc_default)) ::
 (___compcert_i64_utof,
   Gfun(Ctypes.External (EF_runtime "__compcert_i64_utof"
                   (mksignature (AST.Xlong :: nil) AST.Xsingle cc_default))
     (tulong :: nil) tfloat cc_default)) ::
 (___compcert_i64_sdiv,
   Gfun(Ctypes.External (EF_runtime "__compcert_i64_sdiv"
                   (mksignature (AST.Xlong :: AST.Xlong :: nil) AST.Xlong
                     cc_default)) (tlong :: tlong :: nil) tlong cc_default)) ::
 (___compcert_i64_udiv,
   Gfun(Ctypes.External (EF_runtime "__compcert_i64_udiv"
                   (mksignature (AST.Xlong :: AST.Xlong :: nil) AST.Xlong
                     cc_default)) (tulong :: tulong :: nil) tulong
     cc_default)) ::
 (___compcert_i64_smod,
   Gfun(Ctypes.External (EF_runtime "__compcert_i64_smod"
                   (mksignature (AST.Xlong :: AST.Xlong :: nil) AST.Xlong
                     cc_default)) (tlong :: tlong :: nil) tlong cc_default)) ::
 (___compcert_i64_umod,
   Gfun(Ctypes.External (EF_runtime "__compcert_i64_umod"
                   (mksignature (AST.Xlong :: AST.Xlong :: nil) AST.Xlong
                     cc_default)) (tulong :: tulong :: nil) tulong
     cc_default)) ::
 (___compcert_i64_shl,
   Gfun(Ctypes.External (EF_runtime "__compcert_i64_shl"
                   (mksignature (AST.Xlong :: AST.Xint :: nil) AST.Xlong
                     cc_default)) (tlong :: tint :: nil) tlong cc_default)) ::
 (___compcert_i64_shr,
   Gfun(Ctypes.External (EF_runtime "__compcert_i64_shr"
                   (mksignature (AST.Xlong :: AST.Xint :: nil) AST.Xlong
                     cc_default)) (tulong :: tint :: nil) tulong cc_default)) ::
 (___compcert_i64_sar,
   Gfun(Ctypes.External (EF_runtime "__compcert_i64_sar"
                   (mksignature (AST.Xlong :: AST.Xint :: nil) AST.Xlong
                     cc_default)) (tlong :: tint :: nil) tlong cc_default)) ::
 (___compcert_i64_smulh,
   Gfun(Ctypes.External (EF_runtime "__compcert_i64_smulh"
                   (mksignature (AST.Xlong :: AST.Xlong :: nil) AST.Xlong
                     cc_default)) (tlong :: tlong :: nil) tlong cc_default)) ::
 (___compcert_i64_umulh,
   Gfun(Ctypes.External (EF_runtime "__compcert_i64_umulh"
                   (mksignature (AST.Xlong :: AST.Xlong :: nil) AST.Xlong
                     cc_default)) (tulong :: tulong :: nil) tulong
     cc_default)) :: (___stringlit_4, Gvar v___stringlit_4) ::
 (___stringlit_10, Gvar v___stringlit_10) ::
 (___stringlit_8, Gvar v___stringlit_8) ::
 (___stringlit_9, Gvar v___stringlit_9) ::
 (___stringlit_3, Gvar v___stringlit_3) ::
 (___stringlit_1, Gvar v___stringlit_1) ::
 (___stringlit_6, Gvar v___stringlit_6) ::
 (___stringlit_5, Gvar v___stringlit_5) ::
 (___stringlit_11, Gvar v___stringlit_11) ::
 (___stringlit_2, Gvar v___stringlit_2) ::
 (___stringlit_7, Gvar v___stringlit_7) ::
 (___builtin_ais_annot,
   Gfun(Ctypes.External (EF_builtin "__builtin_ais_annot"
                   (mksignature (AST.Xptr :: nil) AST.Xvoid
                     {|cc_vararg:=(Some 1); cc_unproto:=false; cc_structret:=false|}))
     ((tptr tschar) :: nil) tvoid
     {|cc_vararg:=(Some 1); cc_unproto:=false; cc_structret:=false|})) ::
 (___builtin_bswap64,
   Gfun(Ctypes.External (EF_builtin "__builtin_bswap64"
                   (mksignature (AST.Xlong :: nil) AST.Xlong cc_default))
     (tulong :: nil) tulong cc_default)) ::
 (___builtin_bswap,
   Gfun(Ctypes.External (EF_builtin "__builtin_bswap"
                   (mksignature (AST.Xint :: nil) AST.Xint cc_default))
     (tuint :: nil) tuint cc_default)) ::
 (___builtin_bswap32,
   Gfun(Ctypes.External (EF_builtin "__builtin_bswap32"
                   (mksignature (AST.Xint :: nil) AST.Xint cc_default))
     (tuint :: nil) tuint cc_default)) ::
 (___builtin_bswap16,
   Gfun(Ctypes.External (EF_builtin "__builtin_bswap16"
                   (mksignature (AST.Xint16unsigned :: nil)
                     AST.Xint16unsigned cc_default)) (tushort :: nil) tushort
     cc_default)) ::
 (___builtin_clz,
   Gfun(Ctypes.External (EF_builtin "__builtin_clz"
                   (mksignature (AST.Xint :: nil) AST.Xint cc_default))
     (tuint :: nil) tint cc_default)) ::
 (___builtin_clzl,
   Gfun(Ctypes.External (EF_builtin "__builtin_clzl"
                   (mksignature (AST.Xlong :: nil) AST.Xint cc_default))
     (tulong :: nil) tint cc_default)) ::
 (___builtin_clzll,
   Gfun(Ctypes.External (EF_builtin "__builtin_clzll"
                   (mksignature (AST.Xlong :: nil) AST.Xint cc_default))
     (tulong :: nil) tint cc_default)) ::
 (___builtin_ctz,
   Gfun(Ctypes.External (EF_builtin "__builtin_ctz"
                   (mksignature (AST.Xint :: nil) AST.Xint cc_default))
     (tuint :: nil) tint cc_default)) ::
 (___builtin_ctzl,
   Gfun(Ctypes.External (EF_builtin "__builtin_ctzl"
                   (mksignature (AST.Xlong :: nil) AST.Xint cc_default))
     (tulong :: nil) tint cc_default)) ::
 (___builtin_ctzll,
   Gfun(Ctypes.External (EF_builtin "__builtin_ctzll"
                   (mksignature (AST.Xlong :: nil) AST.Xint cc_default))
     (tulong :: nil) tint cc_default)) ::
 (___builtin_fabs,
   Gfun(Ctypes.External (EF_builtin "__builtin_fabs"
                   (mksignature (AST.Xfloat :: nil) AST.Xfloat cc_default))
     (tdouble :: nil) tdouble cc_default)) ::
 (___builtin_fabsf,
   Gfun(Ctypes.External (EF_builtin "__builtin_fabsf"
                   (mksignature (AST.Xsingle :: nil) AST.Xsingle cc_default))
     (tfloat :: nil) tfloat cc_default)) ::
 (___builtin_fsqrt,
   Gfun(Ctypes.External (EF_builtin "__builtin_fsqrt"
                   (mksignature (AST.Xfloat :: nil) AST.Xfloat cc_default))
     (tdouble :: nil) tdouble cc_default)) ::
 (___builtin_sqrt,
   Gfun(Ctypes.External (EF_builtin "__builtin_sqrt"
                   (mksignature (AST.Xfloat :: nil) AST.Xfloat cc_default))
     (tdouble :: nil) tdouble cc_default)) ::
 (___builtin_memcpy_aligned,
   Gfun(Ctypes.External (EF_builtin "__builtin_memcpy_aligned"
                   (mksignature
                     (AST.Xptr :: AST.Xptr :: AST.Xlong :: AST.Xlong :: nil)
                     AST.Xvoid cc_default))
     ((tptr tvoid) :: (tptr tvoid) :: tulong :: tulong :: nil) tvoid
     cc_default)) ::
 (___builtin_sel,
   Gfun(Ctypes.External (EF_builtin "__builtin_sel"
                   (mksignature (AST.Xbool :: nil) AST.Xvoid
                     {|cc_vararg:=(Some 1); cc_unproto:=false; cc_structret:=false|}))
     (tbool :: nil) tvoid
     {|cc_vararg:=(Some 1); cc_unproto:=false; cc_structret:=false|})) ::
 (___builtin_annot,
   Gfun(Ctypes.External (EF_builtin "__builtin_annot"
                   (mksignature (AST.Xptr :: nil) AST.Xvoid
                     {|cc_vararg:=(Some 1); cc_unproto:=false; cc_structret:=false|}))
     ((tptr tschar) :: nil) tvoid
     {|cc_vararg:=(Some 1); cc_unproto:=false; cc_structret:=false|})) ::
 (___builtin_annot_intval,
   Gfun(Ctypes.External (EF_builtin "__builtin_annot_intval"
                   (mksignature (AST.Xptr :: AST.Xint :: nil) AST.Xint
                     cc_default)) ((tptr tschar) :: tint :: nil) tint
     cc_default)) ::
 (___builtin_membar,
   Gfun(Ctypes.External (EF_builtin "__builtin_membar"
                   (mksignature nil AST.Xvoid cc_default)) nil tvoid
     cc_default)) ::
 (___builtin_va_start,
   Gfun(Ctypes.External (EF_builtin "__builtin_va_start"
                   (mksignature (AST.Xptr :: nil) AST.Xvoid cc_default))
     ((tptr tvoid) :: nil) tvoid cc_default)) ::
 (___builtin_va_arg,
   Gfun(Ctypes.External (EF_builtin "__builtin_va_arg"
                   (mksignature (AST.Xptr :: AST.Xint :: nil) AST.Xvoid
                     cc_default)) ((tptr tvoid) :: tuint :: nil) tvoid
     cc_default)) ::
 (___builtin_va_copy,
   Gfun(Ctypes.External (EF_builtin "__builtin_va_copy"
                   (mksignature (AST.Xptr :: AST.Xptr :: nil) AST.Xvoid
                     cc_default)) ((tptr tvoid) :: (tptr tvoid) :: nil) tvoid
     cc_default)) ::
 (___builtin_va_end,
   Gfun(Ctypes.External (EF_builtin "__builtin_va_end"
                   (mksignature (AST.Xptr :: nil) AST.Xvoid cc_default))
     ((tptr tvoid) :: nil) tvoid cc_default)) ::
 (___builtin_unreachable,
   Gfun(Ctypes.External (EF_builtin "__builtin_unreachable"
                   (mksignature nil AST.Xvoid cc_default)) nil tvoid
     cc_default)) ::
 (___builtin_expect,
   Gfun(Ctypes.External (EF_builtin "__builtin_expect"
                   (mksignature (AST.Xlong :: AST.Xlong :: nil) AST.Xlong
                     cc_default)) (tlong :: tlong :: nil) tlong cc_default)) ::
 (___builtin_fmax,
   Gfun(Ctypes.External (EF_builtin "__builtin_fmax"
                   (mksignature (AST.Xfloat :: AST.Xfloat :: nil) AST.Xfloat
                     cc_default)) (tdouble :: tdouble :: nil) tdouble
     cc_default)) ::
 (___builtin_fmin,
   Gfun(Ctypes.External (EF_builtin "__builtin_fmin"
                   (mksignature (AST.Xfloat :: AST.Xfloat :: nil) AST.Xfloat
                     cc_default)) (tdouble :: tdouble :: nil) tdouble
     cc_default)) ::
 (___builtin_fmadd,
   Gfun(Ctypes.External (EF_builtin "__builtin_fmadd"
                   (mksignature
                     (AST.Xfloat :: AST.Xfloat :: AST.Xfloat :: nil)
                     AST.Xfloat cc_default))
     (tdouble :: tdouble :: tdouble :: nil) tdouble cc_default)) ::
 (___builtin_fmsub,
   Gfun(Ctypes.External (EF_builtin "__builtin_fmsub"
                   (mksignature
                     (AST.Xfloat :: AST.Xfloat :: AST.Xfloat :: nil)
                     AST.Xfloat cc_default))
     (tdouble :: tdouble :: tdouble :: nil) tdouble cc_default)) ::
 (___builtin_fnmadd,
   Gfun(Ctypes.External (EF_builtin "__builtin_fnmadd"
                   (mksignature
                     (AST.Xfloat :: AST.Xfloat :: AST.Xfloat :: nil)
                     AST.Xfloat cc_default))
     (tdouble :: tdouble :: tdouble :: nil) tdouble cc_default)) ::
 (___builtin_fnmsub,
   Gfun(Ctypes.External (EF_builtin "__builtin_fnmsub"
                   (mksignature
                     (AST.Xfloat :: AST.Xfloat :: AST.Xfloat :: nil)
                     AST.Xfloat cc_default))
     (tdouble :: tdouble :: tdouble :: nil) tdouble cc_default)) ::
 (___builtin_read16_reversed,
   Gfun(Ctypes.External (EF_builtin "__builtin_read16_reversed"
                   (mksignature (AST.Xptr :: nil) AST.Xint16unsigned
                     cc_default)) ((tptr tushort) :: nil) tushort
     cc_default)) ::
 (___builtin_read32_reversed,
   Gfun(Ctypes.External (EF_builtin "__builtin_read32_reversed"
                   (mksignature (AST.Xptr :: nil) AST.Xint cc_default))
     ((tptr tuint) :: nil) tuint cc_default)) ::
 (___builtin_write16_reversed,
   Gfun(Ctypes.External (EF_builtin "__builtin_write16_reversed"
                   (mksignature (AST.Xptr :: AST.Xint16unsigned :: nil)
                     AST.Xvoid cc_default))
     ((tptr tushort) :: tushort :: nil) tvoid cc_default)) ::
 (___builtin_write32_reversed,
   Gfun(Ctypes.External (EF_builtin "__builtin_write32_reversed"
                   (mksignature (AST.Xptr :: AST.Xint :: nil) AST.Xvoid
                     cc_default)) ((tptr tuint) :: tuint :: nil) tvoid
     cc_default)) ::
 (___builtin_debug,
   Gfun(Ctypes.External (EF_external "__builtin_debug"
                   (mksignature (AST.Xint :: nil) AST.Xvoid
                     {|cc_vararg:=(Some 1); cc_unproto:=false; cc_structret:=false|}))
     (tint :: nil) tvoid
     {|cc_vararg:=(Some 1); cc_unproto:=false; cc_structret:=false|})) ::
 (_memcpy,
   Gfun(Ctypes.External (EF_external "memcpy"
                   (mksignature (AST.Xptr :: AST.Xptr :: AST.Xlong :: nil)
                     AST.Xptr cc_default))
     ((tptr tvoid) :: (tptr tvoid) :: tulong :: nil) (tptr tvoid)
     cc_default)) ::
 (_memset,
   Gfun(Ctypes.External (EF_external "memset"
                   (mksignature (AST.Xptr :: AST.Xint :: AST.Xlong :: nil)
                     AST.Xptr cc_default))
     ((tptr tvoid) :: tint :: tulong :: nil) (tptr tvoid) cc_default)) ::
 (_secp256k1_callback_call, Gfun(Ctypes.Internal f_secp256k1_callback_call)) ::
 (_secp256k1_memczero, Gfun(Ctypes.Internal f_secp256k1_memczero)) ::
 (_secp256k1_memzero_explicit,
   Gfun(Ctypes.External (EF_external "secp256k1_memzero_explicit"
                   (mksignature (AST.Xptr :: AST.Xlong :: nil) AST.Xvoid cc_default))
     ((tptr tvoid) :: tulong :: nil) tvoid cc_default)) ::
 (_secp256k1_memclear_explicit, Gfun(Ctypes.Internal f_secp256k1_memclear_explicit)) ::
 (_debruijn, Gvar v_debruijn) ::
 (_secp256k1_ctz64_var_debruijn, Gfun(Ctypes.Internal f_secp256k1_ctz64_var_debruijn)) ::
 (_secp256k1_ctz64_var, Gfun(Ctypes.Internal f_secp256k1_ctz64_var)) ::
 (_secp256k1_read_be32, Gfun(Ctypes.Internal f_secp256k1_read_be32)) ::
 (_secp256k1_write_be32, Gfun(Ctypes.Internal f_secp256k1_write_be32)) ::
 (_secp256k1_read_be64, Gfun(Ctypes.Internal f_secp256k1_read_be64)) ::
 (_secp256k1_write_be64, Gfun(Ctypes.Internal f_secp256k1_write_be64)) ::
 (_secp256k1_rotr32, Gfun(Ctypes.Internal f_secp256k1_rotr32)) ::
 (_secp256k1_umul128, Gfun(Ctypes.Internal f_secp256k1_umul128)) ::
 (_secp256k1_mul128, Gfun(Ctypes.Internal f_secp256k1_mul128)) ::
 (_secp256k1_u128_mul, Gfun(Ctypes.Internal f_secp256k1_u128_mul)) ::
 (_secp256k1_u128_accum_mul, Gfun(Ctypes.Internal f_secp256k1_u128_accum_mul)) ::
 (_secp256k1_u128_accum_u64, Gfun(Ctypes.Internal f_secp256k1_u128_accum_u64)) ::
 (_secp256k1_u128_rshift, Gfun(Ctypes.Internal f_secp256k1_u128_rshift)) ::
 (_secp256k1_u128_to_u64, Gfun(Ctypes.Internal f_secp256k1_u128_to_u64)) ::
 (_secp256k1_u128_hi_u64, Gfun(Ctypes.Internal f_secp256k1_u128_hi_u64)) ::
 (_secp256k1_u128_from_u64, Gfun(Ctypes.Internal f_secp256k1_u128_from_u64)) ::
 (_secp256k1_i128_mul, Gfun(Ctypes.Internal f_secp256k1_i128_mul)) ::
 (_secp256k1_i128_accum_mul, Gfun(Ctypes.Internal f_secp256k1_i128_accum_mul)) ::
 (_secp256k1_i128_rshift, Gfun(Ctypes.Internal f_secp256k1_i128_rshift)) ::
 (_secp256k1_i128_to_u64, Gfun(Ctypes.Internal f_secp256k1_i128_to_u64)) ::
 (_secp256k1_i128_to_i64, Gfun(Ctypes.Internal f_secp256k1_i128_to_i64)) ::
 (_secp256k1_modinv64_divsteps_62_var, Gfun(Ctypes.Internal f_secp256k1_modinv64_divsteps_62_var)) ::
 (_secp256k1_modinv64_521_signed62_copy, Gfun(Ctypes.Internal f_secp256k1_modinv64_521_signed62_copy)) ::
 (_secp256k1_modinv64_521_normalize_62, Gfun(Ctypes.Internal f_secp256k1_modinv64_521_normalize_62)) ::
 (_secp256k1_modinv64_521_divsteps_61, Gfun(Ctypes.Internal f_secp256k1_modinv64_521_divsteps_61)) ::
 (_secp256k1_modinv64_521_update_de_62, Gfun(Ctypes.Internal f_secp256k1_modinv64_521_update_de_62)) ::
 (_secp256k1_modinv64_521_update_fg_62, Gfun(Ctypes.Internal f_secp256k1_modinv64_521_update_fg_62)) ::
 (_secp256k1_modinv64_521_update_fg_62_var, Gfun(Ctypes.Internal f_secp256k1_modinv64_521_update_fg_62_var)) ::
 (_secp256k1_modinv64_521, Gfun(Ctypes.Internal f_secp256k1_modinv64_521)) ::
 (_secp256k1_modinv64_521_var, Gfun(Ctypes.Internal f_secp256k1_modinv64_521_var)) ::
 (_secp521r1_fe_one, Gvar v_secp521r1_fe_one) ::
 (_secp521r1_fe_mul_inner, Gfun(Ctypes.Internal f_secp521r1_fe_mul_inner)) ::
 (_secp521r1_fe_sqr_inner, Gfun(Ctypes.Internal f_secp521r1_fe_sqr_inner)) ::
 (_secp521r1_fe_sqrn_inner, Gfun(Ctypes.Internal f_secp521r1_fe_sqrn_inner)) ::
 (_secp521r1_fe_copy, Gfun(Ctypes.Internal f_secp521r1_fe_copy)) ::
 (_secp521r1_fe_impl_get_bounds, Gfun(Ctypes.Internal f_secp521r1_fe_impl_get_bounds)) ::
 (_secp521r1_fe_impl_normalize, Gfun(Ctypes.Internal f_secp521r1_fe_impl_normalize)) ::
 (_secp521r1_fe_impl_normalize_weak, Gfun(Ctypes.Internal f_secp521r1_fe_impl_normalize_weak)) ::
 (_secp521r1_fe_impl_normalize_var, Gfun(Ctypes.Internal f_secp521r1_fe_impl_normalize_var)) ::
 (_secp521r1_fe_impl_normalizes_to_zero, Gfun(Ctypes.Internal f_secp521r1_fe_impl_normalizes_to_zero)) ::
 (_secp521r1_fe_impl_normalizes_to_zero_var, Gfun(Ctypes.Internal f_secp521r1_fe_impl_normalizes_to_zero_var)) ::
 (_secp521r1_fe_impl_set_int_unchecked, Gfun(Ctypes.Internal f_secp521r1_fe_impl_set_int_unchecked)) ::
 (_secp521r1_fe_impl_is_zero, Gfun(Ctypes.Internal f_secp521r1_fe_impl_is_zero)) ::
 (_secp521r1_fe_impl_is_odd, Gfun(Ctypes.Internal f_secp521r1_fe_impl_is_odd)) ::
 (_secp521r1_fe_impl_cmp_var, Gfun(Ctypes.Internal f_secp521r1_fe_impl_cmp_var)) ::
 (_secp521r1_fe_impl_set_b66_mod, Gfun(Ctypes.Internal f_secp521r1_fe_impl_set_b66_mod)) ::
 (_secp521r1_fe_impl_set_b66_limit, Gfun(Ctypes.Internal f_secp521r1_fe_impl_set_b66_limit)) ::
 (_secp521r1_fe_impl_get_b66, Gfun(Ctypes.Internal f_secp521r1_fe_impl_get_b66)) ::
 (_secp521r1_fe_impl_negate_unchecked, Gfun(Ctypes.Internal f_secp521r1_fe_impl_negate_unchecked)) ::
 (_secp521r1_fe_impl_mul_int_unchecked, Gfun(Ctypes.Internal f_secp521r1_fe_impl_mul_int_unchecked)) ::
 (_secp521r1_fe_impl_add, Gfun(Ctypes.Internal f_secp521r1_fe_impl_add)) ::
 (_secp521r1_fe_impl_mul, Gfun(Ctypes.Internal f_secp521r1_fe_impl_mul)) ::
 (_secp521r1_fe_impl_sqr, Gfun(Ctypes.Internal f_secp521r1_fe_impl_sqr)) ::
 (_secp521r1_fe_impl_sqrn, Gfun(Ctypes.Internal f_secp521r1_fe_impl_sqrn)) ::
 (_secp521r1_fe_impl_cmov, Gfun(Ctypes.Internal f_secp521r1_fe_impl_cmov)) ::
 (_secp521r1_fe_impl_half, Gfun(Ctypes.Internal f_secp521r1_fe_impl_half)) ::
 (_secp521r1_fe_storage_cmov, Gfun(Ctypes.Internal f_secp521r1_fe_storage_cmov)) ::
 (_secp521r1_fe_impl_to_storage, Gfun(Ctypes.Internal f_secp521r1_fe_impl_to_storage)) ::
 (_secp521r1_fe_impl_from_storage, Gfun(Ctypes.Internal f_secp521r1_fe_impl_from_storage)) ::
 (_secp521r1_fe_from_signed62, Gfun(Ctypes.Internal f_secp521r1_fe_from_signed62)) ::
 (_secp521r1_fe_to_signed62, Gfun(Ctypes.Internal f_secp521r1_fe_to_signed62)) ::
 (_secp521r1_const_modinfo_fe, Gvar v_secp521r1_const_modinfo_fe) ::
 (_secp521r1_fe_impl_inv, Gfun(Ctypes.Internal f_secp521r1_fe_impl_inv)) ::
 (_secp521r1_fe_impl_inv_var, Gfun(Ctypes.Internal f_secp521r1_fe_impl_inv_var)) ::
 (_secp521r1_fe_clear, Gfun(Ctypes.Internal f_secp521r1_fe_clear)) ::
 (_secp521r1_fe_equal, Gfun(Ctypes.Internal f_secp521r1_fe_equal)) ::
 (_secp521r1_fe_sqrt, Gfun(Ctypes.Internal f_secp521r1_fe_sqrt)) ::
 (_secp521r1_fe_verify, Gfun(Ctypes.Internal f_secp521r1_fe_verify)) ::
 (_secp521r1_fe_verify_magnitude, Gfun(Ctypes.Internal f_secp521r1_fe_verify_magnitude)) ::
 (_secp521r1_scalar_order, Gvar v_secp521r1_scalar_order) ::
 (_secp521r1_scalar_order_c, Gvar v_secp521r1_scalar_order_c) ::
 (_secp521r1_scalar_order_half, Gvar v_secp521r1_scalar_order_half) ::
 (_secp521r1_scalar_copy, Gfun(Ctypes.Internal f_secp521r1_scalar_copy)) ::
 (_secp521r1_scalar_set_int, Gfun(Ctypes.Internal f_secp521r1_scalar_set_int)) ::
 (_secp521r1_scalar_get_bits_limb32, Gfun(Ctypes.Internal f_secp521r1_scalar_get_bits_limb32)) ::
 (_secp521r1_scalar_get_bits_var, Gfun(Ctypes.Internal f_secp521r1_scalar_get_bits_var)) ::
 (_secp521r1_scalar_check_overflow, Gfun(Ctypes.Internal f_secp521r1_scalar_check_overflow)) ::
 (_secp521r1_scalar_reduce, Gfun(Ctypes.Internal f_secp521r1_scalar_reduce)) ::
 (_secp521r1_scalar_add, Gfun(Ctypes.Internal f_secp521r1_scalar_add)) ::
 (_secp521r1_scalar_set_b66, Gfun(Ctypes.Internal f_secp521r1_scalar_set_b66)) ::
 (_secp521r1_scalar_get_b66, Gfun(Ctypes.Internal f_secp521r1_scalar_get_b66)) ::
 (_secp521r1_scalar_is_zero, Gfun(Ctypes.Internal f_secp521r1_scalar_is_zero)) ::
 (_secp521r1_scalar_negate, Gfun(Ctypes.Internal f_secp521r1_scalar_negate)) ::
 (_secp521r1_scalar_half, Gfun(Ctypes.Internal f_secp521r1_scalar_half)) ::
 (_secp521r1_scalar_fold, Gfun(Ctypes.Internal f_secp521r1_scalar_fold)) ::
 (_secp521r1_scalar_reduce_512, Gfun(Ctypes.Internal f_secp521r1_scalar_reduce_512)) ::
 (_secp521r1_scalar_mul_512, Gfun(Ctypes.Internal f_secp521r1_scalar_mul_512)) ::
 (_secp521r1_scalar_mul, Gfun(Ctypes.Internal f_secp521r1_scalar_mul)) ::
 (_secp521r1_scalar_split_261, Gfun(Ctypes.Internal f_secp521r1_scalar_split_261)) ::
 (_secp521r1_scalar_eq, Gfun(Ctypes.Internal f_secp521r1_scalar_eq)) ::
 (_secp521r1_scalar_cmov, Gfun(Ctypes.Internal f_secp521r1_scalar_cmov)) ::
 (_secp521r1_scalar_one, Gvar v_secp521r1_scalar_one) ::
 (_secp521r1_scalar_clear, Gfun(Ctypes.Internal f_secp521r1_scalar_clear)) ::
 (_secp521r1_scalar_set_b66_seckey, Gfun(Ctypes.Internal f_secp521r1_scalar_set_b66_seckey)) ::
 (_secp521r1_scalar_verify, Gfun(Ctypes.Internal f_secp521r1_scalar_verify)) ::
 (_secp521r1_ge_const_g, Gvar v_secp521r1_ge_const_g) ::
 (_secp521r1_fe_const_b, Gvar v_secp521r1_fe_const_b) ::
 (_secp521r1_ge_verify, Gfun(Ctypes.Internal f_secp521r1_ge_verify)) ::
 (_secp521r1_gej_verify, Gfun(Ctypes.Internal f_secp521r1_gej_verify)) ::
 (_secp521r1_ge_impl_set_gej_zinv, Gfun(Ctypes.Internal f_secp521r1_ge_impl_set_gej_zinv)) ::
 (_secp521r1_ge_set_gej_zinv, Gfun(Ctypes.Internal f_secp521r1_ge_set_gej_zinv)) ::
 (_secp521r1_ge_impl_set_xy, Gfun(Ctypes.Internal f_secp521r1_ge_impl_set_xy)) ::
 (_secp521r1_ge_set_xy, Gfun(Ctypes.Internal f_secp521r1_ge_set_xy)) ::
 (_secp521r1_ge_impl_is_infinity, Gfun(Ctypes.Internal f_secp521r1_ge_impl_is_infinity)) ::
 (_secp521r1_ge_is_infinity, Gfun(Ctypes.Internal f_secp521r1_ge_is_infinity)) ::
 (_secp521r1_ge_impl_neg, Gfun(Ctypes.Internal f_secp521r1_ge_impl_neg)) ::
 (_secp521r1_ge_neg, Gfun(Ctypes.Internal f_secp521r1_ge_neg)) ::
 (_secp521r1_ge_impl_set_gej, Gfun(Ctypes.Internal f_secp521r1_ge_impl_set_gej)) ::
 (_secp521r1_ge_set_gej, Gfun(Ctypes.Internal f_secp521r1_ge_set_gej)) ::
 (_secp521r1_ge_impl_set_gej_var, Gfun(Ctypes.Internal f_secp521r1_ge_impl_set_gej_var)) ::
 (_secp521r1_ge_set_gej_var, Gfun(Ctypes.Internal f_secp521r1_ge_set_gej_var)) ::
 (_secp521r1_ge_impl_set_all_gej_var, Gfun(Ctypes.Internal f_secp521r1_ge_impl_set_all_gej_var)) ::
 (_secp521r1_ge_set_all_gej_var, Gfun(Ctypes.Internal f_secp521r1_ge_set_all_gej_var)) ::
 (_secp521r1_gej_set_infinity, Gfun(Ctypes.Internal f_secp521r1_gej_set_infinity)) ::
 (_secp521r1_ge_set_infinity, Gfun(Ctypes.Internal f_secp521r1_ge_set_infinity)) ::
 (_secp521r1_gej_clear, Gfun(Ctypes.Internal f_secp521r1_gej_clear)) ::
 (_secp521r1_ge_clear, Gfun(Ctypes.Internal f_secp521r1_ge_clear)) ::
 (_secp521r1_ge_copy, Gfun(Ctypes.Internal f_secp521r1_ge_copy)) ::
 (_secp521r1_gej_copy, Gfun(Ctypes.Internal f_secp521r1_gej_copy)) ::
 (_secp521r1_ge_impl_set_xo_var, Gfun(Ctypes.Internal f_secp521r1_ge_impl_set_xo_var)) ::
 (_secp521r1_ge_set_xo_var, Gfun(Ctypes.Internal f_secp521r1_ge_set_xo_var)) ::
 (_secp521r1_gej_impl_set_ge, Gfun(Ctypes.Internal f_secp521r1_gej_impl_set_ge)) ::
 (_secp521r1_gej_set_ge, Gfun(Ctypes.Internal f_secp521r1_gej_set_ge)) ::
 (_secp521r1_gej_impl_eq_var, Gfun(Ctypes.Internal f_secp521r1_gej_impl_eq_var)) ::
 (_secp521r1_gej_eq_var, Gfun(Ctypes.Internal f_secp521r1_gej_eq_var)) ::
 (_secp521r1_gej_impl_eq_ge_var, Gfun(Ctypes.Internal f_secp521r1_gej_impl_eq_ge_var)) ::
 (_secp521r1_gej_eq_ge_var, Gfun(Ctypes.Internal f_secp521r1_gej_eq_ge_var)) ::
 (_secp521r1_ge_impl_eq_var, Gfun(Ctypes.Internal f_secp521r1_ge_impl_eq_var)) ::
 (_secp521r1_ge_eq_var, Gfun(Ctypes.Internal f_secp521r1_ge_eq_var)) ::
 (_secp521r1_gej_impl_neg, Gfun(Ctypes.Internal f_secp521r1_gej_impl_neg)) ::
 (_secp521r1_gej_neg, Gfun(Ctypes.Internal f_secp521r1_gej_neg)) ::
 (_secp521r1_gej_impl_is_infinity, Gfun(Ctypes.Internal f_secp521r1_gej_impl_is_infinity)) ::
 (_secp521r1_gej_is_infinity, Gfun(Ctypes.Internal f_secp521r1_gej_is_infinity)) ::
 (_secp521r1_ge_impl_is_valid_var, Gfun(Ctypes.Internal f_secp521r1_ge_impl_is_valid_var)) ::
 (_secp521r1_ge_is_valid_var, Gfun(Ctypes.Internal f_secp521r1_ge_is_valid_var)) ::
 (_secp521r1_gej_impl_double, Gfun(Ctypes.Internal f_secp521r1_gej_impl_double)) ::
 (_secp521r1_gej_double, Gfun(Ctypes.Internal f_secp521r1_gej_double)) ::
 (_secp521r1_gej_impl_double_var, Gfun(Ctypes.Internal f_secp521r1_gej_impl_double_var)) ::
 (_secp521r1_gej_double_var, Gfun(Ctypes.Internal f_secp521r1_gej_double_var)) ::
 (_secp521r1_gej_impl_add_var, Gfun(Ctypes.Internal f_secp521r1_gej_impl_add_var)) ::
 (_secp521r1_gej_add_var, Gfun(Ctypes.Internal f_secp521r1_gej_add_var)) ::
 (_secp521r1_gej_impl_add_ge_var, Gfun(Ctypes.Internal f_secp521r1_gej_impl_add_ge_var)) ::
 (_secp521r1_gej_add_ge_var, Gfun(Ctypes.Internal f_secp521r1_gej_add_ge_var)) ::
 (_secp521r1_gej_impl_add_ge, Gfun(Ctypes.Internal f_secp521r1_gej_impl_add_ge)) ::
 (_secp521r1_gej_add_ge, Gfun(Ctypes.Internal f_secp521r1_gej_add_ge)) ::
 (_secp521r1_gej_impl_rescale, Gfun(Ctypes.Internal f_secp521r1_gej_impl_rescale)) ::
 (_secp521r1_gej_rescale, Gfun(Ctypes.Internal f_secp521r1_gej_rescale)) ::
 (_secp521r1_ge_impl_to_storage, Gfun(Ctypes.Internal f_secp521r1_ge_impl_to_storage)) ::
 (_secp521r1_ge_to_storage, Gfun(Ctypes.Internal f_secp521r1_ge_to_storage)) ::
 (_secp521r1_ge_from_storage, Gfun(Ctypes.Internal f_secp521r1_ge_from_storage)) ::
 (_secp521r1_ge_storage_cmov, Gfun(Ctypes.Internal f_secp521r1_ge_storage_cmov)) ::
 (_secp521r1_ge_impl_is_in_correct_subgroup, Gfun(Ctypes.Internal f_secp521r1_ge_impl_is_in_correct_subgroup)) ::
 (_secp521r1_ge_is_in_correct_subgroup, Gfun(Ctypes.Internal f_secp521r1_ge_is_in_correct_subgroup)) ::
 (_secp521r1_ge_impl_to_bytes, Gfun(Ctypes.Internal f_secp521r1_ge_impl_to_bytes)) ::
 (_secp521r1_ge_to_bytes, Gfun(Ctypes.Internal f_secp521r1_ge_to_bytes)) ::
 (_secp521r1_ge_impl_from_bytes, Gfun(Ctypes.Internal f_secp521r1_ge_impl_from_bytes)) ::
 (_secp521r1_ge_from_bytes, Gfun(Ctypes.Internal f_secp521r1_ge_from_bytes)) ::
 (_secp521r1_pre_g, Gvar v_secp521r1_pre_g) ::
 (_secp521r1_pre_g_261, Gvar v_secp521r1_pre_g_261) ::
 (_secp521r1_ecmult_odd_multiples_table_gej, Gfun(Ctypes.Internal f_secp521r1_ecmult_odd_multiples_table_gej)) ::
 (_secp521r1_ecmult_table_verify, Gfun(Ctypes.Internal f_secp521r1_ecmult_table_verify)) ::
 (_secp521r1_ecmult_table_get_ge, Gfun(Ctypes.Internal f_secp521r1_ecmult_table_get_ge)) ::
 (_secp521r1_ecmult_table_get_ge_storage, Gfun(Ctypes.Internal f_secp521r1_ecmult_table_get_ge_storage)) ::
 (_secp521r1_ecmult_wnaf, Gfun(Ctypes.Internal f_secp521r1_ecmult_wnaf)) ::
 (_secp521r1_ecmult_wnaf_small, Gfun(Ctypes.Internal f_secp521r1_ecmult_wnaf_small)) ::
 (_secp521r1_ecmult_strauss_wnaf, Gfun(Ctypes.Internal f_secp521r1_ecmult_strauss_wnaf)) ::
 (_secp521r1_ecmult, Gfun(Ctypes.Internal f_secp521r1_ecmult)) ::
 (_secp256k1_sha256_initialize, Gfun(Ctypes.Internal f_secp256k1_sha256_initialize)) ::
 (_secp256k1_sha256_initialize_midstate, Gfun(Ctypes.Internal f_secp256k1_sha256_initialize_midstate)) ::
 (_secp256k1_sha256_transform_impl, Gfun(Ctypes.Internal f_secp256k1_sha256_transform_impl)) ::
 (_secp256k1_sha256_transform, Gfun(Ctypes.Internal f_secp256k1_sha256_transform)) ::
 (_secp256k1_sha256_write, Gfun(Ctypes.Internal f_secp256k1_sha256_write)) ::
 (_pad, Gvar v_pad) ::
 (_secp256k1_sha256_finalize, Gfun(Ctypes.Internal f_secp256k1_sha256_finalize)) ::
 (_secp256k1_sha256_initialize_tagged, Gfun(Ctypes.Internal f_secp256k1_sha256_initialize_tagged)) ::
 (_secp256k1_sha256_clear, Gfun(Ctypes.Internal f_secp256k1_sha256_clear)) ::
 (_secp521r1_ecmult_gen_prec_table, Gvar v_secp521r1_ecmult_gen_prec_table) ::
 (_secp521r1_ecmult_gen_context_is_built, Gfun(Ctypes.Internal f_secp521r1_ecmult_gen_context_is_built)) ::
 (_secp521r1_ecmult_gen_gej, Gfun(Ctypes.Internal f_secp521r1_ecmult_gen_gej)) ::
 (_secp521r1_ecmult_gen_ge, Gfun(Ctypes.Internal f_secp521r1_ecmult_gen_ge)) ::
 (_secp256k1_declassify, Gfun(Ctypes.Internal f_secp256k1_declassify)) ::
 (_secp521r1_pubkey_load, Gfun(Ctypes.Internal f_secp521r1_pubkey_load)) ::
 (_secp521r1_pubkey_save, Gfun(Ctypes.Internal f_secp521r1_pubkey_save)) ::
 (_secp521r1_seckey_parse, Gfun(Ctypes.Internal f_secp521r1_seckey_parse)) ::
 (_secp521r1_seckey_serialize, Gfun(Ctypes.Internal f_secp521r1_seckey_serialize)) ::
 (_secp521r1_ec_seckey_verify, Gfun(Ctypes.Internal f_secp521r1_ec_seckey_verify)) ::
 (_secp521r1_ec_pubkey_create_helper, Gfun(Ctypes.Internal f_secp521r1_ec_pubkey_create_helper)) ::
 (_midstate_aux, Gvar v_midstate_aux) ::
 (_secp521r1_nonce_sha256_tagged_aux, Gfun(Ctypes.Internal f_secp521r1_nonce_sha256_tagged_aux)) ::
 (_midstate_nonce, Gvar v_midstate_nonce) ::
 (_secp521r1_nonce_sha256_tagged, Gfun(Ctypes.Internal f_secp521r1_nonce_sha256_tagged)) ::
 (_midstate_challenge, Gvar v_midstate_challenge) ::
 (_secp521r1_schnorrsig_sha256_tagged, Gfun(Ctypes.Internal f_secp521r1_schnorrsig_sha256_tagged)) ::
 (_secp521r1_sha256_copy, Gfun(Ctypes.Internal f_secp521r1_sha256_copy)) ::
 (_secp521r1_xsha256_finalize, Gfun(Ctypes.Internal f_secp521r1_xsha256_finalize)) ::
 (_zero_aux, Gvar v_zero_aux) ::
 (_secp521r1_nonce_derive, Gfun(Ctypes.Internal f_secp521r1_nonce_derive)) ::
 (_secp521r1_scalar_set_b32, Gfun(Ctypes.Internal f_secp521r1_scalar_set_b32)) ::
 (_secp521r1_point_serialize, Gfun(Ctypes.Internal f_secp521r1_point_serialize)) ::
 (_secp521r1_point_parse_x, Gfun(Ctypes.Internal f_secp521r1_point_parse_x)) ::
 (_secp521r1_ec_pubkey_parse, Gfun(Ctypes.Internal f_secp521r1_ec_pubkey_parse)) ::
 (_secp521r1_ec_pubkey_serialize, Gfun(Ctypes.Internal f_secp521r1_ec_pubkey_serialize)) ::
 (_secp521r1_keypair_save, Gfun(Ctypes.Internal f_secp521r1_keypair_save)) ::
 (_secp521r1_keypair_seckey_load, Gfun(Ctypes.Internal f_secp521r1_keypair_seckey_load)) ::
 (_secp521r1_keypair_load, Gfun(Ctypes.Internal f_secp521r1_keypair_load)) ::
 (_secp521r1_keypair_create, Gfun(Ctypes.Internal f_secp521r1_keypair_create)) ::
 (_secp521r1_keypair_sec, Gfun(Ctypes.Internal f_secp521r1_keypair_sec)) ::
 (_secp521r1_keypair_pub, Gfun(Ctypes.Internal f_secp521r1_keypair_pub)) ::
 (_secp521r1_schnorrsig_challenge, Gfun(Ctypes.Internal f_secp521r1_schnorrsig_challenge)) ::
 (_secp521r1_schnorrsig_serialize, Gfun(Ctypes.Internal f_secp521r1_schnorrsig_serialize)) ::
 (_secp521r1_schnorrsig_parse, Gfun(Ctypes.Internal f_secp521r1_schnorrsig_parse)) ::
 (_secp521r1_schnorrsig_sign_inner, Gfun(Ctypes.Internal f_secp521r1_schnorrsig_sign_inner)) ::
 (_secp521r1_schnorrsig_sign, Gfun(Ctypes.Internal f_secp521r1_schnorrsig_sign)) ::
 (_secp521r1_schnorrsig_verify, Gfun(Ctypes.Internal f_secp521r1_schnorrsig_verify)) ::
 (_secp521r1_verif_roots, Gvar v_secp521r1_verif_roots) :: nil).

Definition prog_ext : Clight.program :=
  Clightdefs.mkprogram composites global_definitions_ext public_idents _main Logic.I.

(** [prog_ext] has the definitions of [prog], in the same order, except those of the
    functions that are not verified; in their place it has external functions of the
    same type. *)
Definition assumed_ids : list ident := [_secp256k1_memzero_explicit].
Definition not_assumed (d : ident * globdef Clight.fundef type) : bool :=
  negb (existsb (Pos.eqb (fst d)) assumed_ids).
Definition is_external (d : ident * globdef Clight.fundef type) : bool :=
  match snd d with Gfun (Ctypes.External (EF_external _ _) _ _ _) => true | _ => false end.
Definition fun_type (d : ident * globdef Clight.fundef type) : option type :=
  match snd d with Gfun fd => Some (type_of_fundef fd) | Gvar _ => None end.
Lemma prog_ext_defs :
  Forall2 (fun d' d => fst d' = fst d /\
                       (not_assumed d' = true -> d' = d) /\
                       (not_assumed d' = false ->
                        is_external d' = true /\ fun_type d' = fun_type d))
    global_definitions_ext global_definitions.
Proof.
  unfold global_definitions_ext, global_definitions.
  repeat (apply Forall2_cons;
    [ split; [ reflexivity | split;
        [ first [ intros _; reflexivity
                | let H := fresh in intro H; vm_compute in H; discriminate H ]
        | first [ let H := fresh in
                  intro H; unfold not_assumed in H; cbn [fst] in H; vm_compute in H;
                  discriminate H
                | intros _; split; reflexivity ] ] ] | ]).
  apply Forall2_nil.
Qed.

(** * The parts of the proof

    Part [k] (all_part_k.v) is about the functions number [off], ..., [off + n - 1] of the
    program, for its [off] and [n]: [semax_func Vprog Gfull (Genv.globalenv prog_ext)
    (funs_slice off n) (G_slice off n)]. *)
Definition funs_slice (off n : nat) : list (ident * Clight.fundef) :=
  firstn n (skipn off (prog_funct prog_ext)).

Lemma prog_ext_norepet : list_norepet (prog_defs_names prog_ext).
Proof. apply compute_list_norepet_e. reflexivity. Qed.

Lemma funs_slice_in_ge (off n : nat) :
  Forall (fun_in_ge (Genv.globalenv prog_ext)) (funs_slice off n).
Proof.
  apply Forall_forall. intros x Hin. apply In_firstn_skipn in Hin.
  pose proof (prog_funct_in_ge prog_ext prog_ext_norepet) as H.
  rewrite Forall_forall in H. apply H. exact Hin.
Qed.

(** * The specifications *)

Definition Gall : funspecs :=
  int128_specs ++ fe_inner_specs ++ i128s_specs ++ modinv_inner_specs ++ modinv_specs ++ fe_specs ++
  group_specs ++ cl_specs ++ by_specs ++ sc_helper_specs ++ scalar_specs ++ ecmult_specs ++
  rotr32_specs ++ ecmult_gen_specs ++ hash_specs ++ schnorr_specs ++
  [memcpy_memvals_spec; mem_bytes.memset_spec] ++
  [i128_spec.umul128_spec;
   spec_inv_signed62.fe_from_signed62_spec;
   spec_inv_signed62.fe_to_signed62_spec;
   gb_spec.ge_set_all_gej_var_impl_spec;
   gb_spec.ge_set_all_gej_var_spec;
   verif_gs_clear.gej_clear_spec;
   verif_gs_clear.ge_clear_spec;
   verif_gs_storage.ge_is_in_correct_subgroup_spec].

(** [Gall], with a specification that says nothing for every other function. *)
Definition Gfull : funspecs := ltac:(old_with_library prog_ext Gall).

(** What [Gfull] is, as a statement: the specification of [Gall] for every function of the
    program that has one there, in the order of the program, and [vacuous_funspec] for the
    others ([augment_funspecs'] of Verifiable C; [Some] says that every specification of
    [Gall] is one of a function of the program, and that no function has two). *)
Lemma Gfull_eq : augment_funspecs' (prog_funct prog_ext) Gall = Some Gfull.
Proof. reflexivity. Qed.

Definition G_slice (off n : nat) : funspecs := firstn n (skipn off Gfull).

Lemma funs_length : length (prog_funct prog_ext) = length Gfull.
Proof. reflexivity. Qed.

Lemma Gfull_norepet : list_norepet (map fst Vprog ++ map fst Gfull).
Proof. apply compute_list_norepet_e. reflexivity. Qed.

(** How all_correct.v puts the parts together: [slices_begin], then [slices_app] with every
    part in the order of the program, then [slices_end]. *)
Section Slices.

Context {Espec : OracleKind}.

Lemma slices_begin :
  semax_func Vprog Gfull (Genv.globalenv prog_ext)
    (skipn 0 (prog_funct prog_ext)) (skipn 0 Gfull) ->
  semax_func Vprog Gfull (Genv.globalenv prog_ext) (prog_funct prog_ext) Gfull.
Proof. intros H. exact H. Qed.

Lemma slices_app (off n : nat) :
  semax_func Vprog Gfull (Genv.globalenv prog_ext) (funs_slice off n) (G_slice off n) ->
  semax_func Vprog Gfull (Genv.globalenv prog_ext)
    (skipn (n + off) (prog_funct prog_ext)) (skipn (n + off) Gfull) ->
  semax_func Vprog Gfull (Genv.globalenv prog_ext)
    (skipn off (prog_funct prog_ext)) (skipn off Gfull).
Proof. apply semax_func_slice_app. exact funs_length. Qed.

Lemma slices_end (off : nat) :
  length (prog_funct prog_ext) = off ->
  semax_func Vprog Gfull (Genv.globalenv prog_ext)
    (skipn off (prog_funct prog_ext)) (skipn off Gfull).
Proof. apply semax_func_slice_end. exact funs_length. Qed.

End Slices.

(** * Tactics for the parts

    A part starts with [part_start], which writes the two slices as lists and puts
    [HF : Forall (fun_in_ge ge) (the functions)] in the context. Then there is one tactic for
    every function of the slice, in order, and [apply semax_func_nil] at the end. These
    tactics are the ones of Verifiable C ([semax_func_cons] and the like) with two changes:
    the function is found in the global environment by [HF] and not by a computation, and
    [tycontext_subVG] is proved by [subVG_part]. *)
Ltac part_start :=
  lazymatch goal with
  | |- semax_func _ _ ?ge (funs_slice ?off ?n) ?Gs =>
      let HF := fresh "HF" in
      pose proof (funs_slice_in_ge off n) as HF;
      let fs := eval cbv beta iota zeta delta [firstn skipn prog_funct' global_definitions_ext]
                in (firstn n (skipn off (prog_funct' global_definitions_ext))) in
      change (funs_slice off n) with fs in HF |- *;
      let Gs' := eval cbv beta iota zeta delta [G_slice firstn skipn Gfull] in Gs in
      change Gs with Gs';
      let ge' := fresh "ge" in
      set (ge' := ge) in *; clearbody ge'
  | |- _ => fail "part_start: the goal is not semax_func for a slice"
  end.

(** Runs [tac Hs Hb] with [Hs : Genv.find_symbol ge id = Some b] and
    [Hb : Genv.find_funct_ptr ge b = Some fd] for the first function [(id, fd)] of the list. *)
Ltac part_next tac :=
  lazymatch goal with
  | HF : Forall (fun_in_ge _) (_ :: _) |- _ =>
      let b := fresh "b" in
      let Hs := fresh "Hs" in
      let Hb := fresh "Hb" in
      apply fun_in_ge_cons in HF; destruct HF as [(b & Hs & Hb) HF];
      cbn [fst snd] in Hs, Hb;
      tac Hs Hb;
      clear b Hs Hb
  | |- _ => fail "part_next: no function is left"
  end.

(** Every specification of the list is the one that [Gfull] has for its function. *)
Ltac part_subVG_specs :=
  lazymatch goal with
  | |- Forall _ nil => apply Forall_nil
  | |- Forall _ (?x :: _) =>
      apply Forall_cons;
      [ first [ reflexivity
              | fail 100 "part_subVG: the list of specifications of the lemma has" x
                         "and Gfull has another specification for this function, or none" ]
      | part_subVG_specs ]
  | |- Forall _ ?l =>
      let l' := eval hnf in l in
      lazymatch l' with
      | nil => idtac
      | _ :: _ => idtac
      | _ => fail 100 "part_subVG: not a list of specifications:" l
      end;
      change l with l'; part_subVG_specs
  end.

(** [tycontext_subVG] for the specifications that the lemma [L] is stated with, once for each
    list of specifications. *)
Ltac part_subVG L :=
  lazymatch goal with
  | |- semax_func ?V2 ?G2 _ _ _ =>
      lazymatch type of L with
      | semax_body ?V1 ?G1 _ _ =>
          lazymatch goal with
          | H : tycontext_subVG V1 G1 V2 G2 |- _ => idtac
          | _ =>
              let H := fresh "HsubVG" in
              assert (H : tycontext_subVG V1 G1 V2 G2)
                by (tryif constr_eq G1 G2
                    then apply subVG_refl
                    else (apply subVG_part; [ apply Gfull_norepet | part_subVG_specs ]))
          end
      | ?T => fail "part_subVG: not a semax_body lemma:" T
      end
  end.

(** A function with the proof [L : semax_body Vprog G1 f spec]. *)
Ltac part_body L :=
  part_subVG L;
  part_next ltac:(fun Hs Hb =>
    eapply semax_func_cons;
    [ reflexivity
    | repeat apply Forall_cons; try apply Forall_nil; try computable; reflexivity
    | unfold var_sizes_ok; repeat constructor; try (simpl; rep_lia)
    | reflexivity | exact Hs | exact Hb
    | try solve [apply L]; apply_semax_body L
    | ]).

(** An external function with a specification: [H : external_ok ef (snd spec)], and [tc]
    proves what is left of the condition on the type of the result. *)
Ltac part_external H tc :=
  part_next ltac:(fun Hs Hb =>
    eapply semax_func_cons_ext;
    [ reflexivity | reflexivity | left; reflexivity
    | solve [semax_func_cons_ext_tc; tc]
    | exact Hs | exact Hb | exact H | ]).

(** A function that is assumed (an external function of [prog_ext]). *)
Ltac part_assumed H :=
  part_external H
    ltac:(repeat (rewrite exp_unfold; apply exp_left; intro);
          try solve [apply typecheck_return_value; simpl; auto]).

(** A function with a body and without a specification. *)
Ltac part_vacuous_int :=
  part_next ltac:(fun Hs Hb =>
    eapply semax_func_cons_int_vacuous;
    [ reflexivity | reflexivity | exact Hs | exact Hb
    | repeat apply Forall_cons; try apply Forall_nil; try computable; reflexivity
    | apply compute_list_norepet_e; reflexivity
    | apply compute_list_norepet_e; reflexivity
    | unfold var_sizes_ok; repeat constructor; try (simpl; rep_lia)
    | ]).

(** An external function without a specification. *)
Ltac part_vacuous_ext :=
  part_next ltac:(fun Hs Hb =>
    eapply semax_func_cons_ext_vacuous;
    [ reflexivity | reflexivity | exact Hs | exact Hb | ]).
