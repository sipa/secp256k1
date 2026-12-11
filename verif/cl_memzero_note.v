(** secp256k1_memzero_explicit: why Verifiable C cannot verify its body, and what it can verify.
    Nothing here is used by the other proofs, which assume [memzero_explicit_spec]. *)
Require Import fv521.base fv521.cl_spec.

Definition Gprog : funspecs := memset_spec :: cl_specs.

Definition t_memset : type :=
  Tfunction (tptr tvoid :: tint :: tulong :: nil) (tptr tvoid) cc_default.

(** The function is [volatile_memset = memset; volatile_memset(ptr, 0, len);]. The right-hand
    side of the assignment is the function designator, of function type: CompCert leaves out the
    conversion to a pointer to the function. *)
Lemma memzero_explicit_body :
  fn_body f_secp256k1_memzero_explicit =
  Ssequence
    (Sset _volatile_memset (Evar _memset t_memset))
    (Scall None (Etempvar _volatile_memset (tptr t_memset))
       [Etempvar _ptr (tptr tvoid); Econst_int (Int.repr 0) tint; Etempvar _len tulong]).
Proof. reflexivity. Qed.

(** The rules for an assignment [id = e] to a temporary of type [t] that do not need [e] to be a
    cast or a comparison are [semax_set], [semax_set_forward] and [semax_load]. The first two have
    the precondition [tc_temp_id id (typeof e) Delta e], which is false unless
    [is_neutral_cast (implicit_deref (typeof e)) t = true]; the third needs
    [is_neutral_cast (typeof e) t = true]. Neither holds for a function type and a pointer type. *)
Lemma memzero_explicit_set_cast :
  is_neutral_cast (implicit_deref (typeof (Evar _memset t_memset))) (tptr t_memset) = false.
Proof. reflexivity. Qed.

Lemma memzero_explicit_load_cast :
  is_neutral_cast (typeof (Evar _memset t_memset)) (tptr t_memset) = false.
Proof. reflexivity. Qed.

Lemma memzero_explicit_tc_temp_id : forall rho,
  tc_temp_id _volatile_memset (typeof (Evar _memset t_memset))
    (func_tycontext f_secp256k1_memzero_explicit Vprog Gprog nil) (Evar _memset t_memset) rho
  = FF.
Proof. intros. reflexivity. Qed.

(** The values of the global identifiers are available in every function body. *)
Lemma semax_gvars : forall {Espec : OracleKind} {CS : compspecs} Delta P Q R c Post,
  (forall gv : globals, semax Delta (PROPx P (LOCALx (gvars gv :: Q) (SEPx R))) c Post) ->
  semax Delta (PROPx P (LOCALx Q (SEPx R))) c Post.
Proof.
  intros.
  apply semax_pre with (EX gv : globals, PROPx P (LOCALx (gvars gv :: Q) (SEPx R))).
  - intro rho. unfold PROPx, LOCALx, SEPx, local, lift1. simpl.
    Exists (globals_of_env rho). unfold_lift. simpl.
    normalize.
    apply andp_right; [apply prop_right; split; [reflexivity | assumption] | apply derives_refl].
  - apply extract_exists_pre. assumption.
Qed.

(** The function as clightgen translates it when the C code is
    [volatile_memset = &memset] instead of [volatile_memset = memset]. *)
Definition f_memzero_explicit_addrof := {|
  fn_return := tvoid;
  fn_callconv := cc_default;
  fn_params := ((_ptr, (tptr tvoid)) :: (_len, tulong) :: nil);
  fn_vars := nil;
  fn_temps := ((_volatile_memset, tptr t_memset) :: nil);
  fn_body :=
    Ssequence
      (Sset _volatile_memset (Eaddrof (Evar _memset t_memset) (tptr t_memset)))
      (Scall None (Etempvar _volatile_memset (tptr t_memset))
         [Etempvar _ptr (tptr tvoid); Econst_int (Int.repr 0) tint; Etempvar _len tulong])
|}.

(** That function satisfies [memzero_explicit_spec], given [memset_spec]. *)
Lemma body_memzero_explicit_addrof :
  semax_body Vprog Gprog f_memzero_explicit_addrof memzero_explicit_spec.
Proof.
  start_function.
  apply semax_gvars; intro gv.
  make_func_ptr _memset.
  forward.
  forward_call (ptr, Int.repr 0, len, sh).
  sep_apply func_ptr'_emp. entailer!.
Qed.
