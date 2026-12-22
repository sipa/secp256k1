(** All proofs together. Written by gen_all.py; do not edit.

    [all_correct] is the statement of Verifiable C that every function of the program
    [prog_ext] satisfies its specification in [Gfull], if the functions that it calls do:
    the specifications of [Gall] for the 200 functions with a proof and for the external
    functions of the hypotheses, and specifications that say nothing ([vacuous_funspec])
    for all other functions.

    [prog_ext] is the program [prog] of fe_ge.v in which the function that is not
    verified (secp256k1_memzero_explicit) is
    an external function: its definition is replaced by a declaration.

    These definitions are in all_defs.v. The proof is in 9 parts, all_part_01.v to
    all_part_09.v, each for the functions of one slice of the program. *)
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
Require Import fv521.generated.all_defs.
Require fv521.generated.all_part_01.
Require fv521.generated.all_part_02.
Require fv521.generated.all_part_03.
Require fv521.generated.all_part_04.
Require fv521.generated.all_part_05.
Require fv521.generated.all_part_06.
Require fv521.generated.all_part_07.
Require fv521.generated.all_part_08.
Require fv521.generated.all_part_09.

Section Correct.

Context {Espec : OracleKind}.

(** The assumptions. *)
Hypothesis H_memcpy :
  external_ok (EF_external "memcpy"
                 (mksignature (AST.Xptr :: AST.Xptr :: AST.Xlong :: nil) AST.Xptr cc_default))
              (snd memcpy_memvals_spec).
Hypothesis H_memset :
  external_ok (EF_external "memset"
                 (mksignature (AST.Xptr :: AST.Xint :: AST.Xlong :: nil) AST.Xptr cc_default))
              (snd mem_bytes.memset_spec).
Hypothesis H_secp256k1_memzero_explicit :
  external_ok (EF_external "secp256k1_memzero_explicit"
                 (mksignature (AST.Xptr :: AST.Xlong :: nil) AST.Xvoid cc_default))
              (snd memzero_explicit_spec).

Theorem all_correct :
  semax_func Vprog Gfull (Genv.globalenv prog_ext) (prog_funct prog_ext) Gfull.
Proof.
  apply slices_begin.
  apply (slices_app 0 79 (@all_part_01.part_01 Espec H_memcpy H_memset H_secp256k1_memzero_explicit)).
  apply (slices_app 79 23 (@all_part_02.part_02 Espec H_memcpy H_memset H_secp256k1_memzero_explicit)).
  apply (slices_app 102 23 (@all_part_03.part_03 Espec H_memcpy H_memset H_secp256k1_memzero_explicit)).
  apply (slices_app 125 23 (@all_part_04.part_04 Espec H_memcpy H_memset H_secp256k1_memzero_explicit)).
  apply (slices_app 148 23 (@all_part_05.part_05 Espec H_memcpy H_memset H_secp256k1_memzero_explicit)).
  apply (slices_app 171 23 (@all_part_06.part_06 Espec H_memcpy H_memset H_secp256k1_memzero_explicit)).
  apply (slices_app 194 23 (@all_part_07.part_07 Espec H_memcpy H_memset H_secp256k1_memzero_explicit)).
  apply (slices_app 217 23 (@all_part_08.part_08 Espec H_memcpy H_memset H_secp256k1_memzero_explicit)).
  apply (slices_app 240 20 (@all_part_09.part_09 Espec H_memcpy H_memset H_secp256k1_memzero_explicit)).
  apply slices_end. reflexivity.
Qed.

End Correct.

(** The hypotheses about the external functions hold when these are specified by their
    specifications: [Espec_ext] is the external specification of Verifiable C that is made
    of them. So these hypotheses of [all_correct] do not contradict each other, and for
    [Espec_ext] none of them is left. *)
Definition Gext : funspecs := [memcpy_memvals_spec; mem_bytes.memset_spec; memzero_explicit_spec].
Definition Espec_ext : OracleKind :=
  add_funspecs NullExtension.Espec (ext_link_prog prog_ext) Gext.

Theorem all_correct_ext :
  @semax_func Espec_ext Vprog Gfull CompSpecs (Genv.globalenv prog_ext) (prog_funct prog_ext) Gfull.
Proof.
  apply (@all_correct Espec_ext);
  (eapply semax_ext;
    [ apply from_elements_In; reflexivity
    | apply compute_funspecs_norepeat_e; reflexivity
    | reflexivity ]).
Qed.

(** The statement with its hypotheses, and the axioms that the theorems depend on. *)
Check @all_correct.
Print Assumptions all_correct_ext.
