(** All proofs together. Written by gen_all.py; do not edit.

    [all_correct] is the statement of Verifiable C that every function of the program
    [prog_ext] satisfies its specification in [Gfull], if the functions that it calls do:
    the specifications of [Gall] for the 17 functions with a proof and for the external
    functions of the hypotheses, and specifications that say nothing ([vacuous_funspec])
    for all other functions.

    [prog_ext] is the program [prog] of fe_ge.v: no function is assumed, so no definition
    is replaced by a declaration.

    These definitions are in all_defs.v. The proof is in 1 parts, all_part_01.v to
    all_part_01.v, each for the functions of one slice of the program. *)
Require Import fv521.base.
Require Import VST.floyd.extcall_lemmas.
Require Import fv521.spec_modinv_inner.
Require Import fv521.spec_modinv.
Require Import fv521.generated.all_defs.
Require fv521.generated.all_part_01.

Section Correct.

Context {Espec : OracleKind}.

(** The assumptions. *)

Theorem all_correct :
  semax_func Vprog Gfull (Genv.globalenv prog_ext) (prog_funct prog_ext) Gfull.
Proof.
  apply slices_begin.
  apply (slices_app 0 73 (@all_part_01.part_01 Espec)).
  apply slices_end. reflexivity.
Qed.

End Correct.

(** The hypotheses about the external functions hold when these are specified by their
    specifications: [Espec_ext] is the external specification of Verifiable C that is made
    of them. So these hypotheses of [all_correct] do not contradict each other, and for
    [Espec_ext] none of them is left. *)
Definition Gext : funspecs := [].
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
