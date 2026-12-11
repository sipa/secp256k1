(** Example of the use of gl_globals.v: a main function gets the constants of the C code from
    its precondition. The program has no main function, so this one is written here; it only
    returns 0. *)
Require Import fv521.base fv521.spec_fe fv521.spec_group.
Require Import fv521.gl_globals.

Definition f_example_main := {|
  fn_return := tint; fn_callconv := cc_default; fn_params := nil; fn_vars := nil;
  fn_temps := nil;
  fn_body := Sreturn (Some (Econst_int (Int.repr 0) tint)) |}.

Definition main_spec :=
 DECLARE _main
 WITH gv : globals
 PRE [ ] main_pre prog tt gv
 POST [ tint ] main_post prog gv.

Definition Gprog : funspecs := [main_spec].

Ltac expand_main_pre ::= expand_main_pre_consts.

Lemma body_example_main : semax_body Vprog Gprog f_example_main main_spec.
Proof.
  start_function.
  (* The constants are in the precondition. *)
  lazymatch goal with
  | |- semax _ (PROP ( ) LOCAL (gvars gv)
                SEP (has_ext tt; fe_one_rep gv; fe_const_b_rep gv; modinfo_fe_at gv;
                     sc_consts gv; ctz64_table_at gv; TT)) _ _ =>
      idtac
  end.
  forward.
Qed.
