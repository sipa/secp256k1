#!/usr/bin/env python3
"""Writes the theorem that puts the proofs of the functions together, and FUNCTIONS.md.

Usage: gen_all.py [--chunk N] [--assume-missing] [directory]
       gen_all.py --specs [name ...]

The functions of the program are taken from generated/fe_ge.v in their order, and the lemmas
"body_... : semax_body Vprog Gprog f_... spec" from the files verif_*.v. The functions whose
specifications are assumed (ASSUMED below) are made external functions: the theorem is about
the program prog_ext, which is the program of fe_ge.v with these definitions replaced by
declarations, and has as hypotheses that the external functions satisfy the specifications.

It is an error if any other function has a specification in one of the shared lists
(SPEC_LISTS) and no lemma: the script names all such functions, writes nothing and ends with
status 1. With --assume-missing it goes on instead, and each of these functions becomes a
hypothesis of the theorem, "semax_body Vprog Gfull f_... spec": what its lemma would say. They
are "not proved" in FUNCTIONS.md, which also lists all hypotheses. So is a function whose
lemma ends with "Admitted": the script warns about it and goes on, and the theorem depends on
the lemma as an axiom. (The script does not see what else is admitted in the files that a
lemma uses: "Print Assumptions all_correct_ext" at the end of all_correct.v is what says
which axioms the theorem depends on.)

The proof is written in parts, so that it can be compiled in parallel and no file is large.
These files and FUNCTIONS.md are written to the directory "generated":

  all_defs.v      the specifications Gall and Gfull, the program prog_ext, and the lemmas and
                  tactics that the parts use
  all_part_NN.v   lemma part_NN: the functions of one slice of the program satisfy their
                  specifications (semax_func for the slice); about CHUNK functions each
  all_correct.v   the theorems all_correct and all_correct_ext, from the parts

Files all_part_NN.v of an earlier run that are not written again are deleted, with their
compiled files. A file whose text does not change is not written again, so that make does not
compile it again.

The lemmas and the specifications that the script recognizes (comments are not read):

- "Lemma body_x : semax_body Vprog Gprog f_c spec." in a file verif_*.v, where Gprog is any
  name and spec is a name, with or without its module ("m.spec"). The lemma can have one
  premise of PREMISES ("premise -> semax_body ...").
- "Definition spec := DECLARE _c ..." and "Definition spec := (_c, ...)", also with the type
  "ident * funspec" before ":=", in any file but wip_*.v.
- The specification of a lemma can be another one than that of the shared list, such as a
  "spec'" that the file of the lemma or another file defines. The theorem then has the
  specification of the lemma for this function, and Gall is written with the list spelled
  out and this specification in the place of the other. The script says so ("NOTE"), and so
  does FUNCTIONS.md. Every lemma about a function that calls this one has to be stated with
  the same specification in its Gprog; if one has the specification of the shared list, its
  part does not compile (part_subVG says which specification it is). A lemma for a function
  that is in no shared list adds its specification to Gall.

With --specs nothing is written ("make specs"). The script prints the specifications instead,
for reading them without the proofs: for every function that has one, in the order of the
program, the definition as its file has it, with the comment that is directly before it. A
line before each one has the C function, its status as in FUNCTIONS.md (also when a lemma is
missing) and the file. Where a specification is a pair "(_c, name)", the definition of the
name is printed too, the first time. The names after --specs choose what is printed: C
functions or specifications, which can have * and ? ("secp521r1_fe_*"). It is the text of the
files, found as described above, and not what Rocq makes of it: nothing has to be compiled.

To extend this:
- More functions, more shared lists (SPEC_LISTS), more functions that are assumed (ASSUMED)
  or more external functions with a specification (EXTERNAL_SPECS): nothing else to do here.
  Every hypothesis is a premise of every part (section_head and SECTION_ARGS in main are the
  only places that know them), so it does not matter which part uses which.
"""
import fnmatch
import glob
import os
import re
import sys

# Functions that are not verified: why, and their types as CompCert writes them.
ASSUMED = {
    "secp256k1_memzero_explicit": {
        "why": "assigns the function memset to a pointer, which has no rule",
        "params": "(tptr tvoid) :: tulong :: nil", "ret": "tvoid",
        "sig": "mksignature (AST.Xptr :: AST.Xlong :: nil) AST.Xvoid cc_default",
    },
}
# Lemmas that have a premise, and the hypothesis of the theorem that provides it.
PREMISES = {
    "secp256k1_modinv64_521": "hdivsteps_converge",
}
# Premises that are theorems: premise -> (module, theorem). Used if the module exists.
PROVED_PREMISES = {
    "hdivsteps_converge": ("cv_converge", "hdivsteps_converge_holds"),
}
# The files with shared lists of specifications, and the lists.
SPEC_LISTS = [
    ("spec_int128", "int128_specs"),
    ("spec_fe_inner", "fe_inner_specs"),
    ("spec_modinv_inner", "i128s_specs"),
    ("spec_modinv_inner", "modinv_inner_specs"),
    ("spec_modinv", "modinv_specs"),
    ("spec_fe", "fe_specs"),
    ("spec_group", "group_specs"),
    ("cl_spec", "cl_specs"),
    ("by_spec", "by_specs"),
    ("spec_scalar", "sc_helper_specs"),
    ("spec_scalar", "scalar_specs"),
    ("spec_ecmult", "ecmult_specs"),
    ("spec_rotr32", "rotr32_specs"),
    ("spec_ecmult_gen", "ecmult_gen_specs"),
    ("spec_hash", "hash_specs"),
    ("spec_schnorr", "schnorr_specs"),
]
# The tactics for what the rule for an external function asks about the type of its result:
# RET_VALUE if it follows from the result that the specification names (an integer), RET_SEP
# with a lemma "memory of the postcondition |-- !! is_pointer_or_null result" if the result is
# a pointer that the memory of the postcondition is at.
RET_VALUE = ("ltac:(repeat (rewrite exp_unfold; apply exp_left; intro);\n"
             "          try solve [apply typecheck_return_value; simpl; auto])")
RET_SEP = "ltac:(apply typecheck_return_value_sep; cbn [fold_right_sepcon]; apply %s)"
# External functions with an assumed specification: module, specification, C name, and the
# tactic for the type of the result. Their types are read from fe_ge.v.
EXTERNAL_SPECS = [
    ("by_memvals", "memcpy_memvals_spec", "memcpy", RET_SEP % "memcpy_memvals_ret_ok"),
    ("mem_bytes", "memset_spec", "memset", RET_SEP % "memset_ret_ok"),
]
# The number of functions of one part, about: the functions are divided into equal parts of
# at most this many, not counting the external functions without a specification (they cost
# next to nothing and are in the first part). With the tactics of all_defs.v a function takes
# well under a second whatever the size of the program, so the value is not critical.
# Measured with the 222 functions of 2026-12 (164 with a body), "make -j 16", parts only:
#
#   --chunk   parts   slowest part   largest part   all parts (CPU)
#     12       14        6.1 s         0.72 GB          52 s
#     24        7        7.9 s         0.77 GB          37 s
#     41        5        8.9 s         0.85 GB          33 s     (33 functions each)
#    165        1       48 s           2.6 GB           47 s
#
# Besides the parts there are all_defs.v (50 s, nearly all for Gfull) and all_correct.v (35 s,
# nearly all for Print Assumptions); they do not depend on this number.
CHUNK = 24

# What all_defs.v needs that does not depend on the program.
GENERIC_LEMMAS = r"""(** * Lemmas that do not depend on the program *)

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
"""

# The comparison of prog_ext with prog.
PROG_EXT_DEFS = r"""Definition not_assumed (d : ident * globdef Clight.fundef type) : bool :=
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
"""

# The slices of the program.
SLICES_PROG = r"""(** * The parts of the proof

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
"""

# The slices of Gfull.
SLICES_SPECS = r"""(** What [Gfull] is, as a statement: the specification of [Gall] for every function of the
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
"""

# The tactics of the parts.
TACTICS = r"""(** * Tactics for the parts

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
"""

def read(path):
    with open(path) as f:
        return f.read()

def write_if_changed(path, text):
    """Writes the file unless it has this text already (make looks at the time)."""
    if os.path.exists(path) and read(path) == text:
        return
    with open(path, "w") as f:
        f.write(text)

def strip_comments(text):
    """The text without its comments (they can be nested, and can have strings)."""
    out, depth, pos, in_string = [], 0, 0, False
    for m in re.finditer(r'\(\*|\*\)|"', text):
        tok = m.group()
        if tok == '"':
            in_string = not in_string
        elif in_string:
            pass
        elif tok == "(*":
            if depth == 0:
                out.append(text[pos:m.start()])
            depth += 1
        elif depth > 0:
            depth -= 1
            if depth == 0:
                out.append(" ")
                pos = m.end()
    if depth == 0:
        out.append(text[pos:])
    return "".join(out)

def word(name):
    """A regular expression for the identifier `name`."""
    return r"(?<![\w'.])%s(?![\w'])" % re.escape(name)

def balanced(text, start):
    """The text of the parenthesis that opens at `start`, without the outer pair."""
    assert text[start] == "("
    depth = 0
    for i in range(start, len(text)):
        depth += {"(": 1, ")": -1}.get(text[i], 0)
        if depth == 0:
            return text[start + 1:i]
    raise ValueError("no closing parenthesis")

SPEC_DEF = re.compile(r"Definition\s+([\w']+)((?:\s*\([^()]*\))*)\s*(?::\s*ident\s*\*\s*funspec\s*)?"
                      r":=\s*(?:DECLARE\s+_(\w+)|\(\s*_(\w+)\s*,)")

def split(weights, size):
    """Divides the functions into consecutive slices [(offset, length)] of about equal
    weight, at most `size` each (functions of weight 0 stay with the slice before them, or
    with the first one)."""
    total = sum(weights)
    count = max(1, -(-total // size))
    per = max(1, -(-total // count))
    slices = []
    start, weight = 0, 0
    for i, w in enumerate(weights):
        if w and weight + w > per:
            slices.append((start, i - start))
            start, weight = i, 0
        weight += w
    slices.append((start, len(weights) - start))
    return slices

def wrap(items, sep, indent, width=100):
    """The items with `sep` between them, in lines of at most `width` characters."""
    lines, line = [], indent
    for k, item in enumerate(items):
        piece = item + (sep if k + 1 < len(items) else "")
        if line.strip() and len(line) + len(piece.rstrip()) > width:
            lines.append(line.rstrip())
            line = indent
        line += piece
    lines.append(line.rstrip())
    return "\n".join(lines)

def prog_ext_text(hyps, end):
    """What the comments of the generated files say about [prog_ext], for the functions that
    are assumed; `end` follows the last line."""
    names = ", ".join(fn for fn, _ in hyps)
    if not hyps:
        return ["    [prog_ext] is the program [prog] of fe_ge.v: no function is assumed, so no definition",
                "    is replaced by a declaration." + end]
    if len(hyps) == 1:
        return ["    [prog_ext] is the program [prog] of fe_ge.v in which the function that is not",
                "    verified (%s) is" % names,
                "    an external function: its definition is replaced by a declaration." + end]
    return ["    [prog_ext] is the program [prog] of fe_ge.v in which the %d functions that are not" % len(hyps),
            "    verified (%s) are" % names,
            "    external functions: their definitions are replaced by declarations." + end]


def definitions(text):
    """The definitions of a file, name -> text: every sentence "Definition name ...",
    "Abbreviation name ..." or "Notation name ...", with the comments that are directly before
    it (no empty line in between) and from the start of its line."""
    found = {}
    depth, in_string = 0, False
    last = 0            # the end of the sentence before
    comments = []       # the comments since then that are in no other comment
    for m in re.finditer(r'\(\*|\*\)|"|\.\.+|\.(?=\s|\Z)', text):
        tok = m.group()
        if tok == '"':
            in_string = not in_string
        elif in_string or tok.startswith(".."):
            pass
        elif tok == "(*":
            if depth == 0:
                comments.append([m.start(), None])
            depth += 1
        elif tok == "*)":
            if depth > 0:
                depth -= 1
                if depth == 0:
                    comments[-1][1] = m.end()
        elif depth == 0:
            # The end of a sentence. It starts after the comments that follow the last one.
            start, before = last, []
            for a, b in comments:
                if text[start:a].strip():
                    break
                before.append((a, b))
                start = b
            start += len(text[start:m.end()]) - len(text[start:m.end()].lstrip())
            head = re.match(r"(?:(?:Local|Global)\s+)?(?:Definition|Abbreviation|Notation)\s+([\w']+)",
                            text[start:m.end()])
            if head:
                for a, b in reversed(before):
                    if text[b:start].count("\n") > 1:
                        break
                    start = a
                line = text.rfind("\n", 0, start) + 1
                if not text[line:start].strip():
                    start = line
                found.setdefault(head.group(1), text[start:m.end()])
            last, comments = m.end(), []
    return found

def print_specs(d, shown, names):
    """--specs: prints the specifications of `shown`, [(function, status, (module,
    specification))] in the order of the program, that `names` choose (all, if there are no
    names), as the files of the directory `d` have them."""
    def chosen(row, name):
        return fnmatch.fnmatchcase(row[0], name) or fnmatch.fnmatchcase(row[2][1], name)
    unknown = [name for name in names if not any(chosen(row, name) for row in shown)]
    if unknown:
        sys.exit("not a function that has a specification, and not a specification: %s"
                 % " ".join(unknown))
    rows = [row for row in shown if not names or any(chosen(row, name) for name in names)]
    files = {}
    def defs(mod):
        if mod not in files:
            path = os.path.join(d, mod + ".v")
            files[mod] = definitions(read(path)) if os.path.exists(path) else {}
        return files[mod]
    def count(prefix):
        return sum(1 for row in rows if row[1].startswith(prefix))
    counts = ["%d %s" % (n, what) for n, what in
              [(count("proved"), "proved"), (count("assumed"), "assumed"),
               (count("not proved"), "not proved")] if n]
    out = ["(* The specifications of %d function%s (%s), in the order of the program\n"
           "   (generated/fe_ge.v), as the files of this directory have them. Written by \"make specs\"\n"
           "   (gen_all.py --specs). Before each one: the C function, its status and the file. The\n"
           "   predicates and functions that the specifications are written with are defined in the same\n"
           "   files and in the files that they import. *)"
           % (len(rows), "" if len(rows) == 1 else "s", ", ".join(counts))]
    printed = {}        # (module, name) of what a pair names -> the function it was printed with
    for fn, status, (mod, name) in rows:
        text = defs(mod).get(name)
        m = SPEC_DEF.search(strip_comments(text)) if text else None
        if not m or m.group(1) != name or (m.group(3) or m.group(4)) != fn:
            sys.exit("%s.v: the text of the specification %s of %s is not found" % (mod, name, fn))
        head = "(* %s: %s; %s.v" % (fn, status.replace("`", ""), mod)
        shared = None
        pair = re.search(r":=\s*\(\s*_\w+\s*,\s*([\w'.]+)\s*\)\s*\.$", strip_comments(text).strip())
        if pair:
            # The second part of the pair is a name: its definition, in this file, in the file
            # that the name has as its module, or in the only file that has one.
            base = pair.group(1).split(".")[-1]
            if "." in pair.group(1):
                where = [pair.group(1).split(".")[-2]]
            elif base in defs(mod):
                where = [mod]
            else:
                where = [os.path.basename(path)[:-2] for path in sorted(glob.glob(os.path.join(d, "*.v")))
                         if not os.path.basename(path).startswith("wip_")]
            where = [w for w in where if base in defs(w)]
            if len(where) != 1:
                head += ".\n   The definition of %s is not found" % base
            elif (where[0], base) in printed:
                head += ".\n   %s is above, with %s" % (base, printed[where[0], base])
            else:
                printed[where[0], base] = fn
                shared = defs(where[0])[base]
                if where[0] != mod:
                    head += ".\n   %s is from %s.v" % (base, where[0])
        out.append(head + " *)\n" + (shared + "\n\n" if shared else "") + text)
    print("\n\n".join(out))

def main():
    args = sys.argv[1:]
    chunk = CHUNK
    assume_missing = False
    specs = None
    while args and args[0].startswith("--"):
        if args[0] == "--chunk" and len(args) > 1 and args[1].isdigit():
            chunk = int(args[1])
            args = args[2:]
        elif args[0] == "--assume-missing":
            assume_missing = True
            args = args[1:]
        elif args[0] == "--specs":
            specs = args[1:]
            args = []
        else:
            sys.exit(__doc__)
    if chunk < 1 or len(args) > 1:
        sys.exit(__doc__)
    d = args[0] if args else os.path.dirname(os.path.abspath(__file__))
    g = os.path.join(d, "generated")
    if not os.path.exists(os.path.join(g, "fe_ge.v")):
        sys.exit("generated/fe_ge.v is not found: there is no program to %s"
                 " (\"./check.sh --update\" writes it from fe_ge.c)"
                 % ("write the theorem for" if specs is None else "print the specifications of"))
    prog = read(os.path.join(g, "fe_ge.v"))
    defs = prog[prog.index("Definition global_definitions"):]
    internal = re.findall(r"\(_(\w+), Gfun\(Internal f_(\w+)\)\)", defs)
    assert internal and all(a == b for a, b in internal)
    internal = [a for a, _ in internal]
    # All functions, in the order of prog_funct: (name, is internal).
    functions = [(a, b == "Internal") for a, b in re.findall(r"\(_(\w+),\s*Gfun\((Internal|External)\b", defs)]
    assert [a for a, b in functions if b] == internal
    assert len(functions) == len(re.findall(r"\bGfun\(", defs))
    assert len({a for a, _ in functions}) == len(functions)

    # The files, without their comments.
    code = {}
    for path in sorted(glob.glob(os.path.join(d, "*.v"))):
        mod = os.path.basename(path)[:-2]
        if mod.startswith("wip_"):
            continue
        code[mod] = strip_comments(read(path))

    # Specifications: name -> [(module, function)].
    spec_defs = {}
    for mod, text in code.items():
        for m in SPEC_DEF.finditer(text):
            if m.group(2).strip():
                continue        # it has binders
            spec_defs.setdefault(m.group(1), []).append((mod, m.group(3) or m.group(4)))
    def resolve(name, mod, what):
        """(module, name, function) of the specification that the file `mod` calls `name`: its
        own, or else the one of the file that it imports last, if several files define one."""
        base = name.split(".")[-1]
        found = spec_defs.get(base, [])
        if "." in name:
            found = [x for x in found if x[0] == name.split(".")[-2]]
        elif any(x[0] == mod for x in found):
            found = [x for x in found if x[0] == mod]
        elif len(found) > 1:
            imports = [w.split(".")[-1]
                       for m in re.finditer(r"\bRequire\s+(?:Import\s+|Export\s+)?(.*?)\.(?=\s)", code[mod], re.S)
                       for w in m.group(1).split()]
            last = max([x for x in found if x[0] in imports], key=lambda x: imports.index(x[0]), default=None)
            found = [last] if last else found
        if len(found) != 1:
            sys.exit("%s: the specification %s is %s" % (what, name, "defined in %s"
                     % " and ".join(x[0] + ".v" for x in found) if found else "not found"))
        return (found[0][0], base, found[0][1])

    # What all_defs.v, the parts and all_correct.v have in scope.
    imported = list(dict.fromkeys([m for m, _ in SPEC_LISTS] + [m for m, _, _, _ in EXTERNAL_SPECS]))
    required = []       # the other modules that they name
    def ref(mod, name):
        """The specification as these files write it."""
        if mod in imported and len(spec_defs.get(name, [])) == 1:
            term = name
        else:
            term = "%s.%s" % (mod, name)
            if mod not in imported and mod not in required:
                required.append(mod)
        return term

    # The shared lists: (module, name, [(module, specification, function)]).
    lists = []
    listed = {}         # function -> (module, specification)
    for mod, name in SPEC_LISTS:
        m = re.search(r"Definition\s+%s\s*:\s*funspecs\s*:=\s*\[(.*?)\]\s*\.(?=\s)" % name,
                      code[mod], re.S)
        if not m:
            sys.exit("%s.v: the list %s is not found" % (mod, name))
        elems = []
        for s in m.group(1).split(";"):
            e = re.fullmatch(r"([\w'.]+)", s.strip())
            if not e:
                sys.exit("%s.v: %s: not the name of a specification: %s" % (mod, name, s.strip()))
            smod, sname, fn = resolve(e.group(1), mod, "%s.v, %s" % (mod, name))
            if fn in listed:
                sys.exit("%s has two specifications in the shared lists: %s and %s" % (fn, listed[fn][1], sname))
            listed[fn] = (smod, sname)
            elems.append((smod, sname, fn))
        lists.append((mod, name, elems))

    # Lemmas: function -> (module, lemma, (module, specification), premise in the statement,
    # whether the lemma is admitted).
    lemma = re.compile(
        r"Lemma\s+(body_\w+)\s*:\s*(?:(\w+)\s*->\s*)?semax_body\s+Vprog\s+"
        r"\w+\s+f_(\w+)\s+([\w.']+)\s*\.(?=\s)")
    lemma_of = {}
    for mod, text in code.items():
        if not mod.startswith("verif_"):
            continue
        for m in lemma.finditer(text):
            fn = m.group(3)
            if fn in lemma_of:
                sys.exit("two lemmas for %s: %s and %s" % (fn, lemma_of[fn][:2], (mod, m.group(1))))
            smod, sname, sfn = resolve(m.group(4), mod, "%s.v, %s" % (mod, m.group(1)))
            if sfn != fn:
                sys.exit("%s.v: %s is about %s, and %s is a specification of %s" % (mod, m.group(1), fn, sname, sfn))
            end = re.compile(r"\b(Qed|Defined|Admitted|Abort)\s*\.").search(text, m.end())
            lemma_of[fn] = (mod, m.group(1), (smod, sname), m.group(2),
                            bool(end) and end.group(1) == "Admitted")

    missing = [fn for fn in internal if fn in listed and fn not in lemma_of and fn not in ASSUMED]
    if missing and not assume_missing and specs is None:
        print("functions that have a specification and no lemma (%d):" % len(missing))
        for fn in missing:
            print("  %s (%s, %s.v)" % (fn, listed[fn][1], listed[fn][0]))
        sys.exit("nothing is written. (With --assume-missing these functions are hypotheses of the theorem.)")

    premise_thm = {}
    for premise, (mod, thm) in PROVED_PREMISES.items():
        if mod in code and re.search(r"(Theorem|Lemma)\s+%s\s*:" % thm, code[mod]):
            premise_thm[premise] = (mod, thm)
    # The external functions with a specification, in the order of the program, and their types.
    externals = []      # (function, (module, specification), signature, tactic)
    for fn, is_internal in functions:
        for smod, sname, name, tactic in EXTERNAL_SPECS:
            if name == fn and not is_internal:
                m = re.search(r'\(_%s,\s*Gfun\(External \(EF_external "%s"\s*\(' % (fn, fn), defs)
                sig = " ".join(balanced(defs, m.end() - 1).split())
                externals.append((fn, (smod, sname), sig, tactic))
    absent = {name for _, _, name, _ in EXTERNAL_SPECS} - {fn for fn, _, _, _ in externals}
    if absent:
        sys.exit("EXTERNAL_SPECS: not an external function of the program: %s" % sorted(absent))
    external_of = {fn: x for x in externals for fn in [x[0]]}

    extra_specs = []       # (function, (module, specification)) of lemmas that are in no shared list
    replaced = {}          # function -> (module, specification) of its lemma, if the shared list has another
    hyps = []              # the functions that are assumed, and their specifications
    unproved = []          # the functions without a lemma (--assume-missing), and their specifications
    admitted = []          # the functions whose lemma is admitted, and the lemmas
    premise_hyps = []      # the premises of lemmas that are hypotheses
    steps = []             # for every function of the program: (tactic, modules it needs, weight)
    table = []
    shown = []             # for --specs: (function, status, its specification)
    notes = []
    proved = 0
    def where(spec):
        return "`%s` (%s.v)" % (spec[1], spec[0])
    for fn, is_internal in functions:
        if not is_internal:
            if fn in external_of:
                steps.append(("part_external H_%s\n    %s." % (fn, external_of[fn][3]), [], 1))
                shown.append((fn, "assumed (a function of the C library)", external_of[fn][1]))
            elif fn in listed or fn in lemma_of:
                sys.exit("%s is an external function with a specification: it has to be in EXTERNAL_SPECS" % fn)
            else:
                steps.append(("part_vacuous_ext.", [], 0))
        elif fn in lemma_of:
            mod, lem, spec, stated_premise, is_admitted = lemma_of[fn]
            status = "proved"
            if fn not in listed:
                extra_specs.append((fn, spec))
            elif listed[fn] != spec:
                replaced[fn] = spec
                notes.append("NOTE: %s is proved against %s (%s.v); the shared list has %s (%s.v)"
                             % ((fn,) + spec[::-1] + listed[fn][::-1]))
                status = "proved (not the specification of the shared list, `%s`)" % listed[fn][1]
            premise = PREMISES.get(fn)
            if stated_premise != premise:
                sys.exit("%s.v: %s: the premise %s is not the one of PREMISES (%s)" % (mod, lem, stated_premise, premise))
            if premise in premise_thm:
                steps.append(("part_body (%s.%s %s.%s)." % ((mod, lem) + premise_thm[premise]),
                              [mod, premise_thm[premise][0]], 1))
            elif premise:
                steps.append(("part_body (%s.%s H_%s)." % (mod, lem, premise), [mod], 1))
                if premise not in premise_hyps:
                    premise_hyps.append(premise)
                status = "proved, assuming `%s`" % premise
            else:
                steps.append(("part_body %s.%s." % (mod, lem), [mod], 1))
            if is_admitted:
                status = "not proved (the lemma is admitted)"
                admitted.append((fn, mod, lem))
            else:
                proved += 1
            table.append((fn, status, where(spec), "`%s` (%s.v)" % (lem, mod)))
            shown.append((fn, status, spec))
        elif fn in listed and fn in ASSUMED:
            hyps.append((fn, listed[fn]))
            steps.append(("part_assumed H_%s." % fn, [], 1))
            table.append((fn, "assumed (taken as an external function)", where(listed[fn]), ""))
            shown.append((fn, "assumed (taken as an external function)", listed[fn]))
        elif fn in listed:
            unproved.append((fn, listed[fn]))
            steps.append(("part_body H_unproved_%s." % fn, [], 1))
            table.append((fn, "not proved (a hypothesis of the theorem)", where(listed[fn]), ""))
            shown.append((fn, "not proved (no lemma)", listed[fn]))
        else:
            steps.append(("part_vacuous_int.", [], 1))
            table.append((fn, "no specification", "", ""))
    unspecified = len(internal) - proved - len(hyps) - len(unproved) - len(admitted)
    if specs is not None:
        print_specs(d, shown, specs)
        return

    # A lemma that is stated with the specification of the shared list for a function whose
    # lemma has another one cannot be used. This looks at the text of the lists of the lemmas,
    # so it is a warning: the part with such a lemma does not compile.
    for fn, spec in replaced.items():
        names = [listed[fn][1]] + [name for _, name, elems in lists if any(f == fn for _, _, f in elems)]
        for mod in sorted({x[0] for x in lemma_of.values()}):
            for m in re.finditer(r"Definition\s+(\w+)\s*:\s*funspecs\s*:=(.*?)\.(?=\s)", code[mod], re.S):
                for name in names:
                    if re.search(word(name), m.group(2)):
                        notes.append("WARNING: %s of %s.v has %s, and %s is proved against %s (%s.v): the "
                                     "lemmas that are stated with %s cannot be used"
                                     % (m.group(1), mod, name, fn, spec[1], spec[0], m.group(1)))

    # The program with the assumed functions as external functions.
    start = prog.index("Definition global_definitions")
    end = prog.index("nil).", start) + len("nil).")
    gdefs = prog[start:end].replace("Definition global_definitions ", "Definition global_definitions_ext ")
    # all_defs.v has more in scope than fe_ge.v: say which fundef is meant.
    gdefs = gdefs.replace("globdef fundef type", "globdef Clight.fundef type")
    gdefs = gdefs.replace("Gfun(External ", "Gfun(Ctypes.External ").replace("Gfun(Internal ", "Gfun(Ctypes.Internal ")
    for fn, _ in hyps:
        old = "(_%s, Gfun(Ctypes.Internal f_%s))" % (fn, fn)
        assert gdefs.count(old) == 1
        a = ASSUMED[fn]
        gdefs = gdefs.replace(old, "(_%s,\n   Gfun(Ctypes.External (EF_external \"%s\"\n                   (%s))\n     (%s) %s cc_default))"
                              % (fn, fn, a["sig"], a["params"], a["ret"]))

    # The specifications of Gall.
    gall = []
    for mod, name, elems in lists:
        changed = [fn for _, _, fn in elems if fn in replaced]
        if changed:
            specs = [ref(*replaced.get(fn, (smod, sname))) for smod, sname, fn in elems]
            gall.append("(* %s, with the specification%s of the lemma%s for\n     %s *)\n%s"
                        % (name, "s" * (len(changed) > 1), "s" * (len(changed) > 1), ",\n     ".join(changed),
                           "  [" + wrap(specs, "; ", "   ").lstrip() + "]"))
        else:
            gall.append(name)
    ext_specs = [ref(*spec) for _, spec, _, _ in externals]
    assumed_specs = [ref(*spec) for _, spec in hyps]
    gall.append("[%s]" % "; ".join(ext_specs))
    if extra_specs:
        gall.append("[" + ";\n   ".join(ref(*spec) for _, spec in extra_specs) + "]")
    # Lines of at most 100 characters; a list that is written out starts a line.
    gall_text, line = [], " "
    for k, item in enumerate(gall):
        piece = item + (" ++" if k + 1 < len(gall) else ".")
        if "\n" in piece:
            if line.strip():
                gall_text.append(line)
            gall_text.append("  " + piece)
            line = " "
        elif len(line) + 1 + len(piece) > 100:
            gall_text.append(line)
            line = "  " + piece
        else:
            line += " " + piece
    if line.strip():
        gall_text.append(line)
    unproved_terms = [(fn, ref(*spec)) for fn, spec in unproved]

    # What the parts and all_correct.v have in common: the modules in scope, and the
    # hypotheses, which are premises of every part.
    imports = ["Require Import fv521.base.", "Require Import VST.floyd.extcall_lemmas."]
    for mod in imported:
        imports.append("Require Import fv521.%s." % mod)
    for mod in required:
        imports.append("Require fv521.%s." % mod)
    def unproved_hyps():
        out = []
        for fn, term in unproved_terms:
            out.append("Hypothesis H_unproved_%s :" % fn)
            out.append("  semax_body Vprog Gfull f_%s %s." % (fn, term))
        return out
    # The order here is the order of the arguments of the lemmas part_NN (SECTION_ARGS).
    def section_head():
        out = ["Context {Espec : OracleKind}.", "", "(** The assumptions. *)"]
        for (fn, _, sig, _), s in zip(externals, ext_specs):
            out.append("Hypothesis H_%s :" % fn)
            out.append("  external_ok (EF_external \"%s\"" % fn)
            out.append("                 (%s))" % sig)
            out.append("              (snd %s)." % s)
        for (fn, _), s in zip(hyps, assumed_specs):
            out.append("Hypothesis H_%s :" % fn)
            out.append("  external_ok (EF_external \"%s\"" % fn)
            out.append("                 (%s))" % ASSUMED[fn]["sig"])
            out.append("              (snd %s)." % s)
        for premise in premise_hyps:
            out.append("Hypothesis H_%s : %s." % (premise, premise))
        if unproved_terms:
            out.append("(** The functions without a proof: what their lemmas would say. *)")
            out.extend(unproved_hyps())
        return out
    SECTION_ARGS = " ".join(["Espec"] +
                            ["H_%s" % fn for fn, _, _, _ in externals] +
                            ["H_%s" % fn for fn, _ in hyps] + ["H_%s" % p for p in premise_hyps] +
                            ["H_unproved_%s" % fn for fn, _ in unproved])

    # all_defs.v
    out = []
    out.append("(** What all_correct.v and its parts all_part_*.v share. Written by gen_all.py; do not edit.\n")
    # No numbers of proofs here: the file should not change, and be compiled again, when
    # only the lemmas that exist change (--assume-missing).
    out.append("    [Gall] has the specifications of the functions of the program: those of the shared")
    out.append("    lists, of the other lemmas, and of the external functions that are assumed. [Gfull] is")
    out.append("    [Gall] with a specification that says nothing ([vacuous_funspec]) for all other")
    out.append("    functions. FUNCTIONS.md says which functions have a proof.\n")
    out.extend(prog_ext_text(hyps, " *)"))
    out.extend(imports)
    out.append("")
    out.append(GENERIC_LEMMAS)
    out.append("(** * The program *)")
    out.append("")
    out.append(gdefs)
    out.append("")
    out.append("Definition prog_ext : Clight.program :=")
    out.append("  Clightdefs.mkprogram composites global_definitions_ext public_idents _main Logic.I.")
    out.append("")
    out.append("(** [prog_ext] has the definitions of [prog], in the same order, except those of the")
    out.append("    functions that are not verified; in their place it has external functions of the")
    out.append("    same type. *)")
    out.append("Definition assumed_ids : list ident := [%s]." % "; ".join("_" + fn for fn, _ in hyps))
    out.append(PROG_EXT_DEFS)
    out.append(SLICES_PROG)
    out.append("(** * The specifications *)")
    out.append("")
    out.append("Definition Gall : funspecs :=")
    out.extend(gall_text)
    out.append("")
    out.append("(** [Gall], with a specification that says nothing for every other function. *)")
    out.append("Definition Gfull : funspecs := ltac:(old_with_library prog_ext Gall).")
    out.append("")
    out.append(SLICES_SPECS)
    out.append(TACTICS.rstrip("\n"))
    files = {"all_defs.v": "\n".join(out) + "\n"}

    # all_part_NN.v
    slices = split([w for _, _, w in steps], chunk)
    assert sum(n for _, n in slices) == len(functions) and all(n > 0 for _, n in slices)
    names = ["%0*d" % (max(2, len(str(len(slices)))), k + 1) for k in range(len(slices))]
    for name, (off, n) in zip(names, slices):
        mods = list(dict.fromkeys(m for _, ms, _ in steps[off:off + n] for m in ms))
        out = []
        out.append("(** Part %s of %d of the proof of all_correct.v: the functions number %d to %d of the"
                   % (name, len(slices), off, off + n - 1))
        out.append("    program, [%s] to [%s]." % (functions[off][0], functions[off + n - 1][0]))
        out.append("    Written by gen_all.py; do not edit. *)")
        out.extend(imports)
        out.append("Require Import fv521.generated.all_defs.")
        for mod in mods:
            out.append("Require fv521.%s." % mod)
        out.append("")
        out.append("Section Part.")
        out.append("")
        out.extend(section_head())
        out.append("")
        out.append("Lemma part_%s :" % name)
        out.append("  semax_func Vprog Gfull (Genv.globalenv prog_ext) (funs_slice %d %d) (G_slice %d %d)."
                   % (off, n, off, n))
        # All hypotheses, used or not: every part has the same premises.
        out.append("Proof using %s." % SECTION_ARGS)
        out.append("  part_start.")
        for (fn, _), (tactic, _, _) in zip(functions[off:off + n], steps[off:off + n]):
            out.append("  (* %s *) %s" % (fn, tactic))
        out.append("  apply semax_func_nil.")
        out.append("Qed.")
        out.append("")
        out.append("End Part.")
        files["all_part_%s.v" % name] = "\n".join(out) + "\n"

    # all_correct.v
    out = []
    out.append("(** All proofs together. Written by gen_all.py; do not edit.\n")
    out.append("    [all_correct] is the statement of Verifiable C that every function of the program")
    out.append("    [prog_ext] satisfies its specification in [Gfull], if the functions that it calls do:")
    out.append("    the specifications of [Gall] for the %d functions with a proof and for the external" % proved)
    out.append("    functions of the hypotheses, and specifications that say nothing ([vacuous_funspec])")
    out.append("    for all other functions.\n")
    if unproved:
        out.append("    %d functions have a specification in [Gall] and NO PROOF: that they satisfy it is a" % len(unproved))
        out.append("    hypothesis of the theorems (the hypotheses with [semax_body]; gen_all.py was run with")
        out.append("    --assume-missing). FUNCTIONS.md lists them.\n")
    if admitted:
        out.append("    %d functions have a lemma that is ADMITTED, so NO PROOF: the theorems depend on these" % len(admitted))
        out.append("    lemmas as axioms, and [Print Assumptions] at the end lists them. FUNCTIONS.md lists the")
        out.append("    functions.\n")
    out.extend(prog_ext_text(hyps, "\n"))
    out.append("    These definitions are in all_defs.v. The proof is in %d parts, all_part_%s.v to"
               % (len(slices), names[0]))
    out.append("    all_part_%s.v, each for the functions of one slice of the program. *)" % names[-1])
    out.extend(imports)
    out.append("Require Import fv521.generated.all_defs.")
    for name in names:
        out.append("Require fv521.generated.all_part_%s." % name)
    out.append("")
    out.append("Section Correct.")
    out.append("")
    out.extend(section_head())
    out.append("")
    out.append("Theorem all_correct :")
    out.append("  semax_func Vprog Gfull (Genv.globalenv prog_ext) (prog_funct prog_ext) Gfull.")
    out.append("Proof.")
    out.append("  apply slices_begin.")
    for name, (off, n) in zip(names, slices):
        out.append("  apply (slices_app %d %d (@all_part_%s.part_%s %s))."
                   % (off, n, name, name, SECTION_ARGS))
    out.append("  apply slices_end. reflexivity.")
    out.append("Qed.")
    out.append("")
    out.append("End Correct.")
    out.append("")
    rest = premise_hyps or unproved      # hypotheses that are not about external functions
    out.append("(** The hypotheses about the external functions hold when these are specified by their")
    out.append("    specifications: [Espec_ext] is the external specification of Verifiable C that is made")
    out.append("    of them. So these hypotheses of [all_correct] do not contradict each other, and for")
    out.append("    [Espec_ext] none of them is left. *)")
    out.append("Definition Gext : funspecs := [%s]." % "; ".join(ext_specs + assumed_specs))
    out.append("Definition Espec_ext : OracleKind :=")
    out.append("  add_funspecs NullExtension.Espec (ext_link_prog prog_ext) Gext.")
    out.append("")
    if rest:
        out.append("Section Ext.")
        out.append("")
        for premise in premise_hyps:
            out.append("Hypothesis H_%s : %s." % (premise, premise))
        out.extend(unproved_hyps())
        out.append("")
    out.append("Theorem all_correct_ext :")
    out.append("  @semax_func Espec_ext Vprog Gfull CompSpecs (Genv.globalenv prog_ext) (prog_funct prog_ext) Gfull.")
    out.append("Proof.")
    out.append("  apply (@all_correct Espec_ext);")
    if rest:
        out.append("  first [ assumption |")
    out.append("  (eapply semax_ext;")
    out.append("    [ apply from_elements_In; reflexivity")
    out.append("    | apply compute_funspecs_norepeat_e; reflexivity")
    out.append("    | reflexivity ])%s." % (" ]" if rest else ""))
    out.append("Qed.")
    out.append("")
    if rest:
        out.append("End Ext.")
        out.append("")
    out.append("(** The statement with its hypotheses, and the axioms that the theorems depend on. *)")
    out.append("Check @all_correct.")
    out.append("Print Assumptions all_correct_ext.")
    files["all_correct.v"] = "\n".join(out) + "\n"

    # FUNCTIONS.md
    out = []
    out.append("# The functions of the program and their proofs\n")
    out.append("Written by gen_all.py, in the order of the program (`fe_ge.v`). The files of the specifications and of\n"
               "the lemmas are in the directory above this one.\n")
    out.append("| C function | Status | Specification | Lemma |\n|---|---|---|---|")
    for row in table:
        out.append("| `%s` | %s | %s | %s |" % row)
    out.append("")
    counts = "%d proved, %d assumed" % (proved, len(hyps))
    if unproved or admitted:
        counts += ", %d not proved" % (len(unproved) + len(admitted))
    if unspecified:
        counts += ", %d without a specification" % unspecified
    out.append("%d functions: %s.\n" % (len(internal), counts))
    if admitted:
        out.append("The lemmas of %d functions are admitted (\"not proved\" in the table): `all_correct` depends on"
                   % len(admitted))
        out.append("them as axioms, which `Print Assumptions all_correct_ext` at the end of all_correct.v lists.\n")
    out.append("## What the theorem assumes\n")
    if externals or hyps or premise_hyps or unproved:
        out.append("The hypotheses of `all_correct` (all_correct.v), in their order:\n")
    else:
        out.append("`all_correct` (all_correct.v) has no hypotheses.")
    for fn, spec, _, _ in externals:
        out.append("- `H_%s`: the function `%s` of the C library satisfies %s." % (fn, fn, where(spec)))
    for fn, spec in hyps:
        out.append("- `H_%s`: `%s`, which is taken as an external function (it %s), satisfies %s."
                   % (fn, fn, ASSUMED[fn]["why"], where(spec)))
    for premise in premise_hyps:
        out.append("- `H_%s`: `%s`." % (premise, premise))
    for fn, spec in unproved:
        out.append("- `H_unproved_%s`: the body of `%s` satisfies %s. This is NOT PROVED: no lemma for it was"
                   " found." % (fn, fn, where(spec)))
    files["FUNCTIONS.md"] = "\n".join(out) + "\n"

    os.makedirs(g, exist_ok=True)
    for name, text in files.items():
        write_if_changed(os.path.join(g, name), text)
    # The parts of an earlier run with another number of parts.
    for path in glob.glob(os.path.join(g, "all_part_*.v")):
        if os.path.basename(path) not in files:
            base = os.path.basename(path)[:-2]
            stale = [path] + [os.path.join(g, base + ext) for ext in (".vo", ".vok", ".vos", ".glob")]
            stale.append(os.path.join(g, "." + base + ".aux"))
            for p in stale:
                if os.path.exists(p):
                    os.remove(p)
    for note in notes:
        print(note)
    print("%d functions in the program, %d with a proof, %d assumed, %d without a specification" %
          (len(internal), proved, len(hyps), unspecified))
    if unproved:
        print("%d functions have NO PROOF and are hypotheses of the theorem (--assume-missing):" % len(unproved))
        for fn, spec in unproved:
            print("  %s (%s, %s.v)" % (fn, spec[1], spec[0]))
    if admitted:
        print("WARNING: %d functions have NO PROOF, their lemmas are admitted:" % len(admitted))
        for fn, mod, lem in admitted:
            print("  %s (%s, %s.v)" % (fn, lem, mod))
    print("%d parts: %s" % (len(slices), " ".join(str(n) for _, n in slices)))

if __name__ == "__main__":
    main()
