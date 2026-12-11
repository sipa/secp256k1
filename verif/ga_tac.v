(** Tactics for the conditionals of the group functions with variable control flow. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.group_tac.
Require Import fv521.ga_lemmas.

(** A conditional that is followed by other statements: these go into both branches. *)
Ltac forward_if_seq :=
  repeat apply -> semax_seq_skip;
  repeat (apply seq_assoc1; try apply -> semax_seq_skip);
  apply semax_if_seq; forward_if.

(** Closes the branch of a conditional whose condition is known to be false. *)
Ltac if_absurd :=
  solve [ discriminate
        | congruence
        | match goal with H : ?x <> ?x |- _ => contradiction H; reflexivity end
        | match goal with H : ?p = nullval, P : isptr ?p |- _ =>
            exfalso; rewrite H in P; exact P end ].

(** The frame of a call that is the last statement of a function. *)
Ltac last_call_frame := rewrite ?emp_sepcon, ?sepcon_emp; cancel.

(** The cases of the result of secp521r1_fe_normalizes_to_zero_var in the temporary [t]: the
    value is 0 modulo p or not, as the hypothesis [H]. *)
Ltac destruct_zero_test t H :=
  lazymatch goal with |- context [temp t (bool_int (Z.eqb ?x 0%Z))] =>
    destruct (Z.eqb x 0%Z) eqn:H;
    [apply mod_eqb_0_true in H | apply mod_eqb_0_false in H]
  end.
