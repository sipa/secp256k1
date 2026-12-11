(** Tactics for the small group functions. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group fv521.group_tac.

(** The calls of secp521r1_fe_verify and secp521r1_fe_verify_magnitude. ([fe_call] does not
    reach its case for secp521r1_fe_verify: the cases for functions of one argument that come
    before it match every such call.) *)
Ltac gs_verify_call :=
  let fa := next_call in
  lazymatch fa with
  | (_secp521r1_fe_verify, [?ea]) =>
      let a := expr_val ea in forward_call (a)
  | (_secp521r1_fe_verify_magnitude, [?ea; ?em]) =>
      let a := expr_val ea in let m := expr_val em in forward_call (a, Vint (Int.repr m))
  end.

(** A call of a function of field.h, or a statement that is not a call (also the last one). *)
Ltac gs_step :=
  lazymatch goal with
  | |- semax _ _ _ _ => first [ gs_verify_call | fe_step | forward ]
  end.

(** The definitions of [ge_rep], [ge_rep_m] and [gej_rep] as equations, to unfold one of
    several. *)
Lemma ge_rep_eq : forall sh x y inf p,
  ge_rep sh x y inf p =
  (fe_rep sh 4 false x (offset_val 0 p) * fe_rep sh 3 false y (offset_val 72 p) *
   field_at sh t_ge [StructField _infinity] (bool_int inf) p * spacer sh 148 152 p)%logic.
Proof. reflexivity. Qed.

Lemma ge_rep_m_eq : forall sh mx nx my ny x y inf p,
  ge_rep_m sh mx nx my ny x y inf p =
  (fe_rep sh mx nx x (offset_val 0 p) * fe_rep sh my ny y (offset_val 72 p) *
   field_at sh t_ge [StructField _infinity] (bool_int inf) p * spacer sh 148 152 p)%logic.
Proof. reflexivity. Qed.

Lemma gej_rep_eq : forall sh x y z inf p,
  gej_rep sh x y z inf p =
  (fe_rep sh 4 false x (offset_val 0 p) * fe_rep sh 4 false y (offset_val 72 p) *
   fe_rep sh 1 false z (offset_val 144 p) *
   field_at sh t_gej [StructField _infinity] (bool_int inf) p * spacer sh 220 224 p)%logic.
Proof. reflexivity. Qed.
