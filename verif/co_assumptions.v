(** The assumptions of the theorems of [curve_order]: there are none. Compiling this file
    prints "Closed under the global context" for each of them. *)
Require Import fv521.curve fv521.cg_group fv521.Ecm.
Require Import fv521.co_gorder fv521.co_group fv521.curve_order.

Print Assumptions G521_order.
Print Assumptions G521_mul_Inf.
Print Assumptions pt_mul_curve_card.
Print Assumptions curve_card_odd.
Print Assumptions curve_card_n521.
Print Assumptions on_curve_n_torsion.
Print Assumptions pt_mul_Inf_iff.
Print Assumptions pt_mul_eq_iff.
Print Assumptions pt_mul_mod_n.
Print Assumptions pt_add_assoc.
