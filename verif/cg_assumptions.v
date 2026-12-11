(** The assumptions of the theorems of [cg_group]: there are none. Compiling this file prints
    "Closed under the global context" for each of them. *)
Require Import fv521.curve fv521.cg_field fv521.cg_group.

Print Assumptions pt_eq_equiv.
Print Assumptions on_curve_Proper.
Print Assumptions pt_neg_Proper.
Print Assumptions pt_double_Proper.
Print Assumptions pt_add_Proper.
Print Assumptions pt_add_on_curve.
Print Assumptions pt_double_on_curve.
Print Assumptions pt_neg_on_curve.
Print Assumptions pt_add_Inf_l.
Print Assumptions pt_add_Inf_r.
Print Assumptions pt_add_neg_r.
Print Assumptions pt_add_neg_l.
Print Assumptions pt_add_same.
Print Assumptions pt_add_comm.
Print Assumptions pt_add_assoc.
Print Assumptions pt_neg_neg.
Print Assumptions pt_neg_double.
Print Assumptions pt_neg_add.
Print Assumptions pt_add_cancel_r.
Print Assumptions pt_add_cancel_l.
Print Assumptions to_ell_add.
Print Assumptions to_ell_eq_iff.
