(** Tactics for functions that work on field elements through the functions of field.h. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas fv521.spec_group.
Require Export fv521.fe_field fv521.curve.

(** ** The values of the arguments of a call *)

(** The offset of a member of a group element. *)
Ltac member_offset f :=
  lazymatch f with
  | _x => constr:(0)
  | _y => constr:(72)
  | _z => constr:(144)
  end.

Ltac local_temp id :=
  lazymatch goal with
  | |- semax _ (PROPx _ (LOCALx ?Q _)) _ _ =>
      lazymatch Q with context [temp id ?v] => v end
  end.

(** The address of a variable: a local one, or a global one. *)
Ltac local_var id :=
  lazymatch goal with
  | |- semax _ (PROPx _ (LOCALx ?Q _)) _ _ =>
      lazymatch Q with
      | context [lvar id _ ?v] => v
      | context [gvars ?gv] => constr:(gv id)
      end
  end.

(** The value of an expression that is a pointer to a field element, or an integer constant. *)
Ltac expr_val e :=
  lazymatch e with
  | Etempvar ?id _ => local_temp id
  | Eaddrof (Evar ?id _) _ => local_var id
  | Evar ?id _ => local_var id
  | Eaddrof (Efield (Ederef (Etempvar ?id _) _) ?f _) _ =>
      let v := local_temp id in let o := member_offset f in constr:(offset_val o v)
  | Eaddrof (Efield (Evar ?id _) ?f _) _ =>
      let v := local_var id in let o := member_offset f in constr:(offset_val o v)
  | Econst_int (Int.repr ?k) _ => k
  | Ecast ?e' _ => expr_val e'
  end.

(** ** The field elements of the precondition *)

(** Share, magnitude, normalization and value of the field element at [p]. *)
Ltac fe_at_ptr p :=
  lazymatch goal with
  | |- semax _ (PROPx _ (LOCALx _ (SEPx ?R))) _ _ =>
      lazymatch R with
      | context [fe_rep ?sh ?m ?n ?x p] => constr:((sh, m, n, x))
      end
  end.

(** Gives up the contents of the field element at [p], if it has any. *)
Ltac fe_forget p :=
  try lazymatch goal with
  | |- semax _ (PROPx _ (LOCALx _ (SEPx ?R))) _ _ =>
      lazymatch R with
      | context [fe_rep ?sh ?m ?n ?x p] => sep_apply (fe_rep_forget sh m n x p)
      end
  end.

(** The share of the uninitialized field element at [p]. *)
Ltac fe_uninit_share p :=
  lazymatch goal with
  | |- semax _ (PROPx _ (LOCALx _ (SEPx ?R))) _ _ =>
      lazymatch R with
      | context [data_at_ ?sh _ p] => sh
      end
  end.

(** Replaces the magnitudes that are closed terms by their values. *)
Ltac norm_mag :=
  repeat match goal with
  | |- context [fe_rep ?sh ?m ?n ?x ?p] =>
      lazymatch m with
      | Z0 => fail
      | Zpos _ => fail
      | _ => let m' := eval compute in m in
             lazymatch m' with
             | Z0 => idtac
             | Zpos ?q => lazymatch isPcst q with true => idtac end
             end;
             change (fe_rep sh m n x p) with (fe_rep sh m' n x p)
      end
  end.

(** The side conditions of the calls: shares, limits of magnitudes, aliasing; and the frame, where
    the precondition of the specification has an [emp]. *)
Ltac fe_side :=
  lazymatch goal with
  | |- _ |-- _ => rewrite ?emp_sepcon, ?sepcon_emp; cancel
  | |- _ => idtac
  end;
  repeat split;
  first [ assumption
        | solve [auto with nocore]
        | lia
        | intro; discriminate
        | intros; reflexivity
        | apply writable_readable_share; assumption
        | solve [auto] ].

(** ** The calls *)

(** Executes the call of a function of field.h that comes next. The witness comes from the
    field elements of the precondition; a result that is not one of the arguments is written
    to memory that is uninitialized or holds a field element. *)
Ltac fe_call :=
  let fa := next_call in
  lazymatch fa with
  | (_secp521r1_fe_impl_sqr, [?er; ?ea]) =>
      let r := expr_val er in let a := expr_val ea in
      tryif constr_eq r a
      then (let t := fe_at_ptr a in
            lazymatch t with (?sh, ?m, ?n, ?x) =>
              forward_call (r, a, sh, sh, m, n, x, true) end)
      else (fe_forget r;
            let shr := fe_uninit_share r in
            let t := fe_at_ptr a in
            lazymatch t with (?sh, ?m, ?n, ?x) =>
              forward_call (r, a, shr, sh, m, n, x, false) end)
  | (_secp521r1_fe_impl_mul, [?er; ?ea; ?eb]) =>
      let r := expr_val er in let a := expr_val ea in let b := expr_val eb in
      let tb := fe_at_ptr b in
      lazymatch tb with (?shb, ?mb, ?nb, ?xb) =>
        tryif constr_eq r a
        then (let t := fe_at_ptr a in
              lazymatch t with (?sh, ?m, ?n, ?x) =>
                forward_call (r, a, b, sh, sh, shb, m, n, x, mb, nb, xb, true) end)
        else (fe_forget r;
              let shr := fe_uninit_share r in
              let t := fe_at_ptr a in
              lazymatch t with (?sh, ?m, ?n, ?x) =>
                forward_call (r, a, b, shr, sh, shb, m, n, x, mb, nb, xb, false) end)
      end
  | (_secp521r1_fe_impl_negate_unchecked, [?er; ?ea; ?em]) =>
      let r := expr_val er in let a := expr_val ea in let m' := expr_val em in
      tryif constr_eq r a
      then (let t := fe_at_ptr a in
            lazymatch t with (?sh, ?m, ?n, ?x) =>
              forward_call (r, a, sh, sh, m, n, x, m', true) end)
      else (fe_forget r;
            let shr := fe_uninit_share r in
            let t := fe_at_ptr a in
            lazymatch t with (?sh, ?m, ?n, ?x) =>
              forward_call (r, a, shr, sh, m, n, x, m', false) end)
  | (_secp521r1_fe_copy, [?er; ?ea]) =>
      let r := expr_val er in let a := expr_val ea in
      tryif constr_eq r a
      then (let t := fe_at_ptr a in
            lazymatch t with (?sh, ?m, ?n, ?x) =>
              forward_call (r, a, sh, sh, m, n, x, true) end)
      else (fe_forget r;
            let shr := fe_uninit_share r in
            let t := fe_at_ptr a in
            lazymatch t with (?sh, ?m, ?n, ?x) =>
              forward_call (r, a, shr, sh, m, n, x, false) end)
  | (_secp521r1_fe_impl_add, [?er; ?ea]) =>
      let r := expr_val er in let a := expr_val ea in
      let tr := fe_at_ptr r in let ta := fe_at_ptr a in
      lazymatch tr with (?shr, ?mr, ?nr, ?xr) =>
        lazymatch ta with (?sha, ?ma, ?na, ?xa) =>
          forward_call (r, a, shr, sha, mr, nr, xr, ma, na, xa) end end
  | (_secp521r1_fe_impl_cmov, [?er; ?ea; ?ef]) =>
      let r := expr_val er in let a := expr_val ea in
      let tr := fe_at_ptr r in let ta := fe_at_ptr a in
      let fl := lazymatch expr_val ef with bool_int ?b => b end in
      lazymatch tr with (?shr, ?mr, ?nr, ?xr) =>
        lazymatch ta with (?sha, ?ma, ?na, ?xa) =>
          forward_call (r, a, shr, sha, mr, nr, xr, ma, na, xa, fl) end end
  | (_secp521r1_fe_impl_mul_int_unchecked, [?er; ?ek]) =>
      let r := expr_val er in let k := expr_val ek in
      let t := fe_at_ptr r in
      lazymatch t with (?sh, ?m, ?n, ?x) => forward_call (r, sh, m, n, x, k) end
  | (_secp521r1_fe_impl_set_int_unchecked, [?er; ?ek]) =>
      let r := expr_val er in let k := expr_val ek in
      fe_forget r;
      let sh := fe_uninit_share r in
      forward_call (r, sh, k)
  | (?f, [?er]) =>
      let r := expr_val er in
      lazymatch f with
      | _secp521r1_fe_impl_half => idtac
      | _secp521r1_fe_impl_normalize => idtac
      | _secp521r1_fe_impl_normalize_weak => idtac
      | _secp521r1_fe_impl_normalize_var => idtac
      | _secp521r1_fe_impl_normalizes_to_zero => idtac
      | _secp521r1_fe_impl_normalizes_to_zero_var => idtac
      end;
      let t := fe_at_ptr r in
      lazymatch t with (?sh, ?m, ?n, ?x) => forward_call (r, sh, m, n, x) end
  | (?f, [?er]) =>
      let r := expr_val er in
      lazymatch f with
      | _secp521r1_fe_impl_is_zero => idtac
      | _secp521r1_fe_impl_is_odd => idtac
      end;
      let t := fe_at_ptr r in
      lazymatch t with (?sh, ?m, true, ?x) => forward_call (r, sh, m, x) end
  | (_secp521r1_fe_equal, [?ea; ?eb]) =>
      let a := expr_val ea in let b := expr_val eb in
      let ta := fe_at_ptr a in let tb := fe_at_ptr b in
      lazymatch ta with (?sha, ?ma, ?na, ?xa) =>
        lazymatch tb with (?shb, ?mb, ?nb, ?xb) =>
          forward_call (a, b, sha, shb, ma, na, xa, mb, nb, xb) end end
  | (_secp521r1_fe_verify, [?ea]) =>
      let a := expr_val ea in forward_call (a)
  | (_secp521r1_fe_verify_magnitude, [?ea; ?em]) =>
      let a := expr_val ea in let m := expr_val em in forward_call (a, Vint (Int.repr m))
  end;
  [ fe_side .. | norm_mag ].

(** A statement that is not a call. *)
Ltac fe_step :=
  lazymatch goal with
  | |- semax _ _ (Ssequence (Scall _ _ _) _) _ => fe_call
  | |- semax _ _ (Ssequence (Ssequence (Scall _ _ _) _) _) _ => fe_call
  | |- semax _ _ (Scall _ _ _) _ => fe_call
  | |- semax _ _ (Ssequence _ _) _ => forward
  end.

(** ** The end of a function *)

(** The value of the field element at [p]. *)
Ltac fe_val p :=
  lazymatch goal with
  | |- context [fe_rep _ _ _ ?x p] => x
  end.

(** Gives up the contents of the field elements that are local variables. *)
Ltac forget_local_fes :=
  repeat match goal with
  | |- context [lvar _ _ ?v] =>
      match goal with
      | |- context [fe_rep ?sh ?m ?n ?x v] => sep_apply (fe_rep_forget sh m n x v)
      end
  end.

(** The flag that a value of the member infinity stands for. *)
Ltac inf_flag v :=
  lazymatch v with
  | bool_int ?b => b
  | Vint (Int.repr (if ?b then 1 else 0)) => b
  | Vint (Int.repr 0) => constr:(false)
  | Vint (Int.repr 1) => constr:(true)
  end.

(** Makes a group element of its members at [p]. *)
Ltac gej_fold p :=
  lazymatch goal with
  | |- context [field_at ?sh t_gej [StructField _infinity] ?v p] =>
    let b := inf_flag v in
    lazymatch goal with |- context [fe_rep sh ?mx ?nx ?x (offset_val 0 p)] =>
    lazymatch goal with |- context [fe_rep sh ?my ?ny ?y (offset_val 72 p)] =>
    lazymatch goal with |- context [fe_rep sh ?mz ?nz ?z (offset_val 144 p)] =>
      sep_apply (gej_rep_intro sh mx nx x my ny y mz nz z v b p);
      [ first [lia | reflexivity] .. | ]
    end end end
  end.

Ltac ge_fold p :=
  lazymatch goal with
  | |- context [field_at ?sh t_ge [StructField _infinity] ?v p] =>
    let b := inf_flag v in
    lazymatch goal with |- context [fe_rep sh ?mx ?nx ?x (offset_val 0 p)] =>
    lazymatch goal with |- context [fe_rep sh ?my ?ny ?y (offset_val 72 p)] =>
      sep_apply (ge_rep_intro sh mx nx x my ny y v b p); [ first [lia | reflexivity] .. | ]
    end end
  end.

(** The same with the magnitudes that the members have: [ge_rep_m] and [gej_rep_m]. *)
Ltac ge_fold_m p :=
  lazymatch goal with
  | |- context [field_at ?sh t_ge [StructField _infinity] ?v p] =>
    let b := inf_flag v in
    lazymatch goal with |- context [fe_rep sh ?mx ?nx ?x (offset_val 0 p)] =>
    lazymatch goal with |- context [fe_rep sh ?my ?ny ?y (offset_val 72 p)] =>
      sep_apply (ge_rep_m_intro sh mx nx x my ny y v b p); [ reflexivity .. | ]
    end end
  end.

Ltac gej_fold_m p :=
  lazymatch goal with
  | |- context [field_at ?sh t_gej [StructField _infinity] ?v p] =>
    let b := inf_flag v in
    lazymatch goal with |- context [fe_rep sh ?mx ?nx ?x (offset_val 0 p)] =>
    lazymatch goal with |- context [fe_rep sh ?my ?ny ?y (offset_val 72 p)] =>
    lazymatch goal with |- context [fe_rep sh ?mz ?nz ?z (offset_val 144 p)] =>
      sep_apply (gej_rep_m_intro sh mx nx x my ny y mz nz z v b p); [ reflexivity .. | ]
    end end end
  end.
