(** The constants of the C code: the predicates [fe_one_at] and [fe_const_b_at] of spec_group.v
    and [modinfo_fe_at] of spec_fe.v, which the specifications take as preconditions, describe
    the data that the read-only global variables are initialized with. *)
Require Import fv521.base fv521.spec_fe fv521.spec_group.

Lemma fe_one_init :
  gvar_init v_secp521r1_fe_one = map Init_int64 (map Int64.repr fe_one_limbs) /\
  gvar_readonly v_secp521r1_fe_one = true /\ gvar_info v_secp521r1_fe_one = t_fe.
Proof. repeat split. Qed.

Lemma fe_const_b_init :
  gvar_init v_secp521r1_fe_const_b = map Init_int64 (map Int64.repr fe_const_b_limbs) /\
  gvar_readonly v_secp521r1_fe_const_b = true /\ gvar_info v_secp521r1_fe_const_b = t_fe.
Proof. repeat split. Qed.

(** The nine limbs of the modulus and the constant 1/p mod 2^62, as in [modinfo_fe_at]. *)
Lemma modinfo_init :
  gvar_init v_secp521r1_const_modinfo_fe =
    map Init_int64 (map Int64.repr ([-1; 0; 0; 0; 0; 0; 0; 0; 33554432] ++ [4611686018427387903])) /\
  gvar_readonly v_secp521r1_const_modinfo_fe = true /\
  gvar_info v_secp521r1_const_modinfo_fe = t_modinfo.
Proof. repeat split. Qed.

(** The values of the constants. *)
Lemma fe_one_value : feval fe_one_limbs = 1.
Proof. reflexivity. Qed.

Lemma fe_const_b_value : feval fe_const_b_limbs = b521.
Proof. reflexivity. Qed.

Lemma modinfo_value :
  signed62_val [-1; 0; 0; 0; 0; 0; 0; 0; 33554432] = p521 /\
  (4611686018427387903 * p521) mod 2 ^ 62 = 1.
Proof. split; reflexivity. Qed.
