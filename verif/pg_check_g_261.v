(** secp521r1_pre_g_261: each entry is the one before it plus 2^262 G ([seg_ok] of
    pg_curve.v), in four parts of 1024 entries. Each proof is a computation of about 10
    seconds. *)
From Stdlib Require Import ZArith List Bool Lia.
Require Import fv521.pg_curve fv521.pg_lists fv521.pg_dbl.

Lemma pre_g_261_seg_0 : seg_ok pg_d261 0 1024 pre_g_261_list = true.
Proof. vm_cast_no_check (eq_refl true). Qed.

Lemma pre_g_261_seg_1 : seg_ok pg_d261 1024 1024 pre_g_261_list = true.
Proof. vm_cast_no_check (eq_refl true). Qed.

Lemma pre_g_261_seg_2 : seg_ok pg_d261 2048 1024 pre_g_261_list = true.
Proof. vm_cast_no_check (eq_refl true). Qed.

Lemma pre_g_261_seg_3 : seg_ok pg_d261 3072 1024 pre_g_261_list = true.
Proof. vm_cast_no_check (eq_refl true). Qed.

Lemma pre_g_261_segs : forall k, (k < 4)%nat ->
  seg_ok pg_d261 (k * 1024) 1024 pre_g_261_list = true.
Proof.
  intros k Hk. destruct k as [|[|[|[|k]]]];
    [exact pre_g_261_seg_0 | exact pre_g_261_seg_1 | exact pre_g_261_seg_2
    | exact pre_g_261_seg_3 | lia].
Qed.
