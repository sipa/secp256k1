(** secp521r1_ge_to_bytes, secp521r1_ge_from_bytes and the functions that do their work satisfy
    their specifications, given that of memcpy ([memcpy_memvals_spec] of by_memvals.v: memcpy
    copies memory values). *)
Require Import fv521.base fv521.spec_libc fv521.by_memvals fv521.spec_fe fv521.fe_lemmas
  fv521.spec_group fv521.gs_storage fv521.by_spec.

Definition Gprog : funspecs := [memcpy_memvals_spec] ++ fe_specs ++ group_specs ++ by_specs.

Lemma body_ge_impl_to_bytes :
  semax_body Vprog Gprog f_secp521r1_ge_impl_to_bytes ge_to_bytes_impl_spec.
Proof.
  start_function.
  assert_PROP (field_compatible t_ge_storage [] v_s) as FCs by entailer!.
  forward_call (v_s, a, Tsh, sha, mx, nx, my, ny, x, y, inf).
  (* memcpy(buf, &s, 144) *)
  sep_apply (ge_storage_rep_bytes Tsh x y v_s ltac:(auto)). unfold ge_bytes_rep at 1. Intros wx wy.
  rename H1 into Hlx, H2 into Hux, H3 into Hvx, H4 into Hly, H5 into Huy, H6 into Hvy.
  assert (Hlen : Zlength (wx ++ wy) = 18) by (rewrite Zlength_app; lia).
  replace 144 with (8 * Zlength (wx ++ wy)) at 1 by lia.
  forward_call memcpy_spec_sub (buf, v_s, shb, Tsh, wx ++ wy).
  { rewrite Hlen. entailer!. }
  (* The local variable is memory again. *)
  sep_apply (u64s_bytes_at_memory_block Tsh (wx ++ wy) v_s). rewrite Hlen.
  change (8 * 18) with (sizeof t_ge_storage).
  rewrite (memory_block_data_at_ Tsh t_ge_storage v_s FCs).
  sep_apply (ge_bytes_rep_intro shb x y wx wy buf Hlx Hux Hvx Hly Huy Hvy).
  entailer!.
Qed.

Lemma body_ge_to_bytes :
  semax_body Vprog Gprog f_secp521r1_ge_to_bytes ge_to_bytes_spec.
Proof.
  start_function.
  assert_PROP (isptr a) as Ha by entailer!.
  forward_call (a).
  forward_call (buf, a, shb, sha, mx, nx, my, ny, x, y, inf).
  entailer!.
Qed.

Lemma body_ge_impl_from_bytes :
  semax_body Vprog Gprog f_secp521r1_ge_impl_from_bytes ge_from_bytes_impl_spec.
Proof.
  start_function.
  assert_PROP (field_compatible t_ge_storage [] v_s) as FCs by entailer!.
  (* memcpy(&s, buf, 144) *)
  unfold ge_bytes_rep at 1. Intros wx wy.
  rename H into Hlx, H0 into Hux, H1 into Hvx, H2 into Hly, H3 into Huy, H4 into Hvy.
  assert (Hlen : Zlength (wx ++ wy) = 18) by (rewrite Zlength_app; lia).
  change (data_at_ Tsh (Tstruct _secp521r1_ge_storage noattr) v_s) with (data_at_ Tsh t_ge_storage v_s).
  rewrite <- (memory_block_data_at_ Tsh t_ge_storage v_s FCs).
  change (sizeof t_ge_storage) with (8 * 18). rewrite <- Hlen.
  forward_call memcpy_spec_sub (v_s, buf, Tsh, shb, wx ++ wy).
  { rewrite Hlen. entailer!. }
  (* The local variable is a secp521r1_ge_storage; the buffer is as it was. *)
  sep_apply (ge_bytes_rep_intro Tsh x y wx wy v_s Hlx Hux Hvx Hly Huy Hvy).
  sep_apply (ge_bytes_rep_storage Tsh x y v_s FCs).
  sep_apply (ge_bytes_rep_intro shb x y wx wy buf Hlx Hux Hvx Hly Huy Hvy).
  forward_call (r, v_s, shr, Tsh, x, y).
  sep_apply (ge_storage_rep_forget Tsh x y v_s).
  entailer!.
Qed.

Lemma body_ge_from_bytes :
  semax_body Vprog Gprog f_secp521r1_ge_from_bytes ge_from_bytes_spec.
Proof.
  start_function.
  forward_call (r, buf, shr, shb, x, y).
  assert_PROP (isptr r) as Hr by entailer!.
  forward_call (r).
  entailer!.
Qed.
