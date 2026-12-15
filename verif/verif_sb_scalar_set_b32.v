(** secp521r1_scalar_set_b32 (src/modules/secp521r1/main_impl.h) satisfies its specification:
    the scalar is the number that the 32 bytes stand for. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_scalar.
Require Import fv521.spec_libc fv521.by_memvals fv521.mem_bytes fv521.spec_schnorr.
Require Import fv521.sb_bytes fv521.sb_mem.
Require fv521.Schnorr.

Definition Gprog : funspecs := [memcpy_memvals_spec; scalar_set_b66_spec].

Lemma body_scalar_set_b32 :
  semax_body Vprog Gprog f_secp521r1_scalar_set_b32 scalar_set_b32_spec.
Proof.
  start_function.
  rename H into Hl, H0 into Hb.
  (* unsigned char buf[66] = {0} *)
  change (data_at_ Tsh (tarray tuchar 66) v_buf)
    with (data_at Tsh (tarray tuchar 66)
            (Zrepeat (Vint (Int.repr 0)) 0 ++ Zrepeat Vundef 66) v_buf).
  do 66 init_zero_step.
  change (Zrepeat Vundef 0) with (@nil val). rewrite app_nil_r.
  rewrite <- (bytes_at_Zrepeat Tsh 0 66 v_buf) by lia.
  (* memcpy(buf + 34, b32, 32) *)
  rewrite (bytes_at_split Tsh (Zrepeat 0 66) 34 v_buf) by (rewrite Zlength_Zrepeat; lia).
  rewrite Zlength_Zrepeat, !sublist_Zrepeat_bytes by lia.
  change (34 - 0) with 34. change (66 - 34) with 32.
  sep_apply (bytes_at_memory_block Tsh (Zrepeat 0 32) (offset_val 34 v_buf)).
  rewrite Zlength_Zrepeat by lia.
  forward_call memcpy_bytes_sub (offset_val 34 v_buf, b32, Tsh, shb, bs).
  { rewrite Hl. entailer!. }
  { rewrite Hl. cancel. }
  sep_apply (bytes_at_cat Tsh (Zrepeat 0 34) bs 34 v_buf (Zlength_Zrepeat Z 0 34 ltac:(lia))).
  destruct (set_b32_bytes bs Hl Hb) as [Hl66 Hb66].
  (* secp521r1_scalar_set_b66(r, buf, NULL): the number is below n and is not reduced *)
  forward_call (r, v_buf, nullval, shr, Tsh, Tsh, Zrepeat 0 34 ++ bs, false, gv).
  { rewrite emp_sepcon. cancel. }
  assert (Hv : be_val (Zrepeat 0 34 ++ bs) mod n521 = Schnorr.int bs)
    by exact (set_b32_value bs Hl Hb).
  rewrite Hv.
  sep_apply (bytes_at_data_at_ Tsh (Zrepeat 0 34 ++ bs) v_buf). rewrite Hl66.
  entailer!.
Qed.
