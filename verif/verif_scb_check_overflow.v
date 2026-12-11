(** secp521r1_scalar_check_overflow satisfies its specification. *)
Require Import fv521.scb_base.

Lemma body_scalar_check_overflow : semax_body Vprog Gprog f_secp521r1_scalar_check_overflow scalar_check_overflow_spec.
Proof.
  start_function.
  rename H into Hlen, H0 into Ul.
  unfold sc_at, sc_order_at.
  pose proof sc_order_limbs_is_u64 as Uo.
  assert (Hleno : Zlength sc_order_limbs = 9) by reflexivity.
  pose proof sc_order_limbs_val as Hvo.
  remember sc_order_limbs as lo eqn:Elo.
  unfold u64s.
  forward. forward.
  (* yes, no: the limbs of a above limb i are more, less than those of n. *)
  forward_loop
    (EX i : Z,
     PROP (-1 <= i <= 8)
     LOCAL (temp _i (Vint (Int.repr i));
            temp _yes (bool_int (limbs_val (sublist (i + 1) 9 lo) <?
                                 limbs_val (sublist (i + 1) 9 l)));
            temp _no (bool_int (limbs_val (sublist (i + 1) 9 l) <?
                                limbs_val (sublist (i + 1) 9 lo)));
            temp _a a; gvars gv)
     SEP (data_at sh t_scalar (map Vlong (map Int64.repr l)) a;
          data_at Ers (tarray tulong 9) (map Vlong (map Int64.repr lo))
            (gv _secp521r1_scalar_order)))%assert
    break:
    (PROP ()
     LOCAL (temp _no (bool_int (limbs_val l <? n521)); temp _a a; gvars gv)
     SEP (data_at sh t_scalar (map Vlong (map Int64.repr l)) a;
          data_at Ers (tarray tulong 9) (map Vlong (map Int64.repr lo))
            (gv _secp521r1_scalar_order))).
  - forward. Exists 8. change (8 + 1) with 9. rewrite !sublist_nil. entailer!.
  - Intros i.
    forward_if.
    + assert (Uai : is_u64 (Znth i l)) by (apply sublist.Forall_Znth; [lia | assumption]).
      assert (Ubi : is_u64 (Znth i lo)) by (apply sublist.Forall_Znth; [lia | assumption]).
      assert (Hsl : sublist i 9 l = Znth i l :: sublist (i + 1) 9 l) by (apply sublist_next; lia).
      assert (Hso : sublist i 9 lo = Znth i lo :: sublist (i + 1) 9 lo)
        by (apply sublist_next; lia).
      pose proof (limbs_lt_cons (Znth i lo) (Znth i l) (sublist (i + 1) 9 lo)
                    (sublist (i + 1) 9 l) Ubi Uai) as Hyes.
      pose proof (limbs_lt_cons' (Znth i l) (Znth i lo) (sublist (i + 1) 9 l)
                    (sublist (i + 1) 9 lo) Uai Ubi) as Hno.
      rewrite <- Hsl, <- Hso in Hyes, Hno.
      forward. forward. forward.
      rewrite cmpu64_gt by assumption. rewrite flag_step, <- Hyes.
      forward. forward. forward.
      rewrite cmpu64_lt by assumption. rewrite flag_step, <- Hno.
      forward.
      Exists (i - 1). replace (i - 1 + 1) with i by lia.
      entailer!.
    + assert (i = -1) by lia. subst i. change (-1 + 1) with 0.
      rewrite !sublist_same by lia. rewrite Hvo.
      forward.
      entailer!.
  - forward.
    apply prop_right. rewrite Z.leb_antisym.
    destruct (limbs_val l <? n521); reflexivity.
Qed.
