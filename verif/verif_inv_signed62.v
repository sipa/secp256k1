(** secp521r1_fe_to_signed62 and secp521r1_fe_from_signed62 satisfy their specifications. *)
Require Import fv521.base fv521.spec_modinv fv521.spec_fe fv521.spec_inv_signed62.
Require Import fv521.inv_lemmas.

Definition Gprog : funspecs := signed62_specs ++ fe_specs.

(** The shifts of a 64-bit value by a constant, as the symbolic execution of an assignment to an
    array element leaves them. *)
Lemma shl64_repr : forall x n, is_u64 x -> 0 <= n < 64 ->
  Int64.shl (Int64.repr x) (Int64.repr n) = Int64.repr (Z.shiftl x n).
Proof.
  unfold is_u64; intros. unfold Int64.shl.
  rewrite !Int64.unsigned_repr by rep_lia. reflexivity.
Qed.

Lemma shru64_repr : forall x n, is_u64 x -> 0 <= n < 64 ->
  Int64.shru (Int64.repr x) (Int64.repr n) = Int64.repr (Z.shiftr x n).
Proof.
  unfold is_u64; intros. unfold Int64.shru.
  rewrite !Int64.unsigned_repr by rep_lia. reflexivity.
Qed.

Ltac norm_shifts :=
  repeat first [ rewrite shl64_repr by first [solve_u64 | lia]
               | rewrite shru64_repr by first [solve_u64 | lia] ];
  norm64.

(** One statement of the function; nothing once the postcondition is left to prove. *)
Ltac step := lazymatch goal with |- semax _ _ _ _ => forward; norm_shifts end.

Lemma signed62_is_u64 : forall v, Forall (fun a => 0 <= a < 2^62) v -> Forall is_u64 v.
Proof. intros v H. eapply Forall_impl; [|exact H]. unfold is_u64. cbv beta. intros; lia. Qed.

Lemma body_fe_to_signed62 :
  semax_body Vprog Gprog f_secp521r1_fe_to_signed62 fe_to_signed62_spec.
Proof.
  start_function.
  rename H into Hn.
  pose proof (fe_mag_is_u64 _ _ (fe_norm_mag _ Hn)) as Ul.
  destruct (to_signed62_correct l Hn) as (Hlen & Hr & Hv).
  destruct Hn as (a0 & a1 & a2 & a3 & a4 & a5 & a6 & a7 & a8 & -> & _).
  split_Forall.
  unfold fe_at, u64s; simpl map.
  change (data_at_ shr t_signed62 r)
    with (data_at shr t_signed62
            [Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef] r).
  forward_call (a).                         (* secp521r1_fe_verify *)
  repeat step.
  Exists (to_signed62_limbs [a0; a1; a2; a3; a4; a5; a6; a7; a8]).
  unfold signed62_at, fe_at, u64s. cbv [to_signed62_limbs map].
  entailer!.
Qed.

Lemma body_fe_from_signed62 :
  semax_body Vprog Gprog f_secp521r1_fe_from_signed62 fe_from_signed62_spec.
Proof.
  start_function.
  rename H into Hlen, H0 into Hr, H1 into Hv.
  (* The loop only has VERIFY_CHECKs. *)
  forward.
  forward_loop
    (EX i : Z, PROP (0 <= i <= 8)
     LOCAL (temp _i (Vint (Int.repr i)); temp _r r; temp _a a)
     SEP (data_at_ shr t_fe r; signed62_at sha v a))%assert
    continue:
    (EX i : Z, PROP (0 <= i < 8)
     LOCAL (temp _i (Vint (Int.repr i)); temp _r r; temp _a a)
     SEP (data_at_ shr t_fe r; signed62_at sha v a))%assert
    break:
    (PROP () LOCAL (temp _r r; temp _a a)
     SEP (data_at_ shr t_fe r; signed62_at sha v a))%assert.
  { Exists 0. entailer!. }
  { Intros i. forward_if.
    - forward. Exists i. entailer!.
    - forward. entailer!. }
  { Intros i. forward. Exists (i + 1). entailer!. }
  pose proof (signed62_is_u64 _ Hr) as Uv.
  destruct_list9 v.
  destruct (from_signed62_correct _ _ _ _ _ _ _ _ _ Hr Hv) as (Hn & Hval).
  split_Forall.
  unfold signed62_at; simpl map.
  change (data_at_ shr t_fe r)
    with (data_at shr t_fe
            [Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef] r).
  repeat step.
  Exists (from_signed62_limbs [z; z0; z1; z2; z3; z4; z5; z6; z7]).
  unfold signed62_at, fe_at, u64s. cbv [from_signed62_limbs map].
  entailer!.
Qed.
