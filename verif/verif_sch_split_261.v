(** secp521r1_scalar_split_261 satisfies its specification. *)
Require Import fv521.base fv521.Sc fv521.spec_fe fv521.spec_modinv fv521.spec_scalar.
Require Import fv521.sc_lemmas fv521.sch_lemmas fv521.sch_base.

Definition Gprog : funspecs := scalar_specs.

(** The nine limbs of the scalar [x], and the facts about the limbs of its two parts. *)
Ltac split_limbs x Hx :=
  let Hlen := fresh "Hlen" in let Ul := fresh "Ul" in let Hv := fresh "Hv" in
  let l := fresh "l" in
  pose proof (sc_limbs_Zlength x) as Hlen;
  pose proof (sc_limbs_is_u64 x) as Ul;
  pose proof (limbs_val_scalar x Hx) as Hv;
  remember (sc_limbs x) as l eqn:El;
  destruct_list9 l;
  destruct (sc_split_261_correct _ _ _ _ _ _ _ _ _ Ul) as (Llo & Lhi & Ulo & Hlo & Uhi & Hhi);
  rewrite Hv in Hlo, Hhi;
  destruct (sc_split_261_range x Hx) as (Rlo & Rhi);
  split_Forall;
  unfold sc_at, u64s; simpl map.

(** The function, after the limbs of k are named: it reads them, and then writes r1 and r2. *)
Ltac split_exec k r1 r2 :=
  do 9 sc_step;
  forward_call (k);                         (* secp521r1_scalar_verify *)
  do 18 sc_step;
  rewrite !sc_upd_Znth_9;
  match goal with
  | El : [?k0; ?k1; ?k2; ?k3; ?k4; ?k5; ?k6; ?k7; ?k8] = sc_limbs _ |- _ =>
      rewrite (sc_split_lo_u64s k0 k1 k2 k3 k4 k5 k6 k7 k8),
              (sc_split_hi_u64s k0 k1 k2 k3 k4 k5 k6 k7 k8)
  end;
  forward_call (r1);                        (* secp521r1_scalar_verify *)
  forward_call (r2).

(** The limbs of r1 and r2 are the two parts of [x]. *)
Ltac split_result x sh1 r1 sh2 r2 :=
  match goal with
  | |- context [data_at sh1 t_scalar (u64s ?lo) r1] =>
      fold (sc_at sh1 lo r1);
      sep_apply (scalar_rep_intro sh1 lo (x mod 2^261) r1)
  end;
  match goal with
  | |- context [data_at sh2 t_scalar (u64s ?hi) r2] =>
      fold (sc_at sh2 hi r2);
      sep_apply (scalar_rep_intro sh2 hi (x / 2^261) r2)
  end.

Lemma body_scalar_split_261 : semax_body Vprog Gprog f_secp521r1_scalar_split_261 scalar_split_261_spec.
Proof.
  start_function.
  rename H into Hal.
  destruct al.
  - (* r1, r2 and k are three scalars *)
    Intros. unfold scalar_rep. Intros. rename H into Hx.
    split_limbs x Hx.
    change (data_at_ sh1 t_scalar r1)
      with (data_at sh1 t_scalar
              [Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef] r1).
    change (data_at_ sh2 t_scalar r2)
      with (data_at sh2 t_scalar
              [Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef] r2).
    split_exec k r1 r2.
    split_result x sh1 r1 sh2 r2.
    change [u64 z; u64 z0; u64 z1; u64 z2; u64 z3; u64 z4; u64 z5; u64 z6; u64 z7]
      with (u64s [z; z0; z1; z2; z3; z4; z5; z6; z7]).
    fold (sc_at shk [z; z0; z1; z2; z3; z4; z5; z6; z7] k).
    sep_apply (scalar_rep_intro shk [z; z0; z1; z2; z3; z4; z5; z6; z7] x k).
    { rewrite El. apply sc_limbs_is_u64. }
    entailer!.
  - (* r1 is k *)
    subst k. Intros. unfold scalar_rep. Intros. rename H into Hx.
    split_limbs x Hx.
    change (data_at_ sh2 t_scalar r2)
      with (data_at sh2 t_scalar
              [Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef] r2).
    split_exec r1 r1 r2.
    split_result x sh1 r1 sh2 r2.
    entailer!.
  - (* r2 is k *)
    subst k. Intros. unfold scalar_rep. Intros. rename H into Hx.
    split_limbs x Hx.
    change (data_at_ sh1 t_scalar r1)
      with (data_at sh1 t_scalar
              [Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef; Vundef] r1).
    split_exec r2 r1 r2.
    split_result x sh1 r1 sh2 r2.
    entailer!.
Qed.
