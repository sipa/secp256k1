(** The invariant of the loop of secp256k1_modinv64_521 (src/modinv64_impl.h) on the limbs of
    d, e, f, g, and what it gives for the calls in that function. *)
Require Import fv521.base fv521.spec_modinv_inner fv521.mi8_lemmas.

(** After [i] iterations, for the argument [X] and the modulus [M]. *)
Definition mi8_inv (M X i zeta : Z) (ld le lf lg : list Z) : Prop :=
  mi_inv M X i zeta (s62_val ld) (s62_val le) (s62_val lf) (s62_val lg) /\
  de_limbs_ok ld /\ de_limbs_ok le /\
  - 2 * M < s62_val ld < M /\ - 2 * M < s62_val le < M /\
  Zlength lf = 9 /\ Zlength lg = 9 /\ fg_limbs_ok lf /\ fg_limbs_ok lg /\
  (0 < i -> Forall (fun a => 0 <= a < 2^62) (sublist 0 8 lf)).

Lemma s62_val_mod : forall l, Zlength l = 9 -> s62_val l mod 2^62 = Znth 0 l mod 2^62.
Proof.
  intros l H. rewrite <- signed62_val_s62_val by exact H. destruct_list9 l.
  apply signed62_val_mod.
Qed.

Lemma s62_val_sign : forall l, Zlength l = 9 ->
  Forall (fun a => 0 <= a < 2^62) (sublist 0 8 l) -> (Znth 8 l <? 0) = (s62_val l <? 0).
Proof.
  intros l H Hl. rewrite <- signed62_val_s62_val by exact H. destruct_list9 l.
  change (sublist 0 8 [z; z0; z1; z2; z3; z4; z5; z6; z7]) with [z; z0; z1; z2; z3; z4; z5; z6]
    in Hl.
  split_Forall. apply signed62_val_sign; assumption.
Qed.

Lemma de_limbs_ok_init : forall a, 0 <= a < 2^62 -> de_limbs_ok [a; 0; 0; 0; 0; 0; 0; 0; 0].
Proof.
  intros a Ha. split; [reflexivity|].
  split; [|change (Znth 8 [a; 0; 0; 0; 0; 0; 0; 0; 0]) with 0; lia].
  change (sublist 0 8 [a; 0; 0; 0; 0; 0; 0; 0; 0]) with [a; 0; 0; 0; 0; 0; 0; 0].
  repeat (apply Forall_cons; [lia|]). apply Forall_nil.
Qed.

Lemma s62_val_init : forall a, s62_val [a; 0; 0; 0; 0; 0; 0; 0; 0] = a.
Proof. intro a. unfold s62_val, fold_right. ring. Qed.

Lemma fg_limbs_ok_open : forall l, Forall (fun a => - 2^62 < a < 2^62) l -> fg_limbs_ok l.
Proof. intros l H. eapply Forall_impl; [|exact H]. cbv beta. intros; lia. Qed.

Section Inv.

Variables (v : list Z) (M : Z).
Hypothesis Hpre : modinv64_521_pre v M.

(** d = 0, e = 1, f = M, g = x, zeta = -1. *)
Lemma mi8_inv_init : forall lm,
  Zlength lm = 9 -> Forall (fun a => - 2^62 < a < 2^62) lm -> signed62_val lm = M ->
  mi8_inv M (signed62_val v) 0 (-1) [0; 0; 0; 0; 0; 0; 0; 0; 0] [1; 0; 0; 0; 0; 0; 0; 0; 0] lm v.
Proof.
  intros lm Hlen Hlm HlmM. destruct Hpre as (Hlenv & Hv & HM & HoddM & HX & Hgcd).
  unfold mi8_inv. rewrite !s62_val_init.
  rewrite <- (signed62_val_s62_val lm), <- (signed62_val_s62_val v) by assumption.
  rewrite HlmM.
  split; [apply mi_inv_init; lia|].
  split; [apply de_limbs_ok_init; lia|]. split; [apply de_limbs_ok_init; lia|].
  split; [lia|]. split; [lia|]. split; [exact Hlen|]. split; [exact Hlenv|].
  split; [apply fg_limbs_ok_open; exact Hlm|]. split; [apply fg_limbs_ok_open; exact Hv|].
  lia.
Qed.

Section Step.

Variables (i zeta : Z) (ld le lf lg : list Z).
Hypothesis Hi : 0 <= i < 20.
Hypothesis Hinv : mi8_inv M (signed62_val v) i zeta ld le lf lg.

(** The precondition of secp256k1_modinv64_521_divsteps_61. *)
Lemma mi8_inv_divsteps_pre :
  - 2^30 <= zeta <= 2^30 /\ Z.odd (s62_val lf) = true /\
  s62_val lf mod 2^62 = Znth 0 lf mod 2^62 /\ s62_val lg mod 2^62 = Znth 0 lg mod 2^62.
Proof.
  destruct Hpre as (Hlenv & Hv & HM & HoddM & HX & Hgcd).
  destruct Hinv as (Hmi & _ & _ & _ & _ & Hlf & Hlg & _).
  destruct (mi_inv_facts _ _ _ _ _ _ _ _ HoddM HX (proj1 Hi) Hmi) as (Hodd & Hz & _).
  split; [lia|]. split; [exact Hodd|]. split; apply s62_val_mod; assumption.
Qed.

Variables (u v0 q r : Z).
Hypothesis Hf : u * s62_val lf + v0 * s62_val lg =
                2^62 * dst_f (hdivsteps 61 (zeta, s62_val lf, s62_val lg)).
Hypothesis Hg : q * s62_val lf + r * s62_val lg =
                2^62 * dst_g (hdivsteps 61 (zeta, s62_val lf, s62_val lg)).

(** The precondition of secp256k1_modinv64_521_update_fg_62. *)
Lemma mi8_inv_fg_pre :
  (2^62 | u * s62_val lf + v0 * s62_val lg) /\ (2^62 | q * s62_val lf + r * s62_val lg) /\
  - 2^62 * 2^(62 * 9) <= u * s62_val lf + v0 * s62_val lg < 2^62 * 2^(62 * 9) /\
  - 2^62 * 2^(62 * 9) <= q * s62_val lf + r * s62_val lg < 2^62 * 2^(62 * 9).
Proof.
  destruct Hpre as (Hlenv & Hv & HM & HoddM & HX & Hgcd).
  destruct Hinv as (Hmi & _).
  destruct (mi_inv_next _ _ _ _ _ _ _ _ HoddM HX (proj1 Hi) Hmi) as (_ & Hbf & Hbg).
  split; [exists (dst_f (hdivsteps 61 (zeta, s62_val lf, s62_val lg))); rewrite Hf; ring|].
  split; [exists (dst_g (hdivsteps 61 (zeta, s62_val lf, s62_val lg))); rewrite Hg; ring|].
  split; [apply (fg_range M _ _ Hbf (proj2 HM) Hf) | apply (fg_range M _ _ Hbg (proj2 HM) Hg)].
Qed.

(** The invariant after the three calls. *)
Lemma mi8_inv_step : forall ld' le' lf' lg',
  trans_ok u v0 q r ->
  de_limbs_ok ld' -> de_limbs_ok le' ->
  - 2 * M < s62_val ld' < M -> - 2 * M < s62_val le' < M ->
  (2^62 * s62_val ld') mod M = (u * s62_val ld + v0 * s62_val le) mod M ->
  (2^62 * s62_val le') mod M = (q * s62_val ld + r * s62_val le) mod M ->
  Zlength lf' = 9 -> Zlength lg' = 9 -> fg_limbs_ok lf' -> fg_limbs_ok lg' ->
  Forall (fun a => 0 <= a < 2^62) (sublist 0 8 lf') ->
  2^62 * s62_val lf' = u * s62_val lf + v0 * s62_val lg ->
  2^62 * s62_val lg' = q * s62_val lf + r * s62_val lg ->
  mi8_inv M (signed62_val v) (i + 1) (dst_e (hdivsteps 61 (zeta, s62_val lf, s62_val lg)))
    ld' le' lf' lg'.
Proof.
  intros ld' le' lf' lg' Ht Hld' Hle' Hd' He' HD' HE' Hlf' Hlg' Hfl' Hgl' Hf8 HF' HG'.
  destruct Hpre as (Hlenv & Hv & HM & HoddM & HX & Hgcd).
  destruct Hinv as (Hmi & _).
  unfold mi8_inv. repeat (split; [assumption|]).
  split; [|repeat (split; [assumption|]); intros _; exact Hf8].
  apply (mi_inv_step M (signed62_val v) i zeta (s62_val ld) (s62_val le) (s62_val lf) (s62_val lg)
           u v0 q r); try assumption; [lia | exact (proj1 Ht)].
Qed.

End Step.

(** After the loop: the sign argument of secp256k1_modinv64_521_normalize_62, and the
    result. *)
Lemma mi8_inv_sign : forall i zeta ld le lf lg,
  mi8_inv M (signed62_val v) i zeta ld le lf lg -> is_i64 (Znth 8 lf).
Proof.
  intros i zeta ld le lf lg (_ & _ & _ & _ & _ & Hlf & _ & Hfl & _).
  assert (H : - 2^62 <= Znth 8 lf < 2^62) by (apply (proj1 (Forall_Znth _ _) Hfl); lia).
  unfold is_i64. lia.
Qed.

Lemma mi8_inv_final : hdivsteps_converge -> forall zeta ld le lf lg lr,
  mi8_inv M (signed62_val v) 20 zeta ld le lf lg ->
  Zlength lr = 9 -> Forall (fun a => 0 <= a < 2^62) lr ->
  s62_val lr = (if Znth 8 lf <? 0 then - s62_val ld else s62_val ld) mod M ->
  modinv64_521_post v lr M.
Proof.
  intros Hconv zeta ld le lf lg lr Hinv Hlen Hlr Hval.
  destruct Hpre as (Hlenv & Hv & HM & HoddM & HX & Hgcd).
  destruct Hinv as (Hmi & _ & _ & _ & _ & Hlf & _ & _ & _ & Hf8).
  assert (Hsign : (Znth 8 lf <? 0) = (s62_val lf <? 0))
    by (apply s62_val_sign; [exact Hlf | apply Hf8; lia]).
  assert (HM3 : 3 <= M < 2^521) by lia.
  pose proof (mi_inv_final Hconv M (signed62_val v) zeta _ _ _ _ (Znth 8 lf) HoddM HM3 HX Hgcd Hmi
                Hsign) as Hfin.
  cbv zeta in Hfin. rewrite <- Hval in Hfin. rewrite <- (signed62_val_s62_val lr Hlen) in Hfin.
  unfold modinv64_521_post. split; [exact Hlen|]. split; [exact Hlr|]. exact Hfin.
Qed.

End Inv.
