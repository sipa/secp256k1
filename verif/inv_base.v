(** Lemmas for the Verifiable C proofs of the inverse and the square root: field elements whose
    contents do not matter any more, the modulus data secp521r1_const_modinfo_fe as the argument
    of the modular inverse, and the pre- and postcondition of the modular inverse for a field
    element. *)
Require Import fv521.base fv521.spec_modinv fv521.spec_fe fv521.fe_lemmas fv521.inv_lemmas.

Lemma fe_rep_data_at_ : forall sh m n x p, fe_rep sh m n x p |-- data_at_ sh t_fe p.
Proof. intros. unfold fe_rep, fe_at. Intros l. cancel. Qed.

(** The output of a function whose input may be the same field element ([alias]): once the input
    is not needed any more, the output can be written. *)
Lemma fe_out_alias : forall (alias : bool) shr sha m n x a r, (alias = true -> a = r) ->
  (if alias then emp else data_at_ shr t_fe r) * fe_rep (if alias then shr else sha) m n x a |--
  data_at_ shr t_fe r * (if alias then emp else fe_rep sha m n x a).
Proof.
  intros alias shr sha m n x a r H. destruct alias.
  - rewrite (H eq_refl). sep_apply (fe_rep_data_at_ shr m n x r). cancel.
  - cancel.
Qed.

(** The limbs of a normalized field element. *)
Lemma fe_rep_norm_elim : forall sh m x p,
  fe_rep sh m true x p |--
  EX l : list Z, !! (fe_norm l /\ feq (feval l) x) && fe_at sh l p.
Proof. intros. unfold fe_rep. Intros l. Exists l. entailer!. Qed.

(** ** The modulus data *)

(** A share of secp521r1_const_modinfo_fe. [modinfo_fe_at gv] is [modinfo_fe_part Ers gv]. *)
Definition modinfo_fe_part (sh : share) (gv : globals) : mpred :=
  data_at sh t_modinfo
    (map Vlong (map Int64.repr modinfo_fe_limbs), Vlong (Int64.repr modinfo_fe_inv62))
    (gv _secp521r1_const_modinfo_fe).

Lemma modinfo_fe_at_part : forall gv, modinfo_fe_at gv = modinfo_fe_part Ers gv.
Proof. reflexivity. Qed.

Lemma modinfo_fe_facts :
  Zlength modinfo_fe_limbs = 9 /\ Forall (fun a => - 2^62 < a < 2^62) modinfo_fe_limbs /\
  signed62_val modinfo_fe_limbs = p521 /\ 0 <= modinfo_fe_inv62 < 2^62 /\
  (modinfo_fe_inv62 * p521) mod 2^62 = 1.
Proof.
  split; [reflexivity|]. split; [exact modinfo_fe_limbs_range|].
  split; [exact modinfo_fe_limbs_val|]. split; [exact modinfo_fe_inv62_range|].
  exact modinfo_fe_inv62_correct.
Qed.

Lemma Ers_split : exists sh1 sh2,
  readable_share sh1 /\ readable_share sh2 /\ sepalg.join sh1 sh2 Ers.
Proof. apply VST.veric.slice.split_readable_share. exact readable_Ers. Qed.

(** One share of the modulus data is what the modular inverse takes; the other one keeps its
    contents. *)
Lemma modinfo_fe_split : forall gv sh1 sh2, sepalg.join sh1 sh2 Ers ->
  modinfo_fe_at gv |--
  modinfo_fe_part sh1 gv * modinfo_at sh2 p521 (gv _secp521r1_const_modinfo_fe).
Proof.
  intros gv sh1 sh2 Hj. rewrite modinfo_fe_at_part. unfold modinfo_fe_part, modinfo_at.
  Exists modinfo_fe_limbs modinfo_fe_inv62.
  rewrite prop_true_andp by exact modinfo_fe_facts.
  rewrite (data_at_share_join sh1 sh2 Ers) by assumption. apply derives_refl.
Qed.

Lemma modinfo_value_defined : forall (lm : list Z) (minv : Z), Zlength lm = 9 ->
  value_defined t_modinfo (map Vlong (map Int64.repr lm), Vlong (Int64.repr minv)).
Proof.
  intros lm minv H. destruct_list9 lm.
  rewrite value_defined_eq. simpl. split.
  - rewrite value_defined_eq. simpl. rewrite value_defined_eq. simpl.
    split; [reflexivity|]. repeat constructor.
  - rewrite value_defined_eq. unfold value_defined_byvalue. simpl. exact I.
Qed.

(** Two readable shares of the same data have the same contents. *)
Lemma data_at_cohere_join : forall sh1 sh2 sh t (v1 v2 : reptype t) p,
  readable_share sh1 -> readable_share sh2 -> sepalg.join sh1 sh2 sh ->
  value_defined t v1 -> value_defined t v2 ->
  data_at sh1 t v1 p * data_at sh2 t v2 p |-- data_at sh t v1 p.
Proof.
  intros. assert_PROP (v1 = v2) by (apply data_at_values_cohere; assumption).
  subst v2. rewrite (data_at_share_join sh1 sh2 sh) by assumption. apply derives_refl.
Qed.

(** The modular inverse gives back the modulus data with contents that it does not specify; they
    are those of the other share. *)
Lemma modinfo_fe_join : forall gv sh1 sh2,
  readable_share sh1 -> readable_share sh2 -> sepalg.join sh1 sh2 Ers ->
  modinfo_fe_part sh1 gv * modinfo_at sh2 p521 (gv _secp521r1_const_modinfo_fe) |--
  modinfo_fe_at gv.
Proof.
  intros gv sh1 sh2 Hr1 Hr2 Hj. rewrite modinfo_fe_at_part. unfold modinfo_fe_part, modinfo_at.
  Intros lm minv.
  apply data_at_cohere_join; try assumption;
    apply modinfo_value_defined; [reflexivity | assumption].
Qed.

(** ** The modular inverse of a field element *)

(** The limbs of a normalized field element are a valid argument of the modular inverse. *)
Lemma modinv_pre_fe : forall l v,
  fe_norm l -> Zlength v = 9 -> Forall (fun a => 0 <= a < 2^62) v -> signed62_val v = feval l ->
  modinv64_521_pre v p521.
Proof.
  intros l v Hn Hlen Hr Hv. pose proof (fe_norm_range l Hn) as Hx.
  unfold modinv64_521_pre. rewrite Hv.
  split; [assumption|]. split.
  { eapply Forall_impl; [|exact Hr]. cbv beta. intros; lia. }
  split; [exact p521_range|]. split; [exact p521_odd|]. split; [assumption|].
  intro. apply p521_gcd. lia.
Qed.

(** Its result is a valid argument of secp521r1_fe_from_signed62 and has the value x^(p-2). *)
Lemma modinv_post_fe : forall l v v' xa,
  fe_norm l -> feq (feval l) xa -> signed62_val v = feval l -> modinv64_521_post v v' p521 ->
  Zlength v' = 9 /\ Forall (fun a => 0 <= a < 2^62) v' /\ 0 <= signed62_val v' < p521 /\
  feq (signed62_val v') (finv xa).
Proof.
  intros l v v' xa Hn Hxa Hv (Hlen & Hr & Hy & H0 & H1). rewrite Hv in H0, H1.
  split; [assumption|]. split; [assumption|]. split; [assumption|].
  apply (modinv_result_finv (feval l)); try assumption. apply fe_norm_range. assumption.
Qed.
