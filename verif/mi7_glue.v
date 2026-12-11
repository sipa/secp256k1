(** For the proof of secp256k1_modinv64_521_var: the lemmas of mi7_lemmas.v in terms of the limbs
    of f and g as the C code has them (the first [len] of 9), and facts about 64-bit words. *)
Require Import fv521.base fv521.spec_modinv_inner fv521.mi7_lemmas.

Lemma mi7_s62_val : forall l, s62_val l = mi7_s62 l.
Proof. reflexivity. Qed.

(** ** The first [len] limbs *)

Lemma mi7_sublist_top : forall len (l : list Z), 1 <= len <= Zlength l ->
  sublist 0 len l = sublist 0 (len - 1) l ++ [Znth (len - 1) l].
Proof.
  intros. rewrite (sublist_split 0 (len - 1) len) by lia.
  rewrite (sublist_one (len - 1) len) by lia. reflexivity.
Qed.

Lemma mi7_sublist_head : forall len (l : list Z), 1 <= len <= Zlength l ->
  sublist 0 len l = Znth 0 l :: sublist 1 len l.
Proof.
  intros. rewrite (sublist_split 0 1 len) by lia.
  rewrite (sublist_one 0 1) by lia. reflexivity.
Qed.

Lemma mi7_fg_mod : forall len l, Zlength l = 9 -> 1 <= len <= 9 ->
  s62_val (sublist 0 len l) mod 2^62 = Znth 0 l mod 2^62.
Proof.
  intros. rewrite mi7_sublist_head by lia. apply mi7_s62_mod.
Qed.

Lemma mi7_sublist_Forall_Znth : forall (P : Z -> Prop) n (l : list Z) i,
  Forall P (sublist 0 n l) -> 0 <= i < n -> n <= Zlength l -> P (Znth i l).
Proof.
  intros P n l i H Hi Hn.
  pose proof (proj1 (Forall_Znth (sublist 0 n l) _) H i) as HZ.
  rewrite Zlength_sublist, Znth_sublist, Z.add_0_r in HZ by lia. apply HZ. lia.
Qed.

Lemma mi7_fg_limb : forall len l i, Zlength l = 9 -> 1 <= len <= 9 ->
  fg_limbs_ok (sublist 0 len l) -> 0 <= i < len -> - 2^62 <= Znth i l < 2^62.
Proof.
  intros len l i Hl Hlen H Hi.
  apply (mi7_sublist_Forall_Znth (fun a => - 2^62 <= a < 2^62) len l i H Hi). lia.
Qed.

(** After the update of f and g: the limbs below the top one are in [0, 2^62). *)
Section Limbs.
Variables (len : Z) (l : list Z).
Hypothesis Hl : Zlength l = 9.
Hypothesis Hlen : 1 <= len <= 9.
Hypothesis Hlow : Forall (fun a => 0 <= a < 2^62) (sublist 0 (len - 1) l).
Hypothesis Hok : fg_limbs_ok (sublist 0 len l).

Lemma mi7_fg_zero_inv : s62_val (sublist 0 len l) = 0 ->
  Forall (fun a => a = 0) (sublist 0 len l).
Proof.
  pose proof (mi7_fg_limb len l (len - 1) Hl Hlen Hok ltac:(lia)) as Htop.
  rewrite mi7_sublist_top by lia. apply mi7_s62_zero_inv; assumption.
Qed.

Lemma mi7_fg_sign : Znth (len - 1) l < 0 <-> s62_val (sublist 0 len l) < 0.
Proof.
  rewrite mi7_sublist_top by lia. symmetry. apply mi7_s62_sign; assumption.
Qed.

(** The top limb [t] is 0 or -1: it can be dropped after its sign is put into the limb
    below. *)
Lemma mi7_fg_reduce : forall t, 2 <= len -> Znth (len - 1) l = t -> t = 0 \/ t = -1 ->
  let l' := upd_Znth (len - 2) l (Znth (len - 2) l + 2^62 * t) in
  Zlength l' = 9 /\ fg_limbs_ok (sublist 0 (len - 1) l') /\
  s62_val (sublist 0 (len - 1) l') = s62_val (sublist 0 len l) /\
  - 2^(62 * (len - 1)) <= s62_val (sublist 0 (len - 1) l') < 2^(62 * (len - 1)).
Proof.
  intros t Hlen2 Ht Ht01 l'.
  assert (Zlength l' = 9) as Hl' by (unfold l'; rewrite upd_Znth_Zlength; lia).
  assert (sublist 0 (len - 1) l = sublist 0 (len - 2) l ++ [Znth (len - 2) l]) as E1.
  { rewrite (mi7_sublist_top (len - 1)) by lia. replace (len - 1 - 1) with (len - 2) by lia.
    reflexivity. }
  assert (sublist 0 (len - 1) l' =
          sublist 0 (len - 2) l ++ [Znth (len - 2) l + 2^62 * t]) as E2.
  { rewrite (mi7_sublist_top (len - 1)) by lia. replace (len - 1 - 1) with (len - 2) by lia.
    unfold l'. rewrite sublist_upd_Znth_l, upd_Znth_same by lia. reflexivity. }
  assert (sublist 0 len l = sublist 0 (len - 2) l ++ [Znth (len - 2) l; t]) as E3.
  { rewrite mi7_sublist_top, E1, <- app_assoc, Ht by lia. reflexivity. }
  rewrite E1 in Hlow. apply Forall_app in Hlow. destruct Hlow as [Hlow1 Hlow2].
  inversion Hlow2 as [|a ? Ha _]; subst a.
  assert (- 2^62 <= Znth (len - 2) l + 2^62 * t < 2^62) as Hnew by lia.
  split; [exact Hl'|]. rewrite E2, E3. split; [|split].
  - unfold fg_limbs_ok. apply Forall_app. split.
    + eapply Forall_impl; [|exact Hlow1]. cbv beta. intros; lia.
    + constructor; [exact Hnew | constructor].
  - rewrite !mi7_s62_val. symmetry. apply mi7_s62_reduce.
  - pose proof (mi7_s62_range _ _ Hlow1 Hnew) as H.
    rewrite <- Zlength_correct, Zlength_sublist in H by lia.
    replace (len - 2 - 0 + 1) with (len - 1) in H by lia. exact H.
Qed.

End Limbs.

(** ** 64-bit words *)

Lemma mi7_or_zero : forall a b,
  Int64.or a b = Int64.zero <-> a = Int64.zero /\ b = Int64.zero.
Proof.
  intros a b; split.
  - intro H. split.
    + rewrite <- (Int64.and_or_absorb a b), H. apply Int64.and_zero.
    + rewrite Int64.or_commut in H. rewrite <- (Int64.and_or_absorb b a), H.
      apply Int64.and_zero.
  - intros [-> ->]. apply Int64.or_zero.
Qed.

Lemma mi7_repr_zero : forall a, - 2^63 <= a < 2^63 -> Int64.repr a = Int64.zero -> a = 0.
Proof.
  intros a Ha H. apply (f_equal Int64.signed) in H.
  rewrite Int64.signed_repr, Int64.signed_zero in H by rep_lia. exact H.
Qed.

(** The OR of the limbs, as the loop over the limbs of g computes it. *)
Definition mi7_orl (l : list Z) : int64 :=
  fold_left (fun c a => Int64.or c (Int64.repr a)) l Int64.zero.

Lemma mi7_orl_snoc : forall l a, mi7_orl (l ++ [a]) = Int64.or (mi7_orl l) (Int64.repr a).
Proof. intros. unfold mi7_orl. rewrite fold_left_app. reflexivity. Qed.

Lemma mi7_orl_zero : forall l,
  mi7_orl l = Int64.zero <-> Forall (fun a => Int64.repr a = Int64.zero) l.
Proof.
  intro l. unfold mi7_orl.
  assert (forall c, fold_left (fun c a => Int64.or c (Int64.repr a)) l c = Int64.zero <->
                    c = Int64.zero /\ Forall (fun a => Int64.repr a = Int64.zero) l) as H.
  { induction l as [|a l IH]; intro c; cbn [fold_left].
    - split; [intro; split; [assumption | constructor] | intros [? _]; assumption].
    - rewrite IH, mi7_or_zero. split.
      + intros [[? ?] ?]. split; [assumption | constructor; assumption].
      + intros [? H]. inversion H; subst. repeat split; assumption. }
  rewrite H. split; [intros [_ ?]; assumption | intro; split; [reflexivity | assumption]].
Qed.

(** g = 0 exactly if limb 0 and the OR of the other limbs are 0. *)
Lemma mi7_g_zero : forall len l, Zlength l = 9 -> 1 <= len <= 9 ->
  fg_limbs_ok (sublist 0 len l) ->
  Znth 0 l = 0 -> mi7_orl (sublist 1 len l) = Int64.zero ->
  s62_val (sublist 0 len l) = 0.
Proof.
  intros len l Hl Hlen Hok H0 Hor. apply mi7_s62_zero.
  rewrite mi7_sublist_head in * by lia.
  inversion Hok as [|a l' Ha Hok']; subst a l'.
  constructor; [exact H0|].
  apply mi7_orl_zero in Hor. rewrite Forall_forall in *.
  intros a Ha'. apply mi7_repr_zero; [|apply Hor; exact Ha'].
  specialize (Hok' a Ha'). cbv beta in Hok'. lia.
Qed.

Lemma mi7_g_nonzero : forall len l, Zlength l = 9 -> 1 <= len <= 9 ->
  Forall (fun a => 0 <= a < 2^62) (sublist 0 (len - 1) l) ->
  fg_limbs_ok (sublist 0 len l) ->
  Znth 0 l <> 0 \/ mi7_orl (sublist 1 len l) <> Int64.zero ->
  s62_val (sublist 0 len l) <> 0.
Proof.
  intros len l Hl Hlen Hlow Hok Hnz HG.
  apply mi7_fg_zero_inv in HG; try assumption.
  rewrite mi7_sublist_head in HG by lia.
  inversion HG as [|a l' Ha HG']; subst a l'.
  destruct Hnz as [Hnz | Hnz]; [contradiction|].
  apply Hnz. apply mi7_orl_zero.
  eapply Forall_impl; [|exact HG']. cbv beta. intros a ->. reflexivity.
Qed.

(** ** The record of the modulus *)

Lemma mi7_modinfo_split : forall sh (lm : list val) (minv : val) p,
  data_at sh t_modinfo (lm, minv) p =
  (data_at sh t_signed62 lm (field_address t_modinfo [StructField _modulus] p) *
   field_at sh t_modinfo [StructField _modulus_inv62] minv p)%logic.
Proof.
  intros. unfold_data_at (data_at _ _ _ p).
  rewrite (field_at_data_at sh t_modinfo [StructField _modulus]). reflexivity.
Qed.

Lemma mi7_modinfo_fold : forall sh M lm minv p,
  Zlength lm = 9 -> Forall (fun a => - 2^62 < a < 2^62) lm -> signed62_val lm = M ->
  0 <= minv < 2^62 -> (minv * M) mod 2^62 = 1 ->
  signed62_at sh lm (field_address t_modinfo [StructField _modulus] p) *
  field_at sh t_modinfo [StructField _modulus_inv62] (u64 minv) p
  |-- modinfo_at sh M p.
Proof.
  intros. unfold modinfo_at, signed62_at. Exists lm minv.
  rewrite mi7_modinfo_split. entailer!.
Qed.

(** ** The test for a top limb that is only a sign extension *)

Lemma mi7_shr63 : forall a, - 2^63 <= a < 2^63 ->
  Int64.shr (Int64.repr a) (Int64.repr 63) = Int64.repr (if a <? 0 then -1 else 0).
Proof.
  intros a Ha. rewrite Int64.shr_div_two_p, Int64.signed_repr by rep_lia.
  change (two_p (Int64.unsigned (Int64.repr 63))) with (2^63). f_equal.
  destruct (a <? 0) eqn:E; [apply Z.ltb_lt in E | apply Z.ltb_ge in E].
  - symmetry. apply Z.div_unique with (r := a + 2^63); lia.
  - apply Z.div_small; lia.
Qed.

Lemma mi7_xor_sign_zero : forall a, - 2^63 <= a < 2^63 ->
  (Int64.xor (Int64.repr a) (Int64.shr (Int64.repr a) (Int64.repr 63)) = Int64.zero <->
   a = 0 \/ a = -1).
Proof.
  intros a Ha. rewrite mi7_shr63 by assumption. split.
  - intro H. apply Int64.xor_zero_equal in H. apply (f_equal Int64.signed) in H.
    destruct (a <? 0) eqn:E; [apply Z.ltb_lt in E | apply Z.ltb_ge in E];
      rewrite !Int64.signed_repr in H by rep_lia; lia.
  - intros [-> | ->]; apply Int64.xor_idem.
Qed.

(** The condition that the C code computes: 0 exactly if len >= 2 and both top limbs are 0
    or -1. *)
Definition mi7_cond (len fn gn : Z) : int64 :=
  Int64.or
    (Int64.or (Int64.shr (Int64.sub (Int64.repr len) (Int64.repr 2)) (Int64.repr 63))
       (Int64.xor (Int64.repr fn) (Int64.shr (Int64.repr fn) (Int64.repr 63))))
    (Int64.xor (Int64.repr gn) (Int64.shr (Int64.repr gn) (Int64.repr 63))).

Lemma mi7_cond_zero : forall len fn gn, 1 <= len <= 9 ->
  - 2^63 <= fn < 2^63 -> - 2^63 <= gn < 2^63 ->
  (mi7_cond len fn gn = Int64.zero <->
   2 <= len /\ (fn = 0 \/ fn = -1) /\ (gn = 0 \/ gn = -1)).
Proof.
  intros len fn gn Hlen Hfn Hgn. unfold mi7_cond.
  rewrite !mi7_or_zero, !mi7_xor_sign_zero by assumption.
  rewrite sub64_repr, mi7_shr63 by lia.
  destruct (len - 2 <? 0) eqn:E; [apply Z.ltb_lt in E | apply Z.ltb_ge in E].
  - split; [intros [[H _] _] | intros [? _]; lia].
    apply (f_equal Int64.signed) in H. discriminate H.
  - split; [intros [[_ ?] ?] | intros (_ & ? & ?)]; repeat split; try assumption; lia.
Qed.

(** [a | (t << 62)] for a top limb [t] that is 0 or -1. *)
Lemma mi7_or_shl : forall a t, 0 <= a < 2^62 -> t = 0 \/ t = -1 ->
  Int64.or (Int64.repr a) (Int64.shl (Int64.repr t) (Int64.repr 62)) =
  Int64.repr (a + 2^62 * t).
Proof.
  intros a t Ha [-> | ->].
  - change (Int64.shl (Int64.repr 0) (Int64.repr 62)) with Int64.zero.
    rewrite Int64.or_zero. f_equal; lia.
  - replace (Int64.shl (Int64.repr (-1)) (Int64.repr 62)) with (Int64.repr (- 2^62)).
    + rewrite or64_repr, mi7_lor_top by assumption. f_equal; lia.
    + unfold Int64.shl. apply Int64.eqm_samerepr.
      change (Z.shiftl (Int64.unsigned (Int64.repr (-1))) (Int64.unsigned (Int64.repr 62)))
        with (- 2^62 + 2^62 * Int64.modulus).
      exists (- 2^62). ring.
Qed.

(** ** The first and the last state *)

Lemma mi7_fg_limbs_ok_all : forall l, Zlength l = 9 ->
  Forall (fun a => - 2^62 < a < 2^62) l -> fg_limbs_ok (sublist 0 9 l).
Proof.
  intros l Hl H. rewrite sublist_same by lia. unfold fg_limbs_ok.
  eapply Forall_impl; [|exact H]. cbv beta. intros; lia.
Qed.

(** d = 0, e = 1, f = M, g = X. *)
Lemma mi7_init_facts : forall M X lm v,
  3 <= M < 2^521 -> Z.odd M = true -> 0 <= X < M -> Zlength lm = 9 -> Zlength v = 9 ->
  Forall (fun a => - 2^62 < a < 2^62) lm -> Forall (fun a => - 2^62 < a < 2^62) v ->
  signed62_val lm = M -> signed62_val v = X ->
  fg_limbs_ok (sublist 0 9 lm) /\ fg_limbs_ok (sublist 0 9 v) /\
  de_limbs_ok [0; 0; 0; 0; 0; 0; 0; 0; 0] /\ de_limbs_ok [1; 0; 0; 0; 0; 0; 0; 0; 0] /\
  (- 2 * M < s62_val [0; 0; 0; 0; 0; 0; 0; 0; 0] < M) /\
  (- 2 * M < s62_val [1; 0; 0; 0; 0; 0; 0; 0; 0] < M) /\
  - 2^(62 * 9) <= s62_val (sublist 0 9 lm) < 2^(62 * 9) /\
  - 2^(62 * 9) <= s62_val (sublist 0 9 v) < 2^(62 * 9) /\
  mi7_inv M X (-1) (s62_val (sublist 0 9 lm)) (s62_val (sublist 0 9 v))
          (s62_val [0; 0; 0; 0; 0; 0; 0; 0; 0]) (s62_val [1; 0; 0; 0; 0; 0; 0; 0; 0]).
Proof.
  intros M X lm v HM Hodd HX Hlm Hv Hlmr Hvr EvM EvX.
  assert (forall a, 0 <= a < 2^62 -> de_limbs_ok [a; 0; 0; 0; 0; 0; 0; 0; 0]) as Hde.
  { intros a Ha. unfold de_limbs_ok. split; [reflexivity|].
    change (sublist 0 8 [a; 0; 0; 0; 0; 0; 0; 0; 0]) with [a; 0; 0; 0; 0; 0; 0; 0].
    change (Znth 8 [a; 0; 0; 0; 0; 0; 0; 0; 0]) with 0.
    split; [|lia]. repeat (apply Forall_cons; [lia|]). apply Forall_nil. }
  split; [apply mi7_fg_limbs_ok_all; assumption|].
  split; [apply mi7_fg_limbs_ok_all; assumption|].
  split; [apply Hde; lia|]. split; [apply Hde; lia|].
  rewrite !(sublist_same 0 9) by lia.
  rewrite <- (signed62_val_s62_val lm), <- (signed62_val_s62_val v) by assumption.
  rewrite EvM, EvX.
  change (s62_val [0; 0; 0; 0; 0; 0; 0; 0; 0]) with 0.
  change (s62_val [1; 0; 0; 0; 0; 0; 0; 0; 0]) with 1.
  change (62 * 9) with 558.
  split; [lia|]. split; [lia|]. split; [lia|]. split; [lia|].
  apply mi7_inv_init; [lia | assumption | assumption].
Qed.

(** The result: g = 0, and d is normalized with the sign of the top limb of f. *)
Lemma mi7_post : forall M v len eta lf D E lr,
  3 <= M -> 0 <= signed62_val v < M ->
  (signed62_val v <> 0 -> Z.gcd (signed62_val v) M = 1) ->
  Zlength lf = 9 -> 1 <= len <= 9 ->
  Forall (fun a => 0 <= a < 2^62) (sublist 0 (len - 1) lf) ->
  mi7_inv M (signed62_val v) eta (s62_val (sublist 0 len lf)) 0 D E ->
  Zlength lr = 9 -> Forall (fun a => 0 <= a < 2^62) lr ->
  s62_val lr = (if Znth (len - 1) lf <? 0 then - D else D) mod M ->
  modinv64_521_post v lr M.
Proof.
  intros M v len eta lf D E lr HM HX Hcop Hlf Hlen Hlow Hinv Hlr Hlrr Hval.
  unfold modinv64_521_post. rewrite (signed62_val_s62_val lr) by assumption. rewrite Hval.
  pose proof (mi7_inv_final M _ eta _ D E (Znth (len - 1) lf) HM HX Hcop Hinv
                (mi7_fg_sign len lf Hlf Hlen Hlow)) as (H1 & H2 & H3).
  repeat split; try assumption; apply H1.
Qed.

Lemma mi7_signed62_at_data_at_ : forall sh v p,
  signed62_at sh v p |-- data_at_ sh t_signed62 p.
Proof. intros. unfold signed62_at. cancel. Qed.
