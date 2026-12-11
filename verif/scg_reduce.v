(** Arithmetic of secp521r1_scalar_reduce_512 (src/secp521r1/scalar_9x64_impl.h): three folds
    of the part above 2^521 and one conditional subtraction of n. *)
From Stdlib Require Import ZArith Lia.
Require Import fv521.Sc.
Local Open Scope Z_scope.

(** What secp521r1_scalar_fold computes: (x mod 2^521) + (x / 2^521) c. *)
Definition sc_fold (x : Z) : Z := x mod 2^521 + (x / 2^521) * sc_c.

Lemma sc_fold_eq : forall x, sc_fold x = x - (x / 2^521) * n521.
Proof.
  intro x. unfold sc_fold. rewrite n521_eq.
  assert (HP : 2^521 <> 0) by lia.
  pose proof (Z.div_mod x (2^521) HP) as H.
  set (P := 2^521) in *. set (q := x / P) in *. set (m := x mod P) in *.
  rewrite H. ring.
Qed.

(** A fold keeps the number modulo n. *)
Lemma sc_fold_mod : forall x, sc_fold x mod n521 = x mod n521.
Proof.
  intro x. rewrite sc_fold_eq.
  replace (x - x / 2^521 * n521) with (x + (- (x / 2^521)) * n521) by ring.
  apply Z.mod_add. pose proof n521_pos. lia.
Qed.

(** A number below 2^(521 + k) folds to less than 2^521 + 2^k c. *)
Lemma sc_fold_bound : forall x k, 0 <= k -> 0 <= x < 2^(521 + k) ->
  0 <= sc_fold x < 2^521 + 2^k * sc_c.
Proof.
  intros x k Hk Hx. unfold sc_fold.
  rewrite Z.pow_add_r in Hx by lia.
  assert (HP : 0 < 2^521) by lia.
  assert (HK : 0 < 2^k) by (apply Z.pow_pos_nonneg; lia).
  assert (Hm : 0 <= x mod 2^521 < 2^521) by (apply Z.mod_pos_bound; lia).
  assert (Hq : 0 <= x / 2^521 < 2^k).
  { split; [apply Z.div_pos; lia|]. apply Z.div_lt_upper_bound; lia. }
  pose proof sc_c_range as Hc.
  set (P := 2^521) in *. set (K := 2^k) in *. set (c := sc_c) in *.
  set (q := x / P) in *. set (m := x mod P) in *.
  nia.
Qed.

(** The bounds of the three folds of a number below 2^1042 (the comment in the C code):
    t < 2^781, u < 2^522 and r < 2^521 + 2 c. *)
Lemma reduce_512_fold1 : forall x, 0 <= x < 2^1042 -> 0 <= sc_fold x < 2^781.
Proof.
  intros x Hx. pose proof (sc_fold_bound x 521 ltac:(lia) ltac:(lia)) as H.
  pose proof sc_c_range. set (c := sc_c) in *. lia.
Qed.

Lemma reduce_512_fold2 : forall x, 0 <= x < 2^1042 -> 0 <= sc_fold (sc_fold x) < 2^522.
Proof.
  intros x Hx. pose proof (reduce_512_fold1 x Hx) as Ht.
  pose proof (sc_fold_bound (sc_fold x) 260 ltac:(lia) ltac:(lia)) as H.
  pose proof sc_c_range. set (c := sc_c) in *. lia.
Qed.

Lemma reduce_512_fold3 : forall x, 0 <= x < 2^1042 ->
  0 <= sc_fold (sc_fold (sc_fold x)) < 2^521 + 2 * sc_c.
Proof.
  intros x Hx. pose proof (reduce_512_fold2 x Hx) as Hu.
  pose proof (sc_fold_bound (sc_fold (sc_fold x)) 1 ltac:(lia) ltac:(lia)) as H.
  lia.
Qed.

(** The conditions of the three calls of secp521r1_scalar_fold. *)
Lemma reduce_512_pre1 : forall x, 0 <= x < 2^1042 ->
  x < 2^(521 + 64 * 9) /\ x mod 2^521 + x / 2^521 * sc_c < 2^(64 * 14).
Proof.
  intros x Hx. pose proof (reduce_512_fold1 x Hx) as H. unfold sc_fold in H.
  change (2^(521 + 64 * 9)) with (2^1097). change (2^(64 * 14)) with (2^896).
  set (c := sc_c) in *. split; lia.
Qed.

Lemma reduce_512_pre2 : forall x, 0 <= x < 2^1042 ->
  sc_fold x < 2^(521 + 64 * 5) /\
  sc_fold x mod 2^521 + sc_fold x / 2^521 * sc_c < 2^(64 * 10).
Proof.
  intros x Hx. pose proof (reduce_512_fold1 x Hx) as H1.
  pose proof (reduce_512_fold2 x Hx) as [_ H]. unfold sc_fold at 1 in H.
  change (2^(521 + 64 * 5)) with (2^841). change (2^(64 * 10)) with (2^640).
  set (c := sc_c) in *. split; lia.
Qed.

Lemma reduce_512_pre3 : forall x, 0 <= x < 2^1042 ->
  sc_fold (sc_fold x) < 2^(521 + 64 * 1) /\
  sc_fold (sc_fold x) mod 2^521 + sc_fold (sc_fold x) / 2^521 * sc_c < 2^(64 * 9).
Proof.
  intros x Hx. pose proof (reduce_512_fold2 x Hx) as H1.
  pose proof (reduce_512_fold3 x Hx) as [_ H]. unfold sc_fold at 1 in H.
  pose proof sc_c_range.
  change (2^(521 + 64 * 1)) with (2^585). change (2^(64 * 9)) with (2^576).
  set (c := sc_c) in *. split; lia.
Qed.

(** After the three folds, one conditional subtraction of n gives x mod n: 3 c < 2^521. *)
Lemma reduce_512_result : forall x, 0 <= x < 2^1042 ->
  sc_fold (sc_fold (sc_fold x))
    - (if n521 <=? sc_fold (sc_fold (sc_fold x)) then n521 else 0) = x mod n521.
Proof.
  intros x Hx. pose proof (reduce_512_fold3 x Hx) as H.
  rewrite <- (sc_fold_mod x), <- (sc_fold_mod (sc_fold x)),
    <- (sc_fold_mod (sc_fold (sc_fold x))).
  set (r := sc_fold (sc_fold (sc_fold x))) in *.
  pose proof sc_c_range as Hc. pose proof n521_eq as Hn.
  set (c := sc_c) in *. set (n := n521) in *.
  destruct (Z.leb_spec n r).
  - apply Z.mod_unique_pos with (q := 1); lia.
  - apply Z.mod_unique_pos with (q := 0); lia.
Qed.

Lemma mod_n521_range : forall x, 0 <= x mod n521 < n521.
Proof. intro x. apply Z.mod_pos_bound. exact n521_pos. Qed.

(** The product of two scalars is below 2^1042. *)
Lemma scalar_product_bound : forall a b, 0 <= a < n521 -> 0 <= b < n521 ->
  0 <= a * b < 2^1042.
Proof.
  intros a b Ha Hb. pose proof n521_range as Hn. set (n := n521) in *.
  assert (E : 2^1042 = 2^521 * 2^521) by reflexivity. rewrite E.
  set (P := 2^521) in *. nia.
Qed.
