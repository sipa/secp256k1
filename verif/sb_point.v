(** Points in public key objects and their encodings, for secp521r1_pubkey_load and
    secp521r1_point_serialize (src/modules/secp521r1/main_impl.h). *)
From Stdlib Require Import ZArith List Lia Bool.
Require Import VST.zlist.sublist.
Require Import fv521.Fe fv521.fe_field fv521.curve fv521.cg_group fv521.curve_order2.
Require Import fv521.conv_b66_lemmas fv521.Schnorr fv521.sp_bytes fv521.sp_point.
Require Import fv521.sb_bytes.
Import ListNotations.
Local Open Scope Z_scope.

(** ** secp521r1_pubkey_load *)

(** Coordinates of a point other than infinity are those of a group element that is not
    infinity. *)
Lemma pubkey_coords_ge_pt : forall P x y, pt_eq P (Aff x y) -> ge_pt P x y false.
Proof.
  intros [|px py] x y H; cbn [pt_eq] in H; [contradiction|].
  destruct H as [Hx Hy]. cbn [ge_pt].
  split; [reflexivity | split; symmetry; assumption].
Qed.

(** The Y coordinate of a point of the curve is not 0 modulo p: the coordinates that a public
    key object holds are never both 0. *)
Lemma on_curve_y_nonzero : forall P x y, pt_eq P (Aff x y) -> on_curve P ->
  (y mod p521 =? 0) = false.
Proof.
  intros P x y HP HC. rewrite HP in HC.
  pose proof (on_curve_odd _ HC) as Hy. cbn [pt_odd] in Hy.
  apply Z.eqb_neq. intro E. apply Hy. unfold feq. rewrite E. reflexivity.
Qed.

(** ** secp521r1_point_serialize *)

(** The 66 bytes [bs] of x mod p have a first byte that is 0 or 1, the top bit of x mod p,
    and point_to_bytes(P) for P = (x, y) is [bs] with 8 and twice the parity of y mod p added to
    the first byte. *)
Lemma point_serialize_bytes : forall bs x y (odd : bool),
  Zlength bs = 66 -> bytes_ok bs -> int bs = x mod p521 -> odd = Z.odd (y mod p521) ->
  0 <= Znth 0 bs < 2 /\
  upd_Znth 0 bs (8 + 2 * (if odd then 1 else 0) + Znth 0 bs) = point_to_bytes (Aff x y).
Proof.
  intros bs x y odd Hl Hb E ->.
  pose proof (Z.mod_pos_bound x p521 p521_pos) as Hx.
  assert (Hp : p521 < 2 * 2 ^ 520) by reflexivity.
  destruct (int66_parts bs Hl Hb) as (E1 & H0 & H1). rewrite E in E1.
  assert (Hlt : 0 <= Znth 0 bs < 2) by nia.
  split; [exact Hlt|].
  assert (Hq : (x mod p521) / 2 ^ 520 = Znth 0 bs)
    by (symmetry; apply Z.div_unique with (int (sublist 1 66 bs)); lia).
  assert (Hr : (x mod p521) mod 2 ^ 520 = int (sublist 1 66 bs))
    by (symmetry; apply Z.mod_unique with (Znth 0 bs); lia).
  rewrite upd0_cons by exact Hl. rewrite point_to_bytes_cons. cbn [x_of y_of].
  rewrite (Zmod_odd (y mod p521)), Hq, Hr, (bytes65_tail bs Hl Hb). reflexivity.
Qed.
