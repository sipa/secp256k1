(** The encodings of scalars and of signatures of the signature scheme (Schnorr.v):
    scalar_to_bytes(s) and sig_to_bytes(R, s), and the functions scalar_from_bytes_checked and
    sig_from_bytes that undo them.

    As for points (sp_point.v), each decoding function returns what its array is the encoding
    of, and fails for every array that is not an encoding. A signature is the encoding of its
    point and the encoding of its scalar with one header byte for both: [sig_r66] and
    [sig_s66] are the two encodings that sig_from_bytes takes it apart into. *)
From Stdlib Require Import ZArith List Lia Bool Setoid Morphisms.
Require Import VST.zlist.sublist.
Require Import fv521.Fe fv521.fe_field fv521.Sc fv521.curve fv521.cg_group.
Require Import fv521.conv_b66_lemmas fv521.Schnorr fv521.sp_bytes fv521.sp_point.
Import ListNotations.
Local Open Scope Z_scope.

(** ** scalar_to_bytes(s) *)

(** The top bit of a number of 521 bits. *)
Lemma top_bit_range : forall s, 0 <= s < 2 ^ 521 -> 0 <= s / 2 ^ 520 < 2.
Proof.
  intros s Hs. split; [apply Z.div_pos; lia | apply Z.div_lt_upper_bound; lia].
Qed.

(** scalar_to_bytes(s) with its bit operations as arithmetic: "s >> 520" is
    floor(s / 2^520), and "bytes(66, s)[1:66]" is bytes(65, s mod 2^520). *)
Lemma scalar_to_bytes_eq : forall s,
  scalar_to_bytes s = bytes 1 (16 + 4 * (s / 2 ^ 520)) ++ bytes 65 (s mod 2 ^ 520).
Proof.
  intro s. unfold scalar_to_bytes. rewrite shiftr_pow2_div, bytes66_tail by lia. reflexivity.
Qed.

(** scalar_to_bytes(s) is the header byte and the encoding of the low 520 bits of s. *)
Lemma scalar_to_bytes_cons : forall s, 0 <= s < 2 ^ 521 ->
  scalar_to_bytes s = (16 + 4 * (s / 2 ^ 520)) :: be_bytes 65 (s mod 2 ^ 520).
Proof.
  intros s Hs. rewrite scalar_to_bytes_eq. pose proof (top_bit_range s Hs).
  rewrite bytes1 by lia. reflexivity.
Qed.

Lemma Zlength_scalar_to_bytes : forall s, Zlength (scalar_to_bytes s) = 66.
Proof.
  intro s. rewrite scalar_to_bytes_eq. rewrite Zlength_app, !Zlength_bytes by lia. reflexivity.
Qed.

Lemma scalar_to_bytes_range : forall s, bytes_ok (scalar_to_bytes s).
Proof.
  intro s. rewrite scalar_to_bytes_eq. apply Forall_app. split; apply bytes_range.
Qed.

(** The header byte of scalar_to_bytes(s) is 16 or 20. *)
Lemma scalar_to_bytes_first : forall s, 0 <= s < 2 ^ 521 ->
  Znth 0 (scalar_to_bytes s) = 16 + 4 * (s / 2 ^ 520).
Proof. intros s Hs. rewrite scalar_to_bytes_cons by exact Hs. apply Znth_0_cons. Qed.

(** ** scalar_from_bytes_checked(x) *)

(** The pseudocode of scalar_from_bytes_checked with its bit operations as arithmetic, for
    an array of 66 bytes or more and with the header byte h as the first element:
    "s = int(bytes(1, (h >> 2) & 1) || x[1:66])" is 2^520 ((h - 16) / 4) + int(x[1:66]) for
    the two header bytes that pass the check. *)
Lemma scalar_from_bytes_checked_eq : forall x, 66 <= Zlength x ->
  scalar_from_bytes_checked x =
  if negb (Znth 0 x =? 16) && negb (Znth 0 x =? 20) then None else
  if n521 <=? 2 ^ 520 * ((Znth 0 x - 16) / 4) + int (sublist 1 66 x) then None else
  Some (2 ^ 520 * ((Znth 0 x - 16) / 4) + int (sublist 1 66 x)).
Proof.
  intros x Hl. unfold scalar_from_bytes_checked. cbv zeta. rewrite int_header by lia.
  destruct (Z.eqb_spec (Znth 0 x) 16) as [E16|N16]; cbn [negb andb].
  - rewrite E16. change (Z.land (Z.shiftr 16 2) 1) with 0. change ((16 - 16) / 4) with 0.
    rewrite int_byte_tail65 by lia. reflexivity.
  - destruct (Z.eqb_spec (Znth 0 x) 20) as [E20|N20]; cbn [negb]; [|reflexivity].
    rewrite E20. change (Z.land (Z.shiftr 20 2) 1) with 1. change ((20 - 16) / 4) with 1.
    rewrite int_byte_tail65 by lia. reflexivity.
Qed.

(** What a result of scalar_from_bytes_checked is. *)
Lemma scalar_from_bytes_checked_inv : forall x s,
  Zlength x = 66 -> bytes_ok x -> scalar_from_bytes_checked x = Some s ->
  (Znth 0 x = 16 \/ Znth 0 x = 20) /\
  s = 2 ^ 520 * ((Znth 0 x - 16) / 4) + int (sublist 1 66 x) /\ 0 <= s < n521.
Proof.
  intros x s Hl Hb H. rewrite scalar_from_bytes_checked_eq in H by lia.
  pose proof (int_tail65_range x Hl Hb) as Ht.
  destruct (Z.eqb_spec (Znth 0 x) 16) as [E16|N16]; cbn [negb andb] in H.
  - destruct (Z.leb_spec n521 (2 ^ 520 * ((Znth 0 x - 16) / 4) + int (sublist 1 66 x)))
      as [|Hs]; [discriminate|].
    apply Some_inj in H. subst s. split; [left; exact E16 | split; [reflexivity|]].
    rewrite E16 in *. change ((16 - 16) / 4) with 0 in *. lia.
  - destruct (Z.eqb_spec (Znth 0 x) 20) as [E20|N20]; cbn [negb] in H; [|discriminate].
    destruct (Z.leb_spec n521 (2 ^ 520 * ((Znth 0 x - 16) / 4) + int (sublist 1 66 x)))
      as [|Hs]; [discriminate|].
    apply Some_inj in H. subst s. split; [right; exact E20 | split; [reflexivity|]].
    rewrite E20 in *. change ((20 - 16) / 4) with 1 in *. lia.
Qed.

(** "The function scalar_from_bytes_checked(x) [...] returns the integer s for which
    scalar_to_bytes(s) = x, or fails if no such integer exists": for the encoding of a scalar it
    returns that scalar, what it returns has the encoding x, and if it fails then no scalar has the
    encoding x. *)
Lemma scalar_from_bytes_checked_scalar_to_bytes : forall s, 0 <= s < n521 ->
  scalar_from_bytes_checked (scalar_to_bytes s) = Some s.
Proof.
  intros s Hs. pose proof n521_range as Hn.
  pose proof (top_bit_range s ltac:(lia)) as Ht.
  pose proof (Z.mod_pos_bound s (2 ^ 520) ltac:(lia)) as Hm.
  pose proof (Z.div_mod s (2 ^ 520) ltac:(lia)) as Hd.
  rewrite scalar_from_bytes_checked_eq by (rewrite Zlength_scalar_to_bytes; lia).
  rewrite scalar_to_bytes_cons by lia. rewrite Znth_0_cons, sublist_1_cons.
  rewrite (sublist_same 0 (66 - 1)) by (rewrite ?Zlength_be_bytes; reflexivity).
  change (int (be_bytes 65 (s mod 2 ^ 520))) with (int (bytes 65 (s mod 2 ^ 520))).
  rewrite int_bytes by (try lia; change (8 * 65) with 520; lia).
  replace (16 + 4 * (s / 2 ^ 520) - 16) with (s / 2 ^ 520 * 4) by lia.
  rewrite Z.div_mul by lia.
  replace (2 ^ 520 * (s / 2 ^ 520) + s mod 2 ^ 520) with s by lia.
  rewrite (proj2 (Z.leb_gt n521 s)) by lia.
  assert (Hc : s / 2 ^ 520 = 0 \/ s / 2 ^ 520 = 1) by lia.
  destruct Hc as [-> | ->]; reflexivity.
Qed.

Lemma scalar_from_bytes_checked_some_enc : forall x s,
  Zlength x = 66 -> bytes_ok x -> scalar_from_bytes_checked x = Some s ->
  0 <= s < n521 /\ scalar_to_bytes s = x.
Proof.
  intros x s Hl Hb H. pose proof n521_range as Hn.
  destruct (scalar_from_bytes_checked_inv x s Hl Hb H) as (Hh & Es & Hs). split; [exact Hs|].
  pose proof (int_tail65_range x Hl Hb) as Ht.
  rewrite scalar_to_bytes_cons by lia.
  assert (Hq : (Znth 0 x - 16) / 4 = 0 \/ (Znth 0 x - 16) / 4 = 1)
    by (destruct Hh as [-> | ->]; [left | right]; reflexivity).
  assert (Ediv : s / 2 ^ 520 = (Znth 0 x - 16) / 4)
    by (symmetry; apply Z.div_unique with (int (sublist 1 66 x)); lia).
  assert (Emod : s mod 2 ^ 520 = int (sublist 1 66 x))
    by (symmetry; apply Z.mod_unique with ((Znth 0 x - 16) / 4); lia).
  rewrite Ediv, Emod.
  change (be_bytes 65 (int (sublist 1 66 x))) with (bytes 65 (int (sublist 1 66 x))).
  rewrite bytes_int by (try apply Forall_sublist; try rewrite Zlength_sublist; try assumption; lia).
  transitivity (Znth 0 x :: sublist 1 66 x); [|symmetry; apply bytes66_split; exact Hl].
  f_equal. destruct Hh as [-> | ->]; reflexivity.
Qed.

Lemma scalar_from_bytes_checked_none_enc : forall x s,
  scalar_from_bytes_checked x = None -> 0 <= s < n521 -> scalar_to_bytes s <> x.
Proof.
  intros x s H Hs E. rewrite <- E, scalar_from_bytes_checked_scalar_to_bytes in H by exact Hs.
  discriminate.
Qed.

(** "Every [...] secret key [...] has exactly one valid encoding": different scalars have
    different encodings. *)
Lemma scalar_to_bytes_inj : forall s1 s2, 0 <= s1 < n521 -> 0 <= s2 < n521 ->
  scalar_to_bytes s1 = scalar_to_bytes s2 -> s1 = s2.
Proof.
  intros s1 s2 H1 H2 E. apply Some_inj.
  rewrite <- (scalar_from_bytes_checked_scalar_to_bytes s1 H1).
  rewrite <- (scalar_from_bytes_checked_scalar_to_bytes s2 H2), E. reflexivity.
Qed.

(** ** scalar_from_bytes_nonzero_checked(x) *)

(** "The function scalar_from_bytes_nonzero_checked(x) [...] returns the integer s in the
    range 1..n-1 for which scalar_to_bytes(s) = x, or fails if no such integer exists": for
    the encoding of such an integer it returns the integer, what it returns is in that range
    and has the encoding x, and if it fails then no integer in that range has the encoding
    x. *)
Lemma scalar_from_bytes_nonzero_checked_scalar_to_bytes : forall s, 0 < s < n521 ->
  scalar_from_bytes_nonzero_checked (scalar_to_bytes s) = Some s.
Proof.
  intros s Hs. unfold scalar_from_bytes_nonzero_checked.
  rewrite scalar_from_bytes_checked_scalar_to_bytes by lia.
  rewrite (proj2 (Z.eqb_neq s 0)) by lia. reflexivity.
Qed.

Lemma scalar_from_bytes_nonzero_checked_some_enc : forall x s,
  Zlength x = 66 -> bytes_ok x -> scalar_from_bytes_nonzero_checked x = Some s ->
  0 < s < n521 /\ scalar_to_bytes s = x.
Proof.
  intros x s Hl Hb H. unfold scalar_from_bytes_nonzero_checked in H.
  destruct (scalar_from_bytes_checked x) as [s0|] eqn:E; [|discriminate].
  destruct (Z.eqb_spec s0 0) as [|N]; [discriminate|]. apply Some_inj in H. subst s0.
  destruct (scalar_from_bytes_checked_some_enc x s Hl Hb E) as (Hs & Ex).
  split; [lia | exact Ex].
Qed.

Lemma scalar_from_bytes_nonzero_checked_none_enc : forall x s,
  scalar_from_bytes_nonzero_checked x = None -> 0 < s < n521 -> scalar_to_bytes s <> x.
Proof.
  intros x s H Hs E.
  rewrite <- E, scalar_from_bytes_nonzero_checked_scalar_to_bytes in H by exact Hs.
  discriminate.
Qed.

(** It fails where scalar_from_bytes_checked fails, and for the encoding of 0. *)
Lemma scalar_from_bytes_nonzero_checked_none_iff : forall x,
  scalar_from_bytes_nonzero_checked x = None <->
  scalar_from_bytes_checked x = None \/ scalar_from_bytes_checked x = Some 0.
Proof.
  intro x. unfold scalar_from_bytes_nonzero_checked.
  destruct (scalar_from_bytes_checked x) as [s|]; [|tauto].
  destruct (Z.eqb_spec s 0) as [H0|H0].
  - subst s. tauto.
  - split; [discriminate|]. intros [H | H]; [discriminate|]. apply Some_inj in H. contradiction.
Qed.

(** ** sig_to_bytes(R, s) *)

(** sig_to_bytes(R, s) is the header byte, the encoding of the low 520 bits of x(R), and the
    encoding of the low 520 bits of s. *)
Lemma sig_to_bytes_cons : forall R s, 0 <= s < 2 ^ 521 ->
  sig_to_bytes R s = (24 + 2 * (y_of R mod 2) + x_of R / 2 ^ 520 + 4 * (s / 2 ^ 520))
               :: be_bytes 65 (x_of R mod 2 ^ 520) ++ be_bytes 65 (s mod 2 ^ 520).
Proof.
  intros R s Hs. unfold sig_to_bytes.
  pose proof (point_to_bytes_header_range R) as Hp. pose proof (top_bit_range s Hs) as Ht.
  rewrite !int_header by (rewrite ?Zlength_point_to_bytes, ?Zlength_scalar_to_bytes; lia).
  rewrite point_to_bytes_first, (scalar_to_bytes_first s Hs).
  rewrite point_to_bytes_cons, (scalar_to_bytes_cons s Hs). rewrite !sublist_1_cons.
  rewrite !(sublist_same 0 (66 - 1)) by (rewrite ?Zlength_be_bytes; reflexivity).
  rewrite bytes1 by lia. cbn [app]. f_equal. lia.
Qed.

Lemma Zlength_sig_to_bytes : forall R s, Zlength (sig_to_bytes R s) = 131.
Proof.
  intros R s. unfold sig_to_bytes.
  rewrite !Zlength_app, Zlength_bytes, !Zlength_sublist
    by (rewrite ?Zlength_point_to_bytes, ?Zlength_scalar_to_bytes; lia).
  reflexivity.
Qed.

Lemma sig_to_bytes_range : forall R s, bytes_ok (sig_to_bytes R s).
Proof.
  intros R s. unfold sig_to_bytes. apply Forall_app. split; [apply bytes_range|].
  apply Forall_app.
  split; apply Forall_sublist; [apply point_to_bytes_range | apply scalar_to_bytes_range].
Qed.

(** The header byte of a signature is in the range 24..31. *)
Lemma sig_to_bytes_first_range : forall R s, 0 <= s < 2 ^ 521 ->
  24 <= Znth 0 (sig_to_bytes R s) <= 31.
Proof.
  intros R s Hs. rewrite (sig_to_bytes_cons R s Hs), Znth_0_cons.
  pose proof (point_to_bytes_header_range R). pose proof (top_bit_range s Hs). lia.
Qed.

(** ** sig_from_bytes(x) *)

(** The bits of the header byte of a signature that belong to the point, and those that
    belong to the scalar. *)
Lemma land_11 : forall h, 24 <= h <= 31 -> Z.land h 11 = 8 + (h - 24) mod 4.
Proof.
  intros h Hh.
  assert (H : h = 24 \/ h = 25 \/ h = 26 \/ h = 27 \/ h = 28 \/ h = 29 \/ h = 30 \/ h = 31)
    by lia.
  repeat (destruct H as [H | H]; [subst h; reflexivity|]). subst h. reflexivity.
Qed.

Lemma land_20 : forall h, 24 <= h <= 31 -> Z.land h 20 = 16 + 4 * ((h - 24) / 4).
Proof.
  intros h Hh.
  assert (H : h = 24 \/ h = 25 \/ h = 26 \/ h = 27 \/ h = 28 \/ h = 29 \/ h = 30 \/ h = 31)
    by lia.
  repeat (destruct H as [H | H]; [subst h; reflexivity|]). subst h. reflexivity.
Qed.

(** The two encodings that sig_from_bytes takes a signature apart into: "bytes(1, h & 11) ||
    x[1:66]" and "bytes(1, h & 20) || x[66:131]". *)
Definition sig_r66 (x : list Z) : list Z := Z.land (Znth 0 x) 11 :: sublist 1 66 x.
Definition sig_s66 (x : list Z) : list Z := Z.land (Znth 0 x) 20 :: sublist 66 131 x.

(** The pseudocode of sig_from_bytes with them. *)
Lemma sig_from_bytes_eq : forall x, 0 < Zlength x ->
  sig_from_bytes x =
  if (Znth 0 x <? 24) || (31 <? Znth 0 x) then None else
  match point_from_bytes (sig_r66 x) with
  | None => None
  | Some R => match scalar_from_bytes_checked (sig_s66 x) with
              | None => None
              | Some s => Some (R, s)
              end
  end.
Proof.
  intros x Hl. unfold sig_from_bytes, sig_r66, sig_s66. cbv zeta. rewrite int_header by exact Hl.
  destruct (Z.ltb_spec (Znth 0 x) 24) as [|H24]; [reflexivity|].
  destruct (Z.ltb_spec 31 (Znth 0 x)) as [|H31]; [reflexivity|]. cbn [orb].
  assert (Hh : 24 <= Znth 0 x <= 31) by lia.
  pose proof (land_11 (Znth 0 x) Hh) as E11.
  pose proof (land_20 (Znth 0 x) Hh) as E20.
  pose proof (Z.mod_pos_bound (Znth 0 x - 24) 4 ltac:(lia)) as Hm.
  assert (Hq : 0 <= (Znth 0 x - 24) / 4 < 2)
    by (split; [apply Z.div_pos; lia | apply Z.div_lt_upper_bound; lia]).
  rewrite !bytes1 by lia. reflexivity.
Qed.

(** They are arrays of 66 bytes with the header byte of a point and of a scalar. *)
Lemma sig_r66_ok : forall x, Zlength x = 131 -> bytes_ok x -> 24 <= Znth 0 x <= 31 ->
  Zlength (sig_r66 x) = 66 /\ bytes_ok (sig_r66 x) /\ 8 <= Znth 0 (sig_r66 x) <= 11.
Proof.
  intros x Hl Hb Hh. unfold sig_r66. rewrite Znth_0_cons, (land_11 _ Hh).
  pose proof (Z.mod_pos_bound (Znth 0 x - 24) 4 ltac:(lia)) as Hm.
  split; [rewrite Zlength_cons, Zlength_sublist by lia; reflexivity|].
  split; [|lia]. apply Forall_cons; [lia | apply Forall_sublist; exact Hb].
Qed.

Lemma sig_s66_ok : forall x, Zlength x = 131 -> bytes_ok x -> 24 <= Znth 0 x <= 31 ->
  Zlength (sig_s66 x) = 66 /\ bytes_ok (sig_s66 x) /\
  (Znth 0 (sig_s66 x) = 16 \/ Znth 0 (sig_s66 x) = 20).
Proof.
  intros x Hl Hb Hh. unfold sig_s66. rewrite Znth_0_cons, (land_20 _ Hh).
  assert (Hq : (Znth 0 x - 24) / 4 = 0 \/ (Znth 0 x - 24) / 4 = 1).
  { assert (0 <= (Znth 0 x - 24) / 4 < 2)
      by (split; [apply Z.div_pos; lia | apply Z.div_lt_upper_bound; lia]).
    lia. }
  split; [rewrite Zlength_cons, Zlength_sublist by lia; reflexivity|].
  split; [|lia]. apply Forall_cons; [lia | apply Forall_sublist; exact Hb].
Qed.

(** For the encoding of a signature they are the encodings of its point and of its
    scalar. *)
Lemma sig_r66_sig_to_bytes : forall R s, 0 <= s < 2 ^ 521 ->
  sig_r66 (sig_to_bytes R s) = point_to_bytes R.
Proof.
  intros R s Hs. unfold sig_r66. rewrite (sig_to_bytes_cons R s Hs), Znth_0_cons, sublist_1_cons.
  pose proof (point_to_bytes_header_range R) as Hp. pose proof (top_bit_range s Hs) as Ht.
  rewrite land_11 by lia.
  rewrite sublist0_app1 by (rewrite Zlength_be_bytes; lia).
  rewrite (sublist_same 0 (66 - 1)) by (rewrite ?Zlength_be_bytes; reflexivity).
  rewrite point_to_bytes_cons. f_equal.
  replace (24 + 2 * (y_of R mod 2) + x_of R / 2 ^ 520 + 4 * (s / 2 ^ 520) - 24)
    with (2 * (y_of R mod 2) + x_of R / 2 ^ 520 + s / 2 ^ 520 * 4) by lia.
  rewrite Z.mod_add by lia. rewrite Z.mod_small by lia. lia.
Qed.

Lemma sig_s66_sig_to_bytes : forall R s, 0 <= s < 2 ^ 521 ->
  sig_s66 (sig_to_bytes R s) = scalar_to_bytes s.
Proof.
  intros R s Hs. unfold sig_s66. rewrite (sig_to_bytes_cons R s Hs), Znth_0_cons.
  pose proof (point_to_bytes_header_range R) as Hp. pose proof (top_bit_range s Hs) as Ht.
  rewrite land_20 by lia.
  change ((24 + 2 * (y_of R mod 2) + x_of R / 2 ^ 520 + 4 * (s / 2 ^ 520))
          :: be_bytes 65 (x_of R mod 2 ^ 520) ++ be_bytes 65 (s mod 2 ^ 520))
    with (((24 + 2 * (y_of R mod 2) + x_of R / 2 ^ 520 + 4 * (s / 2 ^ 520))
           :: be_bytes 65 (x_of R mod 2 ^ 520)) ++ be_bytes 65 (s mod 2 ^ 520)).
  rewrite sublist_app2 by (rewrite Zlength_cons, Zlength_be_bytes; lia).
  rewrite Zlength_cons, Zlength_be_bytes.
  rewrite sublist_same by (rewrite ?Zlength_be_bytes; reflexivity).
  rewrite (scalar_to_bytes_cons s Hs). f_equal.
  replace (24 + 2 * (y_of R mod 2) + x_of R / 2 ^ 520 + 4 * (s / 2 ^ 520) - 24)
    with (2 * (y_of R mod 2) + x_of R / 2 ^ 520 + s / 2 ^ 520 * 4) by lia.
  rewrite Z.div_add by lia. rewrite Z.div_small by lia. lia.
Qed.

(** "The function sig_from_bytes(x) [...] returns the pair (R, s) for which sig_to_bytes(R, s) = x,
    or fails if no such pair exists": for the encoding of a signature it returns that signature,
    what it returns has the encoding x, and if it fails then no signature has the encoding x. *)
Lemma sig_from_bytes_sig_to_bytes_ex : forall R s,
  on_curve R -> is_infinite R = false -> 0 <= s < n521 ->
  exists R', sig_from_bytes (sig_to_bytes R s) = Some (R', s) /\ pt_eq R' R.
Proof.
  intros R s HR IR Hs. pose proof n521_range as Hn.
  pose proof (sig_to_bytes_first_range R s ltac:(lia)) as Hh.
  destruct (point_from_bytes_point_to_bytes_ex R HR IR) as (R' & HR' & ER).
  exists R'. split; [|exact ER].
  rewrite sig_from_bytes_eq by (rewrite Zlength_sig_to_bytes; lia).
  rewrite (proj2 (Z.ltb_ge _ _)), (proj2 (Z.ltb_ge _ _)) by lia. cbn [orb].
  rewrite sig_r66_sig_to_bytes, sig_s66_sig_to_bytes by lia.
  rewrite HR', (scalar_from_bytes_checked_scalar_to_bytes s Hs). reflexivity.
Qed.

(** What a result of sig_from_bytes consists of. *)
Lemma sig_from_bytes_inv : forall x R s, 0 < Zlength x -> sig_from_bytes x = Some (R, s) ->
  24 <= Znth 0 x <= 31 /\ point_from_bytes (sig_r66 x) = Some R /\
  scalar_from_bytes_checked (sig_s66 x) = Some s.
Proof.
  intros x R s Hl H. rewrite sig_from_bytes_eq in H by exact Hl.
  destruct (Z.ltb_spec (Znth 0 x) 24) as [|H24]; [discriminate|].
  destruct (Z.ltb_spec 31 (Znth 0 x)) as [|H31]; [discriminate|]. cbn [orb] in H.
  destruct (point_from_bytes (sig_r66 x)) as [R0|]; [|discriminate].
  destruct (scalar_from_bytes_checked (sig_s66 x)) as [s0|]; [|discriminate].
  apply Some_inj in H. injection H as -> ->. split; [lia | split; reflexivity].
Qed.

Lemma sig_from_bytes_some_enc : forall x R s, Zlength x = 131 -> bytes_ok x ->
  sig_from_bytes x = Some (R, s) ->
  on_curve R /\ is_infinite R = false /\ 0 <= s < n521 /\ sig_to_bytes R s = x.
Proof.
  intros x R s Hl Hb H.
  destruct (sig_from_bytes_inv x R s ltac:(lia) H) as (Hh & HR & Hs).
  destruct (sig_r66_ok x Hl Hb Hh) as (Lr & Br & _).
  destruct (sig_s66_ok x Hl Hb Hh) as (Ls & Bs & _).
  destruct (point_from_bytes_some_enc _ R Lr Br HR) as (HRc & IR & ER).
  destruct (scalar_from_bytes_checked_some_enc _ s Ls Bs Hs) as (Hsr & ES).
  split; [exact HRc | split; [exact IR | split; [exact Hsr|]]].
  unfold sig_to_bytes. rewrite ER, ES. unfold sig_r66, sig_s66.
  rewrite !int_header by (rewrite Zlength_cons; pose proof (Zlength_nonneg (sublist 1 66 x));
                          pose proof (Zlength_nonneg (sublist 66 131 x)); lia).
  rewrite !Znth_0_cons, !sublist_1_cons.
  rewrite !(sublist_same 0 (66 - 1)) by (rewrite ?Zlength_sublist; lia).
  rewrite (land_11 _ Hh), (land_20 _ Hh).
  pose proof (Z.div_mod (Znth 0 x - 24) 4 ltac:(lia)) as Hd.
  replace (8 + (Znth 0 x - 24) mod 4 + (16 + 4 * ((Znth 0 x - 24) / 4))) with (Znth 0 x) by lia.
  assert (H0 : 0 <= Znth 0 x < 256) by lia.
  rewrite bytes1 by exact H0.
  rewrite <- (sublist_one 0 1 x) by lia.
  rewrite (sublist_rejoin 1 66 131 x) by lia. rewrite (sublist_rejoin 0 1 131 x) by lia.
  apply sublist_same; lia.
Qed.

Lemma sig_from_bytes_none_enc : forall x R s, sig_from_bytes x = None ->
  on_curve R -> is_infinite R = false -> 0 <= s < n521 -> sig_to_bytes R s <> x.
Proof.
  intros x R s H HR IR Hs E.
  destruct (sig_from_bytes_sig_to_bytes_ex R s HR IR Hs) as (R' & H' & _).
  rewrite E in H'. congruence.
Qed.

(** "Every [...] signature has exactly one valid encoding": different signatures (R, s)
    have different encodings. *)
Lemma sig_to_bytes_inj : forall R1 R2 s1 s2, on_curve R1 -> on_curve R2 ->
  is_infinite R1 = false -> is_infinite R2 = false -> 0 <= s1 < n521 -> 0 <= s2 < n521 ->
  sig_to_bytes R1 s1 = sig_to_bytes R2 s2 -> pt_eq R1 R2 /\ s1 = s2.
Proof.
  intros R1 R2 s1 s2 H1 H2 I1 I2 Hs1 Hs2 E.
  destruct (sig_from_bytes_sig_to_bytes_ex R1 s1 H1 I1 Hs1) as (R1' & D1 & E1).
  destruct (sig_from_bytes_sig_to_bytes_ex R2 s2 H2 I2 Hs2) as (R2' & D2 & E2).
  rewrite E, D2 in D1. apply Some_inj in D1. injection D1 as -> ->.
  split; [rewrite <- E1; exact E2 | reflexivity].
Qed.
