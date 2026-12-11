(** Group elements in memory. *)
Require Import fv521.base fv521.spec_fe fv521.fe_lemmas.
Require Export fv521.fe_field fv521.curve.

(** The members x, y and z of a group element [p] are at [offset_val 0 p], [offset_val 72 p]
    and [offset_val 144 p]. *)

(** The limits of the magnitudes are those of group.h (SECP521R1_GE_X_MAGNITUDE_MAX, ...). The
    last four bytes of both structs are padding. *)
Definition ge_rep (sh : share) (x y : Z) (inf : bool) (p : val) : mpred :=
  (fe_rep sh 4 false x (offset_val 0 p) * fe_rep sh 3 false y (offset_val 72 p) *
   field_at sh t_ge [StructField _infinity] (bool_int inf) p * spacer sh 148 152 p)%logic.

Definition gej_rep (sh : share) (x y z : Z) (inf : bool) (p : val) : mpred :=
  (fe_rep sh 4 false x (offset_val 0 p) * fe_rep sh 4 false y (offset_val 72 p) *
   fe_rep sh 1 false z (offset_val 144 p) *
   field_at sh t_gej [StructField _infinity] (bool_int inf) p * spacer sh 220 224 p)%logic.

(** The same with the magnitudes [mx], [my], [mz] of the coordinates, which are normalized if
    [nx], [ny], [nz] are true (the members magnitude and normalized of secp521r1_fe in a build
    with VERIFY). The specifications state group elements in affine coordinates with
    [ge_rep_m]. [ge_rep] and [gej_rep] are the cases of the limits of group.h. *)
Definition ge_rep_m (sh : share) (mx : Z) (nx : bool) (my : Z) (ny : bool) (x y : Z)
    (inf : bool) (p : val) : mpred :=
  (fe_rep sh mx nx x (offset_val 0 p) * fe_rep sh my ny y (offset_val 72 p) *
   field_at sh t_ge [StructField _infinity] (bool_int inf) p * spacer sh 148 152 p)%logic.

Definition gej_rep_m (sh : share) (mx : Z) (nx : bool) (my : Z) (ny : bool) (mz : Z) (nz : bool)
    (x y z : Z) (inf : bool) (p : val) : mpred :=
  (fe_rep sh mx nx x (offset_val 0 p) * fe_rep sh my ny y (offset_val 72 p) *
   fe_rep sh mz nz z (offset_val 144 p) *
   field_at sh t_gej [StructField _infinity] (bool_int inf) p * spacer sh 220 224 p)%logic.

Lemma ge_rep_eq_m : forall sh x y inf p,
  ge_rep sh x y inf p = ge_rep_m sh 4 false 3 false x y inf p.
Proof. reflexivity. Qed.

Lemma gej_rep_eq_m : forall sh x y z inf p,
  gej_rep sh x y z inf p = gej_rep_m sh 4 false 4 false 1 false x y z inf p.
Proof. reflexivity. Qed.

Lemma fe_rep_forget : forall sh m n x p, fe_rep sh m n x p |-- data_at_ sh t_fe p.
Proof. intros. unfold fe_rep, fe_at. Intros l. cancel. Qed.

(** A field element that is normalized can be taken as one that need not be. *)
Lemma fe_rep_norm_weaken : forall sh m (n n' : bool) x p,
  (n' = true -> n = true) -> fe_rep sh m n x p |-- fe_rep sh m n' x p.
Proof.
  intros sh m n n' x p H. destruct n'.
  - rewrite (H eq_refl). apply derives_refl.
  - apply fe_rep_not_normalized.
Qed.

(** ** Splitting the structs into their members *)

Lemma gej_addr_x : forall p, field_compatible t_gej [] p ->
  field_address t_gej [StructField _x] p = offset_val 0 p.
Proof. intros. rewrite field_address_offset by auto with field_compatible. reflexivity. Qed.

Lemma gej_addr_y : forall p, field_compatible t_gej [] p ->
  field_address t_gej [StructField _y] p = offset_val 72 p.
Proof. intros. rewrite field_address_offset by auto with field_compatible. reflexivity. Qed.

Lemma gej_addr_z : forall p, field_compatible t_gej [] p ->
  field_address t_gej [StructField _z] p = offset_val 144 p.
Proof. intros. rewrite field_address_offset by auto with field_compatible. reflexivity. Qed.

Lemma ge_addr_x : forall p, field_compatible t_ge [] p ->
  field_address t_ge [StructField _x] p = offset_val 0 p.
Proof. intros. rewrite field_address_offset by auto with field_compatible. reflexivity. Qed.

Lemma ge_addr_y : forall p, field_compatible t_ge [] p ->
  field_address t_ge [StructField _y] p = offset_val 72 p.
Proof. intros. rewrite field_address_offset by auto with field_compatible. reflexivity. Qed.

Lemma gej_data_split : forall sh (xl yl zl : list val) (i : val) p,
  field_compatible t_gej [] p ->
  data_at sh t_gej (xl, (yl, (zl, i))) p =
  (data_at sh t_fe xl (offset_val 0 p) * data_at sh t_fe yl (offset_val 72 p) *
   data_at sh t_fe zl (offset_val 144 p) *
   field_at sh t_gej [StructField _infinity] i p * spacer sh 220 224 p)%logic.
Proof.
  intros.
  unfold_data_at (data_at sh t_gej _ p).
  rewrite (field_at_data_at sh t_gej [StructField _x]).
  rewrite (field_at_data_at sh t_gej [StructField _y]).
  rewrite (field_at_data_at sh t_gej [StructField _z]).
  rewrite gej_addr_x, gej_addr_y, gej_addr_z by assumption.
  simpl. rewrite <- !sepcon_assoc. reflexivity.
Qed.

Lemma ge_data_split : forall sh (xl yl : list val) (i : val) p,
  field_compatible t_ge [] p ->
  data_at sh t_ge (xl, (yl, i)) p =
  (data_at sh t_fe xl (offset_val 0 p) * data_at sh t_fe yl (offset_val 72 p) *
   field_at sh t_ge [StructField _infinity] i p * spacer sh 148 152 p)%logic.
Proof.
  intros.
  unfold_data_at (data_at sh t_ge _ p).
  rewrite (field_at_data_at sh t_ge [StructField _x]).
  rewrite (field_at_data_at sh t_ge [StructField _y]).
  rewrite ge_addr_x, ge_addr_y by assumption.
  simpl. rewrite <- !sepcon_assoc. reflexivity.
Qed.

(** An uninitialized group element, as its members. *)
Definition gej_uninit (sh : share) (p : val) : mpred :=
  (data_at_ sh t_fe (offset_val 0 p) * data_at_ sh t_fe (offset_val 72 p) *
   data_at_ sh t_fe (offset_val 144 p) *
   field_at_ sh t_gej [StructField _infinity] p * spacer sh 220 224 p)%logic.

Definition ge_uninit (sh : share) (p : val) : mpred :=
  (data_at_ sh t_fe (offset_val 0 p) * data_at_ sh t_fe (offset_val 72 p) *
   field_at_ sh t_ge [StructField _infinity] p * spacer sh 148 152 p)%logic.

Lemma gej_uninit_eq : forall sh p, data_at_ sh t_gej p = gej_uninit sh p.
Proof.
  intros.
  change (data_at_ sh t_gej p) with
    (data_at sh t_gej (default_val t_fe, (default_val t_fe, (default_val t_fe, Vundef))) p).
  apply pred_ext.
  - assert_PROP (field_compatible t_gej [] p) by entailer!.
    rewrite gej_data_split by assumption. apply derives_refl.
  - unfold gej_uninit.
    assert_PROP (field_compatible t_gej [StructField _infinity] p) by entailer!.
    assert (field_compatible t_gej [] p) by (apply (field_compatible_cons t_gej (StructField _infinity) [] p); assumption).
    rewrite gej_data_split by assumption. apply derives_refl.
Qed.

Lemma ge_uninit_eq : forall sh p, data_at_ sh t_ge p = ge_uninit sh p.
Proof.
  intros.
  change (data_at_ sh t_ge p) with
    (data_at sh t_ge (default_val t_fe, (default_val t_fe, Vundef)) p).
  apply pred_ext.
  - assert_PROP (field_compatible t_ge [] p) by entailer!.
    rewrite ge_data_split by assumption. apply derives_refl.
  - unfold ge_uninit.
    assert_PROP (field_compatible t_ge [StructField _infinity] p) by entailer!.
    assert (field_compatible t_ge [] p) by (apply (field_compatible_cons t_ge (StructField _infinity) [] p); assumption).
    rewrite ge_data_split by assumption. apply derives_refl.
Qed.

(** The members of a group element, with any contents, make up a group element. *)
Lemma gej_rep_intro : forall sh mx nx x my ny y mz nz z (i : val) inf p,
  mx <= 4 -> my <= 4 -> mz <= 1 -> i = bool_int inf ->
  (fe_rep sh mx nx x (offset_val 0 p) * fe_rep sh my ny y (offset_val 72 p) *
   fe_rep sh mz nz z (offset_val 144 p) *
   field_at sh t_gej [StructField _infinity] i p * spacer sh 220 224 p)%logic
  |-- gej_rep sh x y z inf p.
Proof.
  intros. subst i. unfold gej_rep.
  sep_apply (fe_rep_weaken sh mx 4 nx x (offset_val 0 p)); [lia|].
  sep_apply (fe_rep_weaken sh my 4 ny y (offset_val 72 p)); [lia|].
  sep_apply (fe_rep_weaken sh mz 1 nz z (offset_val 144 p)); [lia|].
  sep_apply (fe_rep_not_normalized sh 4 nx x (offset_val 0 p)).
  sep_apply (fe_rep_not_normalized sh 4 ny y (offset_val 72 p)).
  sep_apply (fe_rep_not_normalized sh 1 nz z (offset_val 144 p)).
  cancel.
Qed.

Lemma ge_rep_intro : forall sh mx nx x my ny y (i : val) inf p,
  mx <= 4 -> my <= 3 -> i = bool_int inf ->
  (fe_rep sh mx nx x (offset_val 0 p) * fe_rep sh my ny y (offset_val 72 p) *
   field_at sh t_ge [StructField _infinity] i p * spacer sh 148 152 p)%logic
  |-- ge_rep sh x y inf p.
Proof.
  intros. subst i. unfold ge_rep.
  sep_apply (fe_rep_weaken sh mx 4 nx x (offset_val 0 p)); [lia|].
  sep_apply (fe_rep_weaken sh my 3 ny y (offset_val 72 p)); [lia|].
  sep_apply (fe_rep_not_normalized sh 4 nx x (offset_val 0 p)).
  sep_apply (fe_rep_not_normalized sh 3 ny y (offset_val 72 p)).
  cancel.
Qed.

Lemma gej_rep_forget : forall sh x y z inf p, gej_rep sh x y z inf p |-- data_at_ sh t_gej p.
Proof.
  intros. rewrite gej_uninit_eq. unfold gej_rep, gej_uninit.
  sep_apply (fe_rep_forget sh 4 false x (offset_val 0 p)).
  sep_apply (fe_rep_forget sh 4 false y (offset_val 72 p)).
  sep_apply (fe_rep_forget sh 1 false z (offset_val 144 p)).
  cancel.
Qed.

Lemma ge_rep_forget : forall sh x y inf p, ge_rep sh x y inf p |-- data_at_ sh t_ge p.
Proof.
  intros. rewrite ge_uninit_eq. unfold ge_rep, ge_uninit.
  sep_apply (fe_rep_forget sh 4 false x (offset_val 0 p)).
  sep_apply (fe_rep_forget sh 3 false y (offset_val 72 p)).
  cancel.
Qed.

Lemma gej_rep_local_facts : forall sh X Y Zc inf p, gej_rep sh X Y Zc inf p |-- !! isptr p.
Proof. intros. unfold gej_rep. entailer!. Qed.
#[export] Hint Resolve gej_rep_local_facts : saturate_local.

Lemma ge_rep_local_facts : forall sh x y inf p, ge_rep sh x y inf p |-- !! isptr p.
Proof. intros. unfold ge_rep. entailer!. Qed.
#[export] Hint Resolve ge_rep_local_facts : saturate_local.

(** ** Group elements with given magnitudes *)

(** The members of a group element make up a group element with their magnitudes. *)
Lemma ge_rep_m_intro : forall sh mx nx x my ny y (i : val) inf p,
  i = bool_int inf ->
  (fe_rep sh mx nx x (offset_val 0 p) * fe_rep sh my ny y (offset_val 72 p) *
   field_at sh t_ge [StructField _infinity] i p * spacer sh 148 152 p)%logic
  |-- ge_rep_m sh mx nx my ny x y inf p.
Proof. intros. subst i. apply derives_refl. Qed.

Lemma gej_rep_m_intro : forall sh mx nx x my ny y mz nz z (i : val) inf p,
  i = bool_int inf ->
  (fe_rep sh mx nx x (offset_val 0 p) * fe_rep sh my ny y (offset_val 72 p) *
   fe_rep sh mz nz z (offset_val 144 p) *
   field_at sh t_gej [StructField _infinity] i p * spacer sh 220 224 p)%logic
  |-- gej_rep_m sh mx nx my ny mz nz x y z inf p.
Proof. intros. subst i. apply derives_refl. Qed.

(** A group element also has every larger magnitude, and a normalized coordinate can be taken
    as one that need not be. *)
Lemma ge_rep_m_mono : forall sh mx nx my ny mx' nx' my' ny' x y inf p,
  mx <= mx' <= 32 -> my <= my' <= 32 -> (nx' = true -> nx = true) -> (ny' = true -> ny = true) ->
  ge_rep_m sh mx nx my ny x y inf p |-- ge_rep_m sh mx' nx' my' ny' x y inf p.
Proof.
  intros. unfold ge_rep_m.
  sep_apply (fe_rep_weaken sh mx mx' nx x (offset_val 0 p)).
  sep_apply (fe_rep_weaken sh my my' ny y (offset_val 72 p)).
  sep_apply (fe_rep_norm_weaken sh mx' nx nx' x (offset_val 0 p)).
  sep_apply (fe_rep_norm_weaken sh my' ny ny' y (offset_val 72 p)).
  cancel.
Qed.

(** Within the limits of group.h it is a group element in the sense of [ge_rep]. *)
Lemma ge_rep_m_weaken : forall sh mx nx my ny x y inf p,
  mx <= 4 -> my <= 3 -> ge_rep_m sh mx nx my ny x y inf p |-- ge_rep sh x y inf p.
Proof. intros. unfold ge_rep_m. apply ge_rep_intro; auto. Qed.

(** A coordinate y that is normalized with the magnitude 1 ([k]) or not normalized with the
    magnitude 2, as secp521r1_ge_set_xo_var leaves it, has the magnitude 2 in both cases. *)
Lemma ge_rep_m_y12 : forall sh mx nx (k : bool) x y inf p,
  ge_rep_m sh mx nx (if k then 1 else 2) k x y inf p |-- ge_rep_m sh mx nx 2 false x y inf p.
Proof.
  intros. unfold ge_rep_m.
  sep_apply (fe_rep_weaken sh (if k then 1 else 2) 2 k y (offset_val 72 p)); [destruct k; lia|].
  sep_apply (fe_rep_not_normalized sh 2 k y (offset_val 72 p)).
  cancel.
Qed.

Lemma gej_rep_m_weaken : forall sh mx nx my ny mz nz x y z inf p,
  mx <= 4 -> my <= 4 -> mz <= 1 ->
  gej_rep_m sh mx nx my ny mz nz x y z inf p |-- gej_rep sh x y z inf p.
Proof. intros. unfold gej_rep_m. apply gej_rep_intro; auto. Qed.

(** The values only matter modulo p. *)
Lemma ge_rep_m_feq : forall sh mx nx my ny x y x' y' inf p, feq x x' -> feq y y' ->
  ge_rep_m sh mx nx my ny x y inf p |-- ge_rep_m sh mx nx my ny x' y' inf p.
Proof.
  intros. unfold ge_rep_m.
  sep_apply (fe_rep_feq sh mx nx x x' (offset_val 0 p)).
  sep_apply (fe_rep_feq sh my ny y y' (offset_val 72 p)).
  cancel.
Qed.

Lemma ge_rep_m_forget : forall sh mx nx my ny x y inf p,
  ge_rep_m sh mx nx my ny x y inf p |-- data_at_ sh t_ge p.
Proof.
  intros. rewrite ge_uninit_eq. unfold ge_rep_m, ge_uninit.
  sep_apply (fe_rep_forget sh mx nx x (offset_val 0 p)).
  sep_apply (fe_rep_forget sh my ny y (offset_val 72 p)).
  cancel.
Qed.

Lemma gej_rep_m_forget : forall sh mx nx my ny mz nz x y z inf p,
  gej_rep_m sh mx nx my ny mz nz x y z inf p |-- data_at_ sh t_gej p.
Proof.
  intros. rewrite gej_uninit_eq. unfold gej_rep_m, gej_uninit.
  sep_apply (fe_rep_forget sh mx nx x (offset_val 0 p)).
  sep_apply (fe_rep_forget sh my ny y (offset_val 72 p)).
  sep_apply (fe_rep_forget sh mz nz z (offset_val 144 p)).
  cancel.
Qed.

Lemma ge_rep_m_local_facts : forall sh mx nx my ny x y inf p,
  ge_rep_m sh mx nx my ny x y inf p |-- !! (isptr p /\ 0 <= mx <= 32 /\ 0 <= my <= 32).
Proof. intros. unfold ge_rep_m. entailer!. Qed.
#[export] Hint Resolve ge_rep_m_local_facts : saturate_local.

Lemma gej_rep_m_local_facts : forall sh mx nx my ny mz nz x y z inf p,
  gej_rep_m sh mx nx my ny mz nz x y z inf p
  |-- !! (isptr p /\ 0 <= mx <= 32 /\ 0 <= my <= 32 /\ 0 <= mz <= 32).
Proof. intros. unfold gej_rep_m. entailer!. Qed.
#[export] Hint Resolve gej_rep_m_local_facts : saturate_local.

(** ** Stored group elements, and the constants *)

Definition ge_storage_rep (sh : share) (x y : Z) (p : val) : mpred :=
  (fe_storage_rep sh x (offset_val 0 p) * fe_storage_rep sh y (offset_val 72 p))%logic.

Definition ge_storage_uninit (sh : share) (p : val) : mpred :=
  (data_at_ sh t_fe_storage (offset_val 0 p) * data_at_ sh t_fe_storage (offset_val 72 p))%logic.

(** The constants 1 (secp521r1_fe_one) and b (secp521r1_fe_const_b) of the C code: their
    limbs, and the two as field elements. The functions only read them. *)
Definition fe_one_limbs : list Z := [1; 0; 0; 0; 0; 0; 0; 0; 0].
Definition fe_const_b_limbs : list Z :=
  [235629552700768000; 69772874559077499; 3329025324905303; 92238005991659851;
   112292065468356921; 174731625923158628; 23660296994760121; 173527443700089562;
   22963569744252444].
Definition fe_one_at (gv : globals) : mpred := fe_at Ers fe_one_limbs (gv _secp521r1_fe_one).
Definition fe_const_b_at (gv : globals) : mpred :=
  fe_at Ers fe_const_b_limbs (gv _secp521r1_fe_const_b).
Definition fe_one_rep (gv : globals) : mpred := fe_rep Ers 1 true 1 (gv _secp521r1_fe_one).
Definition fe_const_b_rep (gv : globals) : mpred :=
  fe_rep Ers 1 true b521 (gv _secp521r1_fe_const_b).

Lemma fe_one_at_rep : forall gv, fe_one_at gv |-- fe_one_rep gv.
Proof.
  intros. unfold fe_one_at, fe_one_rep. apply fe_rep_intro.
  - split; [lia|]. unfold fe_one_limbs, limb_bound, limb8_bound.
    do 9 eexists. split; [reflexivity|]. lia.
  - intros _. unfold fe_one_limbs. do 9 eexists. split; [reflexivity|].
    repeat (split; [lia|]). reflexivity.
  - reflexivity.
Qed.

Lemma fe_const_b_at_rep : forall gv, fe_const_b_at gv |-- fe_const_b_rep gv.
Proof.
  intros. unfold fe_const_b_at, fe_const_b_rep. apply fe_rep_intro.
  - split; [lia|]. unfold fe_const_b_limbs, limb_bound, limb8_bound.
    do 9 eexists. split; [reflexivity|]. lia.
  - intros _. unfold fe_const_b_limbs. do 9 eexists. split; [reflexivity|].
    repeat (split; [lia|]). reflexivity.
  - reflexivity.
Qed.

(** ** Specifications

    A function secp521r1_ge_X or secp521r1_gej_X calls the function secp521r1_ge_impl_X or
    secp521r1_gej_impl_X that does the work, and the functions secp521r1_ge_verify and
    secp521r1_gej_verify, which do nothing in a build without VERIFY. Both have the same
    specification.

    A function that can write its result to its first argument has the parameter [alias].

    A group element in affine coordinates is a [ge_rep_m], with the magnitudes of its
    coordinates and whether they are normalized. For an argument these are parameters within
    the limits of group.h ([mx <= 4], [my <= 3]; a caller that holds a [ge_rep] passes
    [4 false 3 false]), and a function that only reads the argument gives it back with the
    same ones. For a group element that a function writes, the postcondition gives them as
    the code guarantees them.

    The shared specifications are notations and not definitions, so that the tactics for calls
    see their structure. *)

Definition ge_verify_spec :=
 DECLARE _secp521r1_ge_verify
 WITH a : val
 PRE [ tptr t_ge ] PROP (isptr a) PARAMS (a) SEP ()
 POST [ tvoid ] PROP () RETURN () SEP ().

Definition gej_verify_spec :=
 DECLARE _secp521r1_gej_verify
 WITH a : val
 PRE [ tptr t_gej ] PROP (isptr a) PARAMS (a) SEP ()
 POST [ tvoid ] PROP () RETURN () SEP ().

Definition gej_set_infinity_spec :=
 DECLARE _secp521r1_gej_set_infinity
 WITH r : val, sh : share
 PRE [ tptr t_gej ] PROP (writable_share sh) PARAMS (r) SEP (data_at_ sh t_gej r)
 POST [ tvoid ] PROP () RETURN () SEP (gej_rep sh 0 0 0 true r).

Definition ge_set_infinity_spec :=
 DECLARE _secp521r1_ge_set_infinity
 WITH r : val, sh : share
 PRE [ tptr t_ge ] PROP (writable_share sh) PARAMS (r) SEP (data_at_ sh t_ge r)
 POST [ tvoid ] PROP () RETURN () SEP (ge_rep_m sh 0 true 0 true 0 0 true r).

(** The copy has the magnitudes of the original. *)
Definition ge_copy_spec :=
 DECLARE _secp521r1_ge_copy
 WITH r : val, a : val, shr : share, sha : share, mx : Z, nx : bool, my : Z, ny : bool,
      x : Z, y : Z, inf : bool, alias : bool
 PRE [ tptr t_ge, tptr t_ge ]
   PROP (writable_share shr; readable_share sha; alias = true -> a = r)
   PARAMS (r; a)
   SEP (if alias then emp else data_at_ shr t_ge r;
        ge_rep_m (if alias then shr else sha) mx nx my ny x y inf a)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (ge_rep_m shr mx nx my ny x y inf r;
        if alias then emp else ge_rep_m sha mx nx my ny x y inf a).

Definition gej_copy_spec :=
 DECLARE _secp521r1_gej_copy
 WITH r : val, a : val, shr : share, sha : share, X : Z, Y : Z, Zc : Z, inf : bool, alias : bool
 PRE [ tptr t_gej, tptr t_gej ]
   PROP (writable_share shr; readable_share sha; alias = true -> a = r)
   PARAMS (r; a)
   SEP (if alias then emp else data_at_ shr t_gej r;
        gej_rep (if alias then shr else sha) X Y Zc inf a)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (gej_rep shr X Y Zc inf r; if alias then emp else gej_rep sha X Y Zc inf a).

(** The coordinates are copies of the arguments, with their magnitudes. *)
Abbreviation ge_set_xy_funspec :=
 (WITH r : val, x : val, y : val, shr : share, shx : share, shy : share,
      mx : Z, nx : bool, vx : Z, my : Z, ny : bool, vy : Z
 PRE [ tptr t_ge, tptr t_fe, tptr t_fe ]
   PROP (writable_share shr; readable_share shx; readable_share shy; mx <= 4; my <= 3)
   PARAMS (r; x; y)
   SEP (data_at_ shr t_ge r; fe_rep shx mx nx vx x; fe_rep shy my ny vy y)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (ge_rep_m shr mx nx my ny vx vy false r; fe_rep shx mx nx vx x; fe_rep shy my ny vy y)).
Definition ge_set_xy_impl_spec := (_secp521r1_ge_impl_set_xy, ge_set_xy_funspec).
Definition ge_set_xy_spec := (_secp521r1_ge_set_xy, ge_set_xy_funspec).

Abbreviation ge_is_infinity_funspec :=
 (WITH a : val, sh : share, mx : Z, nx : bool, my : Z, ny : bool, x : Z, y : Z, inf : bool
 PRE [ tptr t_ge ]
   PROP (readable_share sh; mx <= 4; my <= 3) PARAMS (a)
   SEP (ge_rep_m sh mx nx my ny x y inf a)
 POST [ tint ] PROP () RETURN (bool_int inf) SEP (ge_rep_m sh mx nx my ny x y inf a)).
Definition ge_is_infinity_impl_spec := (_secp521r1_ge_impl_is_infinity, ge_is_infinity_funspec).
Definition ge_is_infinity_spec := (_secp521r1_ge_is_infinity, ge_is_infinity_funspec).

Abbreviation gej_is_infinity_funspec :=
 (WITH a : val, sh : share, X : Z, Y : Z, Zc : Z, inf : bool
 PRE [ tptr t_gej ] PROP (readable_share sh) PARAMS (a) SEP (gej_rep sh X Y Zc inf a)
 POST [ tint ] PROP () RETURN (bool_int inf) SEP (gej_rep sh X Y Zc inf a)).
Definition gej_is_infinity_impl_spec := (_secp521r1_gej_impl_is_infinity, gej_is_infinity_funspec).
Definition gej_is_infinity_spec := (_secp521r1_gej_is_infinity, gej_is_infinity_funspec).

(** The opposite point: (x, -y). [a] is within the limits of group.h. x is a copy, and y is
    the opposite of a field element of magnitude 1, so it has the magnitude 2. *)
Abbreviation ge_neg_funspec :=
 (WITH r : val, a : val, shr : share, sha : share, mx : Z, nx : bool, my : Z, ny : bool,
      x : Z, y : Z, inf : bool, alias : bool
 PRE [ tptr t_ge, tptr t_ge ]
   PROP (writable_share shr; readable_share sha; mx <= 4; my <= 3; alias = true -> a = r)
   PARAMS (r; a)
   SEP (if alias then emp else data_at_ shr t_ge r;
        ge_rep_m (if alias then shr else sha) mx nx my ny x y inf a)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (ge_rep_m shr mx nx 2 false x (- y) inf r;
        if alias then emp else ge_rep_m sha mx nx my ny x y inf a)).
Definition ge_neg_impl_spec := (_secp521r1_ge_impl_neg, ge_neg_funspec).
Definition ge_neg_spec := (_secp521r1_ge_neg, ge_neg_funspec).

Abbreviation gej_neg_funspec :=
 (WITH r : val, a : val, shr : share, sha : share, X : Z, Y : Z, Zc : Z, inf : bool, alias : bool
 PRE [ tptr t_gej, tptr t_gej ]
   PROP (writable_share shr; readable_share sha; alias = true -> a = r)
   PARAMS (r; a)
   SEP (if alias then emp else data_at_ shr t_gej r;
        gej_rep (if alias then shr else sha) X Y Zc inf a)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (gej_rep shr X (- Y) Zc inf r; if alias then emp else gej_rep sha X Y Zc inf a)).
Definition gej_neg_impl_spec := (_secp521r1_gej_impl_neg, gej_neg_funspec).
Definition gej_neg_spec := (_secp521r1_gej_neg, gej_neg_funspec).

(** Affine to Jacobian: z = 1. [a] is within the limits of group.h. x and y are copies, with
    their magnitudes, and z is normalized. *)
Abbreviation gej_set_ge_funspec :=
 (WITH r : val, a : val, shr : share, sha : share, mx : Z, nx : bool, my : Z, ny : bool,
      x : Z, y : Z, inf : bool
 PRE [ tptr t_gej, tptr t_ge ]
   PROP (writable_share shr; readable_share sha; mx <= 4; my <= 3)
   PARAMS (r; a)
   SEP (data_at_ shr t_gej r; ge_rep_m sha mx nx my ny x y inf a)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (gej_rep_m shr mx nx my ny 1 true x y 1 inf r; ge_rep_m sha mx nx my ny x y inf a)).
Definition gej_set_ge_impl_spec := (_secp521r1_gej_impl_set_ge, gej_set_ge_funspec).
Definition gej_set_ge_spec := (_secp521r1_gej_set_ge, gej_set_ge_funspec).

(** Jacobian to affine, given a field element [zi]: (X zi^2, Y zi^3). With zi = 1/Z this is
    the same point.

    secp521r1_ge_impl_set_all_gej_var calls it with [zi] the member x of [r]: [alias]. The
    other members of [r] are then uninitialized.

    The coordinates of the result are products: magnitude 1, not normalized. *)
Abbreviation ge_set_gej_zinv_funspec :=
 (WITH r : val, a : val, zi : val, shr : share, sha : share, shz : share,
      X : Z, Y : Z, Zc : Z, inf : bool, mz : Z, nz : bool, vz : Z, alias : bool
 PRE [ tptr t_ge, tptr t_gej, tptr t_fe ]
   PROP (writable_share shr; readable_share sha; readable_share shz; mz <= 8;
         alias = true -> zi = offset_val 0 r)
   PARAMS (r; a; zi)
   SEP (if alias
        then (fe_rep shr mz nz vz (offset_val 0 r) * data_at_ shr t_fe (offset_val 72 r) *
              field_at_ shr t_ge [StructField _infinity] r * spacer shr 148 152 r)%logic
        else (data_at_ shr t_ge r * fe_rep shz mz nz vz zi)%logic;
        gej_rep sha X Y Zc inf a)
 POST [ tvoid ]
   EX x : Z, EX y : Z,
   PROP (feq x (X * vz ^ 2); feq y (Y * vz ^ 3))
   RETURN ()
   SEP (ge_rep_m shr 1 false 1 false x y false r; gej_rep sha X Y Zc inf a;
        if alias then emp else fe_rep shz mz nz vz zi)).
Definition ge_set_gej_zinv_impl_spec := (_secp521r1_ge_impl_set_gej_zinv, ge_set_gej_zinv_funspec).
Definition ge_set_gej_zinv_spec := (_secp521r1_ge_set_gej_zinv, ge_set_gej_zinv_funspec).

(** Other Jacobian coordinates of the same point: (X s^2, Y s^3, Z s). *)
Abbreviation gej_rescale_funspec :=
 (WITH r : val, s : val, shr : share, shs : share, X : Z, Y : Z, Zc : Z, inf : bool,
      ms : Z, ns : bool, vs : Z
 PRE [ tptr t_gej, tptr t_fe ]
   PROP (writable_share shr; readable_share shs; ms <= 8)
   PARAMS (r; s)
   SEP (gej_rep shr X Y Zc inf r; fe_rep shs ms ns vs s)
 POST [ tvoid ]
   EX X' : Z, EX Y' : Z, EX Z' : Z,
   PROP (feq X' (X * vs ^ 2); feq Y' (Y * vs ^ 3); feq Z' (Zc * vs))
   RETURN ()
   SEP (gej_rep shr X' Y' Z' inf r; fe_rep shs ms ns vs s)).
Definition gej_rescale_impl_spec := (_secp521r1_gej_impl_rescale, gej_rescale_funspec).
Definition gej_rescale_spec := (_secp521r1_gej_rescale, gej_rescale_funspec).

(** Jacobian to affine, with the inverse of z. The argument [a] is changed to other
    coordinates of the same point. The coordinates of the result are products, of magnitude 1
    and not normalized (secp521r1_ge_set_gej_var sets them to 0 for infinity, which is within
    that). *)
Abbreviation ge_set_gej_funspec :=
 (WITH r : val, a : val, shr : share, sha : share, X : Z, Y : Z, Zc : Z, inf : bool, gv : globals
 PRE [ tptr t_ge, tptr t_gej ]
   PROP (writable_share shr; writable_share sha)
   PARAMS (r; a) GLOBALS (gv)
   SEP (data_at_ shr t_ge r; gej_rep sha X Y Zc inf a; modinfo_fe_at gv)
 POST [ tvoid ]
   EX x : Z, EX y : Z, EX X' : Z, EX Y' : Z, EX Z' : Z,
   PROP (forall P, gej_pt P X Y Zc inf -> ge_pt P x y inf /\ gej_pt P X' Y' Z' inf)
   RETURN ()
   SEP (ge_rep_m shr 1 false 1 false x y inf r; gej_rep sha X' Y' Z' inf a; modinfo_fe_at gv)).
Definition ge_set_gej_impl_spec := (_secp521r1_ge_impl_set_gej, ge_set_gej_funspec).
Definition ge_set_gej_spec := (_secp521r1_ge_set_gej, ge_set_gej_funspec).

(** The same in variable time, with the inverse that reads the table of
    secp256k1_ctz64_var_debruijn. *)
Abbreviation ge_set_gej_var_funspec :=
 (WITH r : val, a : val, shr : share, sha : share, X : Z, Y : Z, Zc : Z, inf : bool, gv : globals
 PRE [ tptr t_ge, tptr t_gej ]
   PROP (writable_share shr; writable_share sha)
   PARAMS (r; a) GLOBALS (gv)
   SEP (data_at_ shr t_ge r; gej_rep sha X Y Zc inf a; modinfo_fe_at gv; ctz64_table_at gv)
 POST [ tvoid ]
   EX x : Z, EX y : Z, EX X' : Z, EX Y' : Z, EX Z' : Z,
   PROP (forall P, gej_pt P X Y Zc inf -> ge_pt P x y inf /\ gej_pt P X' Y' Z' inf)
   RETURN ()
   SEP (ge_rep_m shr 1 false 1 false x y inf r; gej_rep sha X' Y' Z' inf a; modinfo_fe_at gv;
        ctz64_table_at gv)).
Definition ge_set_gej_var_impl_spec := (_secp521r1_ge_impl_set_gej_var, ge_set_gej_var_funspec).
Definition ge_set_gej_var_spec := (_secp521r1_ge_set_gej_var, ge_set_gej_var_funspec).

(** The doubling. The point must not have order 2. *)
Abbreviation gej_double_funspec :=
 (WITH r : val, a : val, shr : share, sha : share, X : Z, Y : Z, Zc : Z, inf : bool, alias : bool
 PRE [ tptr t_gej, tptr t_gej ]
   PROP (writable_share shr; readable_share sha; alias = true -> a = r)
   PARAMS (r; a)
   SEP (if alias then emp else data_at_ shr t_gej r;
        gej_rep (if alias then shr else sha) X Y Zc inf a)
 POST [ tvoid ]
   EX X3 : Z, EX Y3 : Z, EX Z3 : Z,
   PROP (feq Z3 (Y * Zc);
         forall P, gej_pt P X Y Zc inf -> pt_odd P -> gej_pt (pt_double P) X3 Y3 Z3 inf)
   RETURN ()
   SEP (gej_rep shr X3 Y3 Z3 inf r; if alias then emp else gej_rep sha X Y Zc inf a)).
Definition gej_double_impl_spec := (_secp521r1_gej_impl_double, gej_double_funspec).
Definition gej_double_spec := (_secp521r1_gej_double, gej_double_funspec).

(** The doubling, with the ratio of the z coordinates in [rzr] if that is not a null pointer
    ([has_rzr]). *)
Abbreviation gej_double_var_funspec :=
 (WITH r : val, a : val, rzr : val, shr : share, sha : share, shz : share,
      X : Z, Y : Z, Zc : Z, inf : bool, alias : bool, has_rzr : bool
 PRE [ tptr t_gej, tptr t_gej, tptr t_fe ]
   PROP (writable_share shr; readable_share sha; writable_share shz; alias = true -> a = r)
   PARAMS (r; a; if has_rzr then rzr else nullval)
   SEP (if alias then emp else data_at_ shr t_gej r;
        gej_rep (if alias then shr else sha) X Y Zc inf a;
        if has_rzr then data_at_ shz t_fe rzr else emp)
 POST [ tvoid ]
   EX X3 : Z, EX Y3 : Z, EX Z3 : Z, EX zr : Z,
   PROP (inf = false -> feq Z3 (Zc * zr);
         forall P, gej_pt P X Y Zc inf -> pt_odd P -> gej_pt (pt_double P) X3 Y3 Z3 inf)
   RETURN ()
   SEP (gej_rep shr X3 Y3 Z3 inf r; if alias then emp else gej_rep sha X Y Zc inf a;
        if has_rzr then fe_rep shz 1 false zr rzr else emp)).
Definition gej_double_var_impl_spec := (_secp521r1_gej_impl_double_var, gej_double_var_funspec).
Definition gej_double_var_spec := (_secp521r1_gej_double_var, gej_double_var_funspec).

(** The sum of two points in Jacobian coordinates. The first point must not have order 2 (no
    point of the curve has: [on_curve_odd] in curve_order2.v); the code needs this when the
    points are equal. *)
Abbreviation gej_add_var_funspec :=
 (WITH r : val, a : val, b : val, rzr : val, shr : share, sha : share, shb : share, shz : share,
      X1 : Z, Y1 : Z, Z1 : Z, inf1 : bool, X2 : Z, Y2 : Z, Z2 : Z, inf2 : bool,
      alias : bool, has_rzr : bool
 PRE [ tptr t_gej, tptr t_gej, tptr t_gej, tptr t_fe ]
   PROP (writable_share shr; readable_share sha; readable_share shb; writable_share shz;
         alias = true -> a = r; has_rzr = true -> inf1 = false)
   PARAMS (r; a; b; if has_rzr then rzr else nullval)
   SEP (if alias then emp else data_at_ shr t_gej r;
        gej_rep (if alias then shr else sha) X1 Y1 Z1 inf1 a;
        gej_rep shb X2 Y2 Z2 inf2 b;
        if has_rzr then data_at_ shz t_fe rzr else emp)
 POST [ tvoid ]
   EX X3 : Z, EX Y3 : Z, EX Z3 : Z, EX inf3 : bool, EX zr : Z,
   PROP (has_rzr = true -> feq Z3 (Z1 * zr);
         forall P Q, gej_pt P X1 Y1 Z1 inf1 -> gej_pt Q X2 Y2 Z2 inf2 -> pt_odd P ->
                     gej_pt (pt_add P Q) X3 Y3 Z3 inf3)
   RETURN ()
   SEP (gej_rep shr X3 Y3 Z3 inf3 r; if alias then emp else gej_rep sha X1 Y1 Z1 inf1 a;
        gej_rep shb X2 Y2 Z2 inf2 b;
        if has_rzr then fe_rep shz 1 false zr rzr else emp)).
Definition gej_add_var_impl_spec := (_secp521r1_gej_impl_add_var, gej_add_var_funspec).
Definition gej_add_var_spec := (_secp521r1_gej_add_var, gej_add_var_funspec).

(** The sum of a point in Jacobian coordinates and one in affine coordinates. *)
Abbreviation gej_add_ge_var_funspec :=
 (WITH r : val, a : val, b : val, rzr : val, shr : share, sha : share, shb : share, shz : share,
      X1 : Z, Y1 : Z, Z1 : Z, inf1 : bool,
      mx2 : Z, nx2 : bool, my2 : Z, ny2 : bool, x2 : Z, y2 : Z, inf2 : bool,
      alias : bool, has_rzr : bool
 PRE [ tptr t_gej, tptr t_gej, tptr t_ge, tptr t_fe ]
   PROP (writable_share shr; readable_share sha; readable_share shb; writable_share shz;
         mx2 <= 4; my2 <= 3; alias = true -> a = r; has_rzr = true -> inf1 = false)
   PARAMS (r; a; b; if has_rzr then rzr else nullval)
   SEP (if alias then emp else data_at_ shr t_gej r;
        gej_rep (if alias then shr else sha) X1 Y1 Z1 inf1 a;
        ge_rep_m shb mx2 nx2 my2 ny2 x2 y2 inf2 b;
        if has_rzr then data_at_ shz t_fe rzr else emp)
 POST [ tvoid ]
   EX X3 : Z, EX Y3 : Z, EX Z3 : Z, EX inf3 : bool, EX zr : Z,
   PROP (has_rzr = true -> feq Z3 (Z1 * zr);
         forall P Q, gej_pt P X1 Y1 Z1 inf1 -> ge_pt Q x2 y2 inf2 -> pt_odd P ->
                     gej_pt (pt_add P Q) X3 Y3 Z3 inf3)
   RETURN ()
   SEP (gej_rep shr X3 Y3 Z3 inf3 r; if alias then emp else gej_rep sha X1 Y1 Z1 inf1 a;
        ge_rep_m shb mx2 nx2 my2 ny2 x2 y2 inf2 b;
        if has_rzr then fe_rep shz 6 false zr rzr else emp)).
Definition gej_add_ge_var_impl_spec := (_secp521r1_gej_impl_add_ge_var, gej_add_ge_var_funspec).
Definition gej_add_ge_var_spec := (_secp521r1_gej_add_ge_var, gej_add_ge_var_funspec).

(** The sum of a point in Jacobian coordinates and one in affine coordinates that is not
    infinity, without branches. Both points have to be on the curve. *)
Abbreviation gej_add_ge_funspec :=
 (WITH r : val, a : val, b : val, shr : share, sha : share, shb : share,
      X1 : Z, Y1 : Z, Z1 : Z, inf1 : bool,
      mx2 : Z, nx2 : bool, my2 : Z, ny2 : bool, x2 : Z, y2 : Z, alias : bool, gv : globals
 PRE [ tptr t_gej, tptr t_gej, tptr t_ge ]
   PROP (writable_share shr; readable_share sha; readable_share shb; mx2 <= 4; my2 <= 3;
         alias = true -> a = r)
   PARAMS (r; a; b) GLOBALS (gv)
   SEP (if alias then emp else data_at_ shr t_gej r;
        gej_rep (if alias then shr else sha) X1 Y1 Z1 inf1 a;
        ge_rep_m shb mx2 nx2 my2 ny2 x2 y2 false b; fe_one_rep gv)
 POST [ tvoid ]
   EX X3 : Z, EX Y3 : Z, EX Z3 : Z, EX inf3 : bool,
   PROP (forall P Q, gej_pt P X1 Y1 Z1 inf1 -> ge_pt Q x2 y2 false ->
                     on_curve P -> on_curve Q -> gej_pt (pt_add P Q) X3 Y3 Z3 inf3)
   RETURN ()
   SEP (gej_rep shr X3 Y3 Z3 inf3 r; if alias then emp else gej_rep sha X1 Y1 Z1 inf1 a;
        ge_rep_m shb mx2 nx2 my2 ny2 x2 y2 false b; fe_one_rep gv)).
Definition gej_add_ge_impl_spec := (_secp521r1_gej_impl_add_ge, gej_add_ge_funspec).
Definition gej_add_ge_spec := (_secp521r1_gej_add_ge, gej_add_ge_funspec).

(** Comparisons. Points of the curve that are not of order 2 are equal if the result is 1. *)
Abbreviation gej_eq_var_funspec :=
 (WITH a : val, b : val, sha : share, shb : share,
      X1 : Z, Y1 : Z, Z1 : Z, inf1 : bool, X2 : Z, Y2 : Z, Z2 : Z, inf2 : bool
 PRE [ tptr t_gej, tptr t_gej ]
   PROP (readable_share sha; readable_share shb)
   PARAMS (a; b)
   SEP (gej_rep sha X1 Y1 Z1 inf1 a; gej_rep shb X2 Y2 Z2 inf2 b)
 POST [ tint ]
   EX e : bool,
   PROP (forall P Q, gej_pt P X1 Y1 Z1 inf1 -> gej_pt Q X2 Y2 Z2 inf2 ->
                     on_curve P -> on_curve Q -> pt_odd P -> pt_odd Q ->
                     (e = true <-> pt_eq P Q))
   RETURN (bool_int e)
   SEP (gej_rep sha X1 Y1 Z1 inf1 a; gej_rep shb X2 Y2 Z2 inf2 b)).
Definition gej_eq_var_impl_spec := (_secp521r1_gej_impl_eq_var, gej_eq_var_funspec).
Definition gej_eq_var_spec := (_secp521r1_gej_eq_var, gej_eq_var_funspec).

Abbreviation gej_eq_ge_var_funspec :=
 (WITH a : val, b : val, sha : share, shb : share,
      X1 : Z, Y1 : Z, Z1 : Z, inf1 : bool,
      mx2 : Z, nx2 : bool, my2 : Z, ny2 : bool, x2 : Z, y2 : Z, inf2 : bool
 PRE [ tptr t_gej, tptr t_ge ]
   PROP (readable_share sha; readable_share shb; mx2 <= 4; my2 <= 3)
   PARAMS (a; b)
   SEP (gej_rep sha X1 Y1 Z1 inf1 a; ge_rep_m shb mx2 nx2 my2 ny2 x2 y2 inf2 b)
 POST [ tint ]
   EX e : bool,
   PROP (forall P Q, gej_pt P X1 Y1 Z1 inf1 -> ge_pt Q x2 y2 inf2 ->
                     on_curve P -> on_curve Q -> pt_odd P -> pt_odd Q ->
                     (e = true <-> pt_eq P Q))
   RETURN (bool_int e)
   SEP (gej_rep sha X1 Y1 Z1 inf1 a; ge_rep_m shb mx2 nx2 my2 ny2 x2 y2 inf2 b)).
Definition gej_eq_ge_var_impl_spec := (_secp521r1_gej_impl_eq_ge_var, gej_eq_ge_var_funspec).
Definition gej_eq_ge_var_spec := (_secp521r1_gej_eq_ge_var, gej_eq_ge_var_funspec).

Abbreviation ge_eq_var_funspec :=
 (WITH a : val, b : val, sha : share, shb : share,
      mx1 : Z, nx1 : bool, my1 : Z, ny1 : bool, x1 : Z, y1 : Z, inf1 : bool,
      mx2 : Z, nx2 : bool, my2 : Z, ny2 : bool, x2 : Z, y2 : Z, inf2 : bool
 PRE [ tptr t_ge, tptr t_ge ]
   PROP (readable_share sha; readable_share shb; mx1 <= 4; my1 <= 3; mx2 <= 4; my2 <= 3)
   PARAMS (a; b)
   SEP (ge_rep_m sha mx1 nx1 my1 ny1 x1 y1 inf1 a; ge_rep_m shb mx2 nx2 my2 ny2 x2 y2 inf2 b)
 POST [ tint ]
   EX e : bool,
   PROP (forall P Q, ge_pt P x1 y1 inf1 -> ge_pt Q x2 y2 inf2 -> (e = true <-> pt_eq P Q))
   RETURN (bool_int e)
   SEP (ge_rep_m sha mx1 nx1 my1 ny1 x1 y1 inf1 a; ge_rep_m shb mx2 nx2 my2 ny2 x2 y2 inf2 b)).
Definition ge_eq_var_impl_spec := (_secp521r1_ge_impl_eq_var, ge_eq_var_funspec).
Definition ge_eq_var_spec := (_secp521r1_ge_eq_var, ge_eq_var_funspec).

(** Whether the point is on the curve (and not infinity). *)
Abbreviation ge_is_valid_var_funspec :=
 (WITH a : val, sh : share, mx : Z, nx : bool, my : Z, ny : bool, x : Z, y : Z, inf : bool,
      gv : globals
 PRE [ tptr t_ge ]
   PROP (readable_share sh; mx <= 4; my <= 3)
   PARAMS (a) GLOBALS (gv)
   SEP (ge_rep_m sh mx nx my ny x y inf a; fe_const_b_rep gv)
 POST [ tint ]
   PROP ()
   RETURN (bool_int (andb (negb inf) (feqb (y ^ 2) (x ^ 3 - 3 * x + b521))))
   SEP (ge_rep_m sh mx nx my ny x y inf a; fe_const_b_rep gv)).
Definition ge_is_valid_var_impl_spec := (_secp521r1_ge_impl_is_valid_var, ge_is_valid_var_funspec).
Definition ge_is_valid_var_spec := (_secp521r1_ge_is_valid_var, ge_is_valid_var_funspec).

(** Whether the candidate square root [fsqrt] of x^3 - 3 x + b has the parity [odd]:
    secp521r1_ge_set_xo_var then takes it as y, and its opposite otherwise. *)
Definition xo_keeps (x : Z) (odd : bool) : bool :=
  Bool.eqb (Z.odd (fsqrt (x ^ 3 - 3 * x + b521) mod p521)) odd.

(** The point with the x coordinate [x] and a y coordinate of the given parity, if there is one:
    y is plus or minus the candidate square root [fsqrt] of x^3 - 3 x + b, and the result says
    whether that is a square root.

    The x coordinate of the result is a copy of [x]. The y coordinate is the normalized square
    root, or the opposite of it, which has the magnitude 2 and is not normalized. *)
Abbreviation ge_set_xo_var_funspec :=
 (WITH r : val, x : val, shr : share, shx : share, mx : Z, nx : bool, vx : Z, odd : bool,
      gv : globals
 PRE [ tptr t_ge, tptr t_fe, tint ]
   PROP (writable_share shr; readable_share shx; mx <= 4)
   PARAMS (r; x; bool_int odd) GLOBALS (gv)
   SEP (data_at_ shr t_ge r; fe_rep shx mx nx vx x; fe_const_b_rep gv)
 POST [ tint ]
   EX y : Z,
   PROP (feq (y ^ 2) (fsqrt (vx ^ 3 - 3 * vx + b521) ^ 2);
         ~ feq y 0 -> Z.odd (y mod p521) = odd)
   RETURN (bool_int (feqb (fsqrt (vx ^ 3 - 3 * vx + b521) ^ 2) (vx ^ 3 - 3 * vx + b521)))
   SEP (ge_rep_m shr mx nx (if xo_keeps vx odd then 1 else 2) (xo_keeps vx odd) vx y false r;
        fe_rep shx mx nx vx x; fe_const_b_rep gv)).
Definition ge_set_xo_var_impl_spec := (_secp521r1_ge_impl_set_xo_var, ge_set_xo_var_funspec).
Definition ge_set_xo_var_spec := (_secp521r1_ge_set_xo_var, ge_set_xo_var_funspec).

(** Storage. *)
Abbreviation ge_to_storage_funspec :=
 (WITH r : val, a : val, shr : share, sha : share, mx : Z, nx : bool, my : Z, ny : bool,
      x : Z, y : Z, inf : bool
 PRE [ tptr t_ge_storage, tptr t_ge ]
   PROP (writable_share shr; readable_share sha; mx <= 4; my <= 3)
   PARAMS (r; a)
   SEP (data_at_ shr t_ge_storage r; ge_rep_m sha mx nx my ny x y inf a)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (ge_storage_rep shr x y r; ge_rep_m sha mx nx my ny x y inf a)).
Definition ge_to_storage_impl_spec := (_secp521r1_ge_impl_to_storage, ge_to_storage_funspec).
Definition ge_to_storage_spec := (_secp521r1_ge_to_storage, ge_to_storage_funspec).

(** The coordinates of the result are normalized. *)
Definition ge_from_storage_spec :=
 DECLARE _secp521r1_ge_from_storage
 WITH r : val, a : val, shr : share, sha : share, x : Z, y : Z
 PRE [ tptr t_ge, tptr t_ge_storage ]
   PROP (writable_share shr; readable_share sha)
   PARAMS (r; a)
   SEP (data_at_ shr t_ge r; ge_storage_rep sha x y a)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (ge_rep_m shr 1 true 1 true x y false r; ge_storage_rep sha x y a).

Definition ge_storage_cmov_spec :=
 DECLARE _secp521r1_ge_storage_cmov
 WITH r : val, a : val, shr : share, sha : share, xr : Z, yr : Z, xa : Z, ya : Z, flag : bool
 PRE [ tptr t_ge_storage, tptr t_ge_storage, tint ]
   PROP (writable_share shr; readable_share sha)
   PARAMS (r; a; bool_int flag)
   SEP (ge_storage_rep shr xr yr r; ge_storage_rep sha xa ya a)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (ge_storage_rep shr (if flag then xa else xr) (if flag then ya else yr) r;
        ge_storage_rep sha xa ya a).

(** The group of secp521r1 has cofactor 1. *)
Abbreviation ge_is_in_correct_subgroup_funspec :=
 (WITH a : val
 PRE [ tptr t_ge ] PROP () PARAMS (a) SEP ()
 POST [ tint ] PROP () RETURN (Vint (Int.repr 1)) SEP ()).
Definition ge_is_in_correct_subgroup_impl_spec :=
  (_secp521r1_ge_impl_is_in_correct_subgroup, ge_is_in_correct_subgroup_funspec).

Definition group_specs : funspecs :=
  [ge_verify_spec; gej_verify_spec; gej_set_infinity_spec; ge_set_infinity_spec;
   ge_copy_spec; gej_copy_spec; ge_set_xy_impl_spec; ge_set_xy_spec;
   ge_is_infinity_impl_spec; ge_is_infinity_spec; gej_is_infinity_impl_spec;
   gej_is_infinity_spec; ge_neg_impl_spec; ge_neg_spec; gej_neg_impl_spec; gej_neg_spec;
   gej_set_ge_impl_spec; gej_set_ge_spec;
   ge_set_gej_zinv_impl_spec; ge_set_gej_zinv_spec; gej_rescale_impl_spec; gej_rescale_spec;
   ge_set_gej_impl_spec; ge_set_gej_spec; ge_set_gej_var_impl_spec; ge_set_gej_var_spec;
   gej_double_impl_spec; gej_double_spec; gej_double_var_impl_spec; gej_double_var_spec;
   gej_add_var_impl_spec; gej_add_var_spec; gej_add_ge_var_impl_spec; gej_add_ge_var_spec;
   gej_add_ge_impl_spec; gej_add_ge_spec; gej_eq_var_impl_spec; gej_eq_var_spec;
   gej_eq_ge_var_impl_spec; gej_eq_ge_var_spec; ge_eq_var_impl_spec; ge_eq_var_spec;
   ge_is_valid_var_impl_spec;
   ge_is_valid_var_spec; ge_set_xo_var_impl_spec; ge_set_xo_var_spec;
   ge_to_storage_impl_spec; ge_to_storage_spec; ge_from_storage_spec; ge_storage_cmov_spec;
   ge_is_in_correct_subgroup_impl_spec].
