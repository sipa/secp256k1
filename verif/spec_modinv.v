(** Specifications of secp256k1_modinv64_521 and secp256k1_modinv64_521_var (src/modinv64.h),
    after the comments of that file.

    verif_mi7_modinv_var.v and verif_mi8_modinv.v prove them, the second one with the
    premise [hdivsteps_converge] of divstep.v, which cv_converge.v proves. *)
Require Import fv521.base.

(** A secp256k1_modinv64_521_signed62 at [p] with the limbs [v]. *)
Definition signed62_at (sh : share) (v : list Z) (p : val) : mpred :=
  data_at sh t_signed62 (map Vlong (map Int64.repr v)) p.

(** A secp256k1_modinv64_521_modinfo at [p] for the modulus [M]: the limbs of [M], all in
    (-2^62, 2^62), and the inverse of [M] modulo 2^62. *)
Definition modinfo_at (sh : share) (M : Z) (p : val) : mpred :=
  EX lm : list Z, EX minv : Z,
  !! (Zlength lm = 9 /\ Forall (fun a => - 2^62 < a < 2^62) lm /\ signed62_val lm = M /\
      0 <= minv < 2^62 /\ (minv * M) mod 2^62 = 1) &&
  data_at sh t_modinfo (map Vlong (map Int64.repr lm), Vlong (Int64.repr minv)) p.

Definition modinv64_521_pre (v : list Z) (M : Z) : Prop :=
  Zlength v = 9 /\ Forall (fun a => - 2^62 < a < 2^62) v /\
  3 <= M < 2^521 /\ Z.odd M = true /\
  0 <= signed62_val v < M /\
  (signed62_val v <> 0 -> Z.gcd (signed62_val v) M = 1).

Definition modinv64_521_post (v v' : list Z) (M : Z) : Prop :=
  Zlength v' = 9 /\ Forall (fun a => 0 <= a < 2^62) v' /\
  0 <= signed62_val v' < M /\
  (signed62_val v = 0 -> signed62_val v' = 0) /\
  (signed62_val v <> 0 -> (signed62_val v' * signed62_val v) mod M = 1).

Definition modinv64_521_spec :=
 DECLARE _secp256k1_modinv64_521
 WITH x : val, modinfo : val, shx : share, shm : share, v : list Z, M : Z
 PRE [ tptr t_signed62, tptr t_modinfo ]
   PROP (writable_share shx; readable_share shm; modinv64_521_pre v M)
   PARAMS (x; modinfo)
   SEP (signed62_at shx v x; modinfo_at shm M modinfo)
 POST [ tvoid ]
   EX v' : list Z,
   PROP (modinv64_521_post v v' M)
   RETURN ()
   SEP (signed62_at shx v' x; modinfo_at shm M modinfo).

Definition modinv64_521_var_spec :=
 DECLARE _secp256k1_modinv64_521_var
 WITH x : val, modinfo : val, shx : share, shm : share, v : list Z, M : Z, gv : globals
 PRE [ tptr t_signed62, tptr t_modinfo ]
   PROP (writable_share shx; readable_share shm; modinv64_521_pre v M)
   PARAMS (x; modinfo) GLOBALS (gv)
   SEP (signed62_at shx v x; modinfo_at shm M modinfo; ctz64_table_at gv)
 POST [ tvoid ]
   EX v' : list Z,
   PROP (modinv64_521_post v v' M)
   RETURN ()
   SEP (signed62_at shx v' x; modinfo_at shm M modinfo; ctz64_table_at gv).

Definition modinv_specs : funspecs := [modinv64_521_spec; modinv64_521_var_spec].
