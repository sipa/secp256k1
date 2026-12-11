(** Specifications of the functions that secp256k1_modinv64_521 and secp256k1_modinv64_521_var
    (src/modinv64_impl.h) are made of, and of the signed 128-bit integers of
    src/int128_struct_impl.h that they use. *)
Require Import fv521.base.
Require Export fv521.spec_modinv fv521.divstep.

Definition t_trans := Tstruct _secp256k1_modinv64_trans2x2 noattr.      (* secp256k1_modinv64_trans2x2 *)

(** [is_i64 x]: [x] is the value of an int64_t. As a C value it is [u64 x], the same as for a
    uint64_t: [Vlong (Int64.repr x)]. *)
Definition is_i64 (x : Z) : Prop := - 2^63 <= x < 2^63.

(** A secp256k1_int128 at [p] with the (signed) value [c]: two's complement in two uint64_t. *)
Definition i128_at (sh : share) (c : Z) (p : val) : mpred :=
  !! (- 2^127 <= c < 2^127) &&
  data_at sh t_u128 (u64 (c mod 2^64), u64 (c / 2^64)) p.

(** The integer that the limbs [l] stand for, in radix 2^62, for any number of limbs. *)
Definition s62_val (l : list Z) : Z := fold_right (fun a acc => a + 2^62 * acc) 0 l.

Lemma signed62_val_s62_val : forall l, Zlength l = 9 -> signed62_val l = s62_val l.
Proof.
  intros l H.
  do 9 (destruct l as [|? l]; [exfalso; revert H; clear; intro H; autorewrite with sublist in H; lia|]).
  destruct l; [|exfalso; revert H; clear; intro H; autorewrite with sublist in H; rep_lia].
  unfold signed62_val, s62_val, fold_right. ring.
Qed.

(** A secp256k1_modinv64_trans2x2 at [p]. *)
Definition trans_at (sh : share) (u v q r : Z) (p : val) : mpred :=
  data_at sh t_trans (u64 u, (u64 v, (u64 q, u64 r))) p.

(** What the code relies on for a transition matrix. *)
Definition trans_ok (u v q r : Z) : Prop :=
  Z.abs u + Z.abs v <= 2^62 /\ Z.abs q + Z.abs r <= 2^62.

(** ** int128_struct_impl.h, signed *)

Definition mul128_spec :=
 DECLARE _secp256k1_mul128
 WITH a : Z, b : Z, hi : val, sh : share
 PRE [ tlong, tlong, tptr tlong ]
   PROP (writable_share sh; is_i64 a; is_i64 b)
   PARAMS (u64 a; u64 b; hi)
   SEP (data_at_ sh tlong hi)
 POST [ tlong ]
   PROP () RETURN (u64 (a * b))
   SEP (data_at sh tlong (u64 ((a * b) / 2^64)) hi).

Definition i128_mul_spec :=
 DECLARE _secp256k1_i128_mul
 WITH r : val, sh : share, a : Z, b : Z
 PRE [ tptr t_u128, tlong, tlong ]
   PROP (writable_share sh; is_i64 a; is_i64 b)
   PARAMS (r; u64 a; u64 b)
   SEP (data_at_ sh t_u128 r)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (i128_at sh (a * b) r).

Definition i128_accum_mul_spec :=
 DECLARE _secp256k1_i128_accum_mul
 WITH r : val, sh : share, c : Z, a : Z, b : Z
 PRE [ tptr t_u128, tlong, tlong ]
   PROP (writable_share sh; is_i64 a; is_i64 b; (- 2^127 <= c + a * b < 2^127)%Z)
   PARAMS (r; u64 a; u64 b)
   SEP (i128_at sh c r)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (i128_at sh (c + a * b) r).

(** An arithmetic shift: the quotient is rounded down. *)
Definition i128_rshift_spec :=
 DECLARE _secp256k1_i128_rshift
 WITH r : val, sh : share, c : Z, n : Z
 PRE [ tptr t_u128, tuint ]
   PROP (writable_share sh; 0 <= n < 128)
   PARAMS (r; Vint (Int.repr n))
   SEP (i128_at sh c r)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (i128_at sh (c / 2^n) r).

Definition i128_to_u64_spec :=
 DECLARE _secp256k1_i128_to_u64
 WITH a : val, sh : share, c : Z
 PRE [ tptr t_u128 ]
   PROP (readable_share sh)
   PARAMS (a)
   SEP (i128_at sh c a)
 POST [ tulong ]
   PROP () RETURN (u64 (c mod 2^64))
   SEP (i128_at sh c a).

(** The low 64 bits as an int64_t: the value [c] itself if it is one. *)
Definition i128_to_i64_spec :=
 DECLARE _secp256k1_i128_to_i64
 WITH a : val, sh : share, c : Z
 PRE [ tptr t_u128 ]
   PROP (readable_share sh)
   PARAMS (a)
   SEP (i128_at sh c a)
 POST [ tlong ]
   PROP () RETURN (u64 c)
   SEP (i128_at sh c a).

Definition i128s_specs : funspecs :=
  [mul128_spec; i128_mul_spec; i128_accum_mul_spec; i128_rshift_spec; i128_to_u64_spec;
   i128_to_i64_spec].

(** ** util.h *)

(** The number of trailing zero bits of a nonzero [x]: the software emulation, which reads the
    number from a table. *)
Definition ctz64_var_debruijn_spec :=
 DECLARE _secp256k1_ctz64_var_debruijn
 WITH x : Z, gv : globals
 PRE [ tulong ]
   PROP (0 < x < 2^64)
   PARAMS (u64 x) GLOBALS (gv)
   SEP (ctz64_table_at gv)
 POST [ tint ]
   EX n : Z,
   PROP (0 <= n < 64; (2^n | x); Z.odd (x / 2^n) = true)
   RETURN (Vint (Int.repr n))
   SEP (ctz64_table_at gv).

(** The same. In the program of the proofs the function calls the one above: fe_ge.c defines
    USE_FORCE_CTZ_DEBRUIJN. Without that macro it calls a builtin function of the compiler
    where there is one, for which Verifiable C has no rules. *)
Definition ctz64_var_spec :=
 DECLARE _secp256k1_ctz64_var
 WITH x : Z, gv : globals
 PRE [ tulong ]
   PROP (0 < x < 2^64)
   PARAMS (u64 x) GLOBALS (gv)
   SEP (ctz64_table_at gv)
 POST [ tint ]
   EX n : Z,
   PROP (0 <= n < 64; (2^n | x); Z.odd (x / 2^n) = true)
   RETURN (Vint (Int.repr n))
   SEP (ctz64_table_at gv).

(** ** modinv64_impl.h *)

Definition signed62_copy_spec :=
 DECLARE _secp256k1_modinv64_521_signed62_copy
 WITH r : val, a : val, shr : share, sha : share, v : list Z
 PRE [ tptr t_signed62, tptr t_signed62 ]
   PROP (writable_share shr; readable_share sha; Zlength v = 9)
   PARAMS (r; a)
   SEP (data_at_ shr t_signed62 r; signed62_at sha v a)
 POST [ tvoid ]
   PROP () RETURN ()
   SEP (signed62_at shr v r; signed62_at sha v a).

(** 62 divsteps on the low bits [f0] and [g0] of [f] and [g]: the matrix that maps (f, g) to
    2^62 times the result, and the new eta. *)
Definition divsteps_62_var_spec :=
 DECLARE _secp256k1_modinv64_divsteps_62_var
 WITH eta : Z, f0 : Z, g0 : Z, f : Z, g : Z, t : val, sh : share, gv : globals
 PRE [ tlong, tulong, tulong, tptr t_trans ]
   PROP (writable_share sh; - 2^30 <= eta <= 2^30; Z.odd f = true;
         f mod 2^62 = f0 mod 2^62; g mod 2^62 = g0 mod 2^62)
   PARAMS (u64 eta; u64 f0; u64 g0; t) GLOBALS (gv)
   SEP (data_at_ sh t_trans t; ctz64_table_at gv)
 POST [ tlong ]
   EX u : Z, EX v : Z, EX q : Z, EX r : Z,
   PROP (trans_ok u v q r;
         (u * f + v * g = 2^62 * dst_f (edivsteps 62 (eta, f, g)))%Z;
         (q * f + r * g = 2^62 * dst_g (edivsteps 62 (eta, f, g)))%Z)
   RETURN (u64 (dst_e (edivsteps 62 (eta, f, g))))
   SEP (trans_at sh u v q r t; ctz64_table_at gv).

(** 61 divsteps of the other variant. The matrix maps (f, g) to 2^62 times the result as well:
    the C code starts from twice the identity matrix. *)
Definition divsteps_61_spec :=
 DECLARE _secp256k1_modinv64_521_divsteps_61
 WITH zeta : Z, f0 : Z, g0 : Z, f : Z, g : Z, t : val, sh : share
 PRE [ tlong, tulong, tulong, tptr t_trans ]
   PROP (writable_share sh; - 2^30 <= zeta <= 2^30; Z.odd f = true;
         f mod 2^62 = f0 mod 2^62; g mod 2^62 = g0 mod 2^62)
   PARAMS (u64 zeta; u64 f0; u64 g0; t)
   SEP (data_at_ sh t_trans t)
 POST [ tlong ]
   EX u : Z, EX v : Z, EX q : Z, EX r : Z,
   PROP (trans_ok u v q r;
         (u * f + v * g = 2^62 * dst_f (hdivsteps 61 (zeta, f, g)))%Z;
         (q * f + r * g = 2^62 * dst_g (hdivsteps 61 (zeta, f, g)))%Z)
   RETURN (u64 (dst_e (hdivsteps 61 (zeta, f, g))))
   SEP (trans_at sh u v q r t).

(** The limbs of d and e: all but the last in [0, 2^62). *)
Definition de_limbs_ok (l : list Z) : Prop :=
  Zlength l = 9 /\ Forall (fun a => 0 <= a < 2^62) (sublist 0 8 l) /\ - 2^62 < Znth 8 l < 2^62.

(** (d, e) := t (d, e) / 2^62 modulo M, with d and e in (-2M, M) before and after. *)
Definition update_de_62_spec :=
 DECLARE _secp256k1_modinv64_521_update_de_62
 WITH d : val, e : val, t : val, modinfo : val, sh : share, sht : share, shm : share,
      ld : list Z, le : list Z, u : Z, v : Z, q : Z, r : Z, M : Z
 PRE [ tptr t_signed62, tptr t_signed62, tptr t_trans, tptr t_modinfo ]
   PROP (writable_share sh; readable_share sht; readable_share shm;
         de_limbs_ok ld; de_limbs_ok le; trans_ok u v q r; 3 <= M < 2^521;
         (- 2 * M < s62_val ld < M)%Z; (- 2 * M < s62_val le < M)%Z)
   PARAMS (d; e; t; modinfo)
   SEP (signed62_at sh ld d; signed62_at sh le e; trans_at sht u v q r t;
        modinfo_at shm M modinfo)
 POST [ tvoid ]
   EX ld' : list Z, EX le' : list Z,
   PROP (de_limbs_ok ld'; de_limbs_ok le';
         (- 2 * M < s62_val ld' < M)%Z; (- 2 * M < s62_val le' < M)%Z;
         ((2^62 * s62_val ld') mod M = (u * s62_val ld + v * s62_val le) mod M)%Z;
         ((2^62 * s62_val le') mod M = (q * s62_val ld + r * s62_val le) mod M)%Z)
   RETURN ()
   SEP (signed62_at sh ld' d; signed62_at sh le' e; trans_at sht u v q r t;
        modinfo_at shm M modinfo).

(** The limbs of f and g. *)
Definition fg_limbs_ok (l : list Z) : Prop := Forall (fun a => - 2^62 <= a < 2^62) l.

(** (f, g) := t (f, g) / 2^62, where the divisions are exact and the results fit in the limbs
    (without this the last limb of a result can be just outside of its range: 2^62, 2^62 + 1,
    -2^62 - 1 or -2^62 - 2). *)
Definition update_fg_62_spec :=
 DECLARE _secp256k1_modinv64_521_update_fg_62
 WITH f : val, g : val, t : val, sh : share, sht : share,
      lf : list Z, lg : list Z, u : Z, v : Z, q : Z, r : Z
 PRE [ tptr t_signed62, tptr t_signed62, tptr t_trans ]
   PROP (writable_share sh; readable_share sht; Zlength lf = 9; Zlength lg = 9;
         fg_limbs_ok lf; fg_limbs_ok lg; trans_ok u v q r;
         (2^62 | u * s62_val lf + v * s62_val lg); (2^62 | q * s62_val lf + r * s62_val lg);
         (- 2^62 * 2^(62 * 9) <= u * s62_val lf + v * s62_val lg < 2^62 * 2^(62 * 9))%Z;
         (- 2^62 * 2^(62 * 9) <= q * s62_val lf + r * s62_val lg < 2^62 * 2^(62 * 9))%Z)
   PARAMS (f; g; t)
   SEP (signed62_at sh lf f; signed62_at sh lg g; trans_at sht u v q r t)
 POST [ tvoid ]
   EX lf' : list Z, EX lg' : list Z,
   PROP (Zlength lf' = 9; Zlength lg' = 9; fg_limbs_ok lf'; fg_limbs_ok lg';
         Forall (fun a => 0 <= a < 2^62) (sublist 0 8 lf');
         Forall (fun a => 0 <= a < 2^62) (sublist 0 8 lg');
         (2^62 * s62_val lf' = u * s62_val lf + v * s62_val lg)%Z;
         (2^62 * s62_val lg' = q * s62_val lf + r * s62_val lg)%Z)
   RETURN ()
   SEP (signed62_at sh lf' f; signed62_at sh lg' g; trans_at sht u v q r t).

(** The same on the first [len] limbs; the other limbs are neither read nor written. *)
Definition update_fg_62_var_spec :=
 DECLARE _secp256k1_modinv64_521_update_fg_62_var
 WITH len : Z, f : val, g : val, t : val, sh : share, sht : share,
      lf : list Z, lg : list Z, u : Z, v : Z, q : Z, r : Z
 PRE [ tint, tptr t_signed62, tptr t_signed62, tptr t_trans ]
   PROP (writable_share sh; readable_share sht; 1 <= len <= 9; Zlength lf = 9; Zlength lg = 9;
         fg_limbs_ok (sublist 0 len lf); fg_limbs_ok (sublist 0 len lg); trans_ok u v q r;
         (2^62 | u * s62_val (sublist 0 len lf) + v * s62_val (sublist 0 len lg));
         (2^62 | q * s62_val (sublist 0 len lf) + r * s62_val (sublist 0 len lg));
         (- 2^62 * 2^(62 * len) <= u * s62_val (sublist 0 len lf) + v * s62_val (sublist 0 len lg)
          < 2^62 * 2^(62 * len))%Z;
         (- 2^62 * 2^(62 * len) <= q * s62_val (sublist 0 len lf) + r * s62_val (sublist 0 len lg)
          < 2^62 * 2^(62 * len))%Z)
   PARAMS (Vint (Int.repr len); f; g; t)
   SEP (signed62_at sh lf f; signed62_at sh lg g; trans_at sht u v q r t)
 POST [ tvoid ]
   EX lf' : list Z, EX lg' : list Z,
   PROP (Zlength lf' = 9; Zlength lg' = 9;
         fg_limbs_ok (sublist 0 len lf'); fg_limbs_ok (sublist 0 len lg');
         Forall (fun a => 0 <= a < 2^62) (sublist 0 (len - 1) lf');
         Forall (fun a => 0 <= a < 2^62) (sublist 0 (len - 1) lg');
         (2^62 * s62_val (sublist 0 len lf') =
          u * s62_val (sublist 0 len lf) + v * s62_val (sublist 0 len lg))%Z;
         (2^62 * s62_val (sublist 0 len lg') =
          q * s62_val (sublist 0 len lf) + r * s62_val (sublist 0 len lg))%Z;
         sublist len 9 lf' = sublist len 9 lf; sublist len 9 lg' = sublist len 9 lg)
   RETURN ()
   SEP (signed62_at sh lf' f; signed62_at sh lg' g; trans_at sht u v q r t).

(** r := r or -r (if [sign] is negative) modulo M, in [0, M), for r in (-2M, M). *)
Definition normalize_62_spec :=
 DECLARE _secp256k1_modinv64_521_normalize_62
 WITH r : val, modinfo : val, sh : share, shm : share, lr : list Z, sign : Z, M : Z
 PRE [ tptr t_signed62, tlong, tptr t_modinfo ]
   PROP (writable_share sh; readable_share shm; de_limbs_ok lr; is_i64 sign;
         3 <= M < 2^521; (- 2 * M < s62_val lr < M)%Z)
   PARAMS (r; u64 sign; modinfo)
   SEP (signed62_at sh lr r; modinfo_at shm M modinfo)
 POST [ tvoid ]
   EX lr' : list Z,
   PROP (Zlength lr' = 9; Forall (fun a => 0 <= a < 2^62) lr';
         s62_val lr' = (if sign <? 0 then - s62_val lr else s62_val lr) mod M)
   RETURN ()
   SEP (signed62_at sh lr' r; modinfo_at shm M modinfo).

Definition modinv_inner_specs : funspecs :=
  [ctz64_var_debruijn_spec; ctz64_var_spec; signed62_copy_spec; divsteps_62_var_spec;
   divsteps_61_spec; update_de_62_spec; update_fg_62_spec; update_fg_62_var_spec;
   normalize_62_spec].
