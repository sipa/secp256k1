From Coq Require Import String List ZArith.
From compcert Require Import Coqlib Integers Floats AST Ctypes Cop Clight Clightdefs.
Import Clightdefs.ClightNotations.
Local Open Scope Z_scope.
Local Open Scope string_scope.
Local Open Scope clight_scope.

Module Info.
  Definition version := "3.17".
  Definition build_number := "".
  Definition build_tag := "".
  Definition build_branch := "".
  Definition arch := "x86".
  Definition model := "64".
  Definition abi := "standard".
  Definition bitsize := 64.
  Definition big_endian := false.
  Definition source_file := "fe_ge.c".
  Definition normalized := true.
End Info.

Definition _M62 : ident := $"M62".
Definition ___builtin_ais_annot : ident := $"__builtin_ais_annot".
Definition ___builtin_annot : ident := $"__builtin_annot".
Definition ___builtin_annot_intval : ident := $"__builtin_annot_intval".
Definition ___builtin_bswap : ident := $"__builtin_bswap".
Definition ___builtin_bswap16 : ident := $"__builtin_bswap16".
Definition ___builtin_bswap32 : ident := $"__builtin_bswap32".
Definition ___builtin_bswap64 : ident := $"__builtin_bswap64".
Definition ___builtin_clz : ident := $"__builtin_clz".
Definition ___builtin_clzl : ident := $"__builtin_clzl".
Definition ___builtin_clzll : ident := $"__builtin_clzll".
Definition ___builtin_ctz : ident := $"__builtin_ctz".
Definition ___builtin_ctzl : ident := $"__builtin_ctzl".
Definition ___builtin_ctzll : ident := $"__builtin_ctzll".
Definition ___builtin_debug : ident := $"__builtin_debug".
Definition ___builtin_expect : ident := $"__builtin_expect".
Definition ___builtin_fabs : ident := $"__builtin_fabs".
Definition ___builtin_fabsf : ident := $"__builtin_fabsf".
Definition ___builtin_fmadd : ident := $"__builtin_fmadd".
Definition ___builtin_fmax : ident := $"__builtin_fmax".
Definition ___builtin_fmin : ident := $"__builtin_fmin".
Definition ___builtin_fmsub : ident := $"__builtin_fmsub".
Definition ___builtin_fnmadd : ident := $"__builtin_fnmadd".
Definition ___builtin_fnmsub : ident := $"__builtin_fnmsub".
Definition ___builtin_fsqrt : ident := $"__builtin_fsqrt".
Definition ___builtin_membar : ident := $"__builtin_membar".
Definition ___builtin_memcpy_aligned : ident := $"__builtin_memcpy_aligned".
Definition ___builtin_read16_reversed : ident := $"__builtin_read16_reversed".
Definition ___builtin_read32_reversed : ident := $"__builtin_read32_reversed".
Definition ___builtin_sel : ident := $"__builtin_sel".
Definition ___builtin_sqrt : ident := $"__builtin_sqrt".
Definition ___builtin_unreachable : ident := $"__builtin_unreachable".
Definition ___builtin_va_arg : ident := $"__builtin_va_arg".
Definition ___builtin_va_copy : ident := $"__builtin_va_copy".
Definition ___builtin_va_end : ident := $"__builtin_va_end".
Definition ___builtin_va_start : ident := $"__builtin_va_start".
Definition ___builtin_write16_reversed : ident := $"__builtin_write16_reversed".
Definition ___builtin_write32_reversed : ident := $"__builtin_write32_reversed".
Definition ___compcert_i64_dtos : ident := $"__compcert_i64_dtos".
Definition ___compcert_i64_dtou : ident := $"__compcert_i64_dtou".
Definition ___compcert_i64_sar : ident := $"__compcert_i64_sar".
Definition ___compcert_i64_sdiv : ident := $"__compcert_i64_sdiv".
Definition ___compcert_i64_shl : ident := $"__compcert_i64_shl".
Definition ___compcert_i64_shr : ident := $"__compcert_i64_shr".
Definition ___compcert_i64_smod : ident := $"__compcert_i64_smod".
Definition ___compcert_i64_smulh : ident := $"__compcert_i64_smulh".
Definition ___compcert_i64_stod : ident := $"__compcert_i64_stod".
Definition ___compcert_i64_stof : ident := $"__compcert_i64_stof".
Definition ___compcert_i64_udiv : ident := $"__compcert_i64_udiv".
Definition ___compcert_i64_umod : ident := $"__compcert_i64_umod".
Definition ___compcert_i64_umulh : ident := $"__compcert_i64_umulh".
Definition ___compcert_i64_utod : ident := $"__compcert_i64_utod".
Definition ___compcert_i64_utof : ident := $"__compcert_i64_utof".
Definition ___compcert_va_composite : ident := $"__compcert_va_composite".
Definition ___compcert_va_float64 : ident := $"__compcert_va_float64".
Definition ___compcert_va_int32 : ident := $"__compcert_va_int32".
Definition ___compcert_va_int64 : ident := $"__compcert_va_int64".
Definition _a : ident := $"a".
Definition _b : ident := $"b".
Definition _c1 : ident := $"c1".
Definition _c2 : ident := $"c2".
Definition _cd : ident := $"cd".
Definition _ce : ident := $"ce".
Definition _cf : ident := $"cf".
Definition _cg : ident := $"cg".
Definition _cond : ident := $"cond".
Definition _cond_negate : ident := $"cond_negate".
Definition _d : ident := $"d".
Definition _debruijn : ident := $"debruijn".
Definition _di : ident := $"di".
Definition _e : ident := $"e".
Definition _ei : ident := $"ei".
Definition _eta : ident := $"eta".
Definition _f : ident := $"f".
Definition _f0 : ident := $"f0".
Definition _fi : ident := $"fi".
Definition _fn : ident := $"fn".
Definition _g : ident := $"g".
Definition _g0 : ident := $"g0".
Definition _gi : ident := $"gi".
Definition _gn : ident := $"gn".
Definition _hh : ident := $"hh".
Definition _hi : ident := $"hi".
Definition _hl : ident := $"hl".
Definition _i : ident := $"i".
Definition _j : ident := $"j".
Definition _len : ident := $"len".
Definition _lh : ident := $"lh".
Definition _limit : ident := $"limit".
Definition _ll : ident := $"ll".
Definition _lo : ident := $"lo".
Definition _m : ident := $"m".
Definition _main : ident := $"main".
Definition _mask1 : ident := $"mask1".
Definition _mask2 : ident := $"mask2".
Definition _md : ident := $"md".
Definition _me : ident := $"me".
Definition _mid34 : ident := $"mid34".
Definition _modinfo : ident := $"modinfo".
Definition _modulus : ident := $"modulus".
Definition _modulus_inv62 : ident := $"modulus_inv62".
Definition _n : ident := $"n".
Definition _q : ident := $"q".
Definition _r : ident := $"r".
Definition _sd : ident := $"sd".
Definition _se : ident := $"se".
Definition _secp256k1_ctz64_var : ident := $"secp256k1_ctz64_var".
Definition _secp256k1_ctz64_var_debruijn : ident := $"secp256k1_ctz64_var_debruijn".
Definition _secp256k1_i128_accum_mul : ident := $"secp256k1_i128_accum_mul".
Definition _secp256k1_i128_mul : ident := $"secp256k1_i128_mul".
Definition _secp256k1_i128_rshift : ident := $"secp256k1_i128_rshift".
Definition _secp256k1_i128_to_i64 : ident := $"secp256k1_i128_to_i64".
Definition _secp256k1_i128_to_u64 : ident := $"secp256k1_i128_to_u64".
Definition _secp256k1_modinv64_521 : ident := $"secp256k1_modinv64_521".
Definition _secp256k1_modinv64_521_divsteps_61 : ident := $"secp256k1_modinv64_521_divsteps_61".
Definition _secp256k1_modinv64_521_modinfo : ident := $"secp256k1_modinv64_521_modinfo".
Definition _secp256k1_modinv64_521_normalize_62 : ident := $"secp256k1_modinv64_521_normalize_62".
Definition _secp256k1_modinv64_521_signed62 : ident := $"secp256k1_modinv64_521_signed62".
Definition _secp256k1_modinv64_521_signed62_copy : ident := $"secp256k1_modinv64_521_signed62_copy".
Definition _secp256k1_modinv64_521_update_de_62 : ident := $"secp256k1_modinv64_521_update_de_62".
Definition _secp256k1_modinv64_521_update_fg_62 : ident := $"secp256k1_modinv64_521_update_fg_62".
Definition _secp256k1_modinv64_521_update_fg_62_var : ident := $"secp256k1_modinv64_521_update_fg_62_var".
Definition _secp256k1_modinv64_521_var : ident := $"secp256k1_modinv64_521_var".
Definition _secp256k1_modinv64_divsteps_62_var : ident := $"secp256k1_modinv64_divsteps_62_var".
Definition _secp256k1_modinv64_trans2x2 : ident := $"secp256k1_modinv64_trans2x2".
Definition _secp256k1_mul128 : ident := $"secp256k1_mul128".
Definition _secp256k1_uint128 : ident := $"secp256k1_uint128".
Definition _secp521r1_verif_roots : ident := $"secp521r1_verif_roots".
Definition _sign : ident := $"sign".
Definition _t : ident := $"t".
Definition _tmp : ident := $"tmp".
Definition _u : ident := $"u".
Definition _v : ident := $"v".
Definition _vcond_add : ident := $"vcond_add".
Definition _vcond_negate : ident := $"vcond_negate".
Definition _w : ident := $"w".
Definition _x : ident := $"x".
Definition _y : ident := $"y".
Definition _z : ident := $"z".
Definition _zeros : ident := $"zeros".
Definition _zeta : ident := $"zeta".
Definition _t'1 : ident := 128%positive.
Definition _t'10 : ident := 137%positive.
Definition _t'11 : ident := 138%positive.
Definition _t'12 : ident := 139%positive.
Definition _t'13 : ident := 140%positive.
Definition _t'14 : ident := 141%positive.
Definition _t'15 : ident := 142%positive.
Definition _t'16 : ident := 143%positive.
Definition _t'17 : ident := 144%positive.
Definition _t'18 : ident := 145%positive.
Definition _t'19 : ident := 146%positive.
Definition _t'2 : ident := 129%positive.
Definition _t'3 : ident := 130%positive.
Definition _t'4 : ident := 131%positive.
Definition _t'5 : ident := 132%positive.
Definition _t'6 : ident := 133%positive.
Definition _t'7 : ident := 134%positive.
Definition _t'8 : ident := 135%positive.
Definition _t'9 : ident := 136%positive.

Definition v_debruijn := {|
  gvar_info := (tarray tuchar 64);
  gvar_init := (Init_int8 (Int.repr 0) :: Init_int8 (Int.repr 1) ::
                Init_int8 (Int.repr 2) :: Init_int8 (Int.repr 53) ::
                Init_int8 (Int.repr 3) :: Init_int8 (Int.repr 7) ::
                Init_int8 (Int.repr 54) :: Init_int8 (Int.repr 27) ::
                Init_int8 (Int.repr 4) :: Init_int8 (Int.repr 38) ::
                Init_int8 (Int.repr 41) :: Init_int8 (Int.repr 8) ::
                Init_int8 (Int.repr 34) :: Init_int8 (Int.repr 55) ::
                Init_int8 (Int.repr 48) :: Init_int8 (Int.repr 28) ::
                Init_int8 (Int.repr 62) :: Init_int8 (Int.repr 5) ::
                Init_int8 (Int.repr 39) :: Init_int8 (Int.repr 46) ::
                Init_int8 (Int.repr 44) :: Init_int8 (Int.repr 42) ::
                Init_int8 (Int.repr 22) :: Init_int8 (Int.repr 9) ::
                Init_int8 (Int.repr 24) :: Init_int8 (Int.repr 35) ::
                Init_int8 (Int.repr 59) :: Init_int8 (Int.repr 56) ::
                Init_int8 (Int.repr 49) :: Init_int8 (Int.repr 18) ::
                Init_int8 (Int.repr 29) :: Init_int8 (Int.repr 11) ::
                Init_int8 (Int.repr 63) :: Init_int8 (Int.repr 52) ::
                Init_int8 (Int.repr 6) :: Init_int8 (Int.repr 26) ::
                Init_int8 (Int.repr 37) :: Init_int8 (Int.repr 40) ::
                Init_int8 (Int.repr 33) :: Init_int8 (Int.repr 47) ::
                Init_int8 (Int.repr 61) :: Init_int8 (Int.repr 45) ::
                Init_int8 (Int.repr 43) :: Init_int8 (Int.repr 21) ::
                Init_int8 (Int.repr 23) :: Init_int8 (Int.repr 58) ::
                Init_int8 (Int.repr 17) :: Init_int8 (Int.repr 10) ::
                Init_int8 (Int.repr 51) :: Init_int8 (Int.repr 25) ::
                Init_int8 (Int.repr 36) :: Init_int8 (Int.repr 32) ::
                Init_int8 (Int.repr 60) :: Init_int8 (Int.repr 20) ::
                Init_int8 (Int.repr 57) :: Init_int8 (Int.repr 16) ::
                Init_int8 (Int.repr 50) :: Init_int8 (Int.repr 31) ::
                Init_int8 (Int.repr 19) :: Init_int8 (Int.repr 15) ::
                Init_int8 (Int.repr 30) :: Init_int8 (Int.repr 14) ::
                Init_int8 (Int.repr 13) :: Init_int8 (Int.repr 12) :: nil);
  gvar_readonly := true;
  gvar_volatile := false
|}.

Definition f_secp256k1_ctz64_var_debruijn := {|
  fn_return := tint;
  fn_callconv := cc_default;
  fn_params := ((_x, tulong) :: nil);
  fn_vars := nil;
  fn_temps := ((_t'1, tuchar) :: nil);
  fn_body :=
(Ssequence
  (Sset _t'1
    (Ederef
      (Ebinop Oadd (Evar _debruijn (tarray tuchar 64))
        (Ebinop Oshr
          (Ecast
            (Ebinop Omul
              (Ebinop Oand (Etempvar _x tulong)
                (Eunop Oneg (Etempvar _x tulong) tulong) tulong)
              (Econst_long (Int64.repr 157587932685088877) tulong) tulong)
            tulong) (Econst_int (Int.repr 58) tint) tulong) (tptr tuchar))
      tuchar))
  (Sreturn (Some (Etempvar _t'1 tuchar))))
|}.

Definition f_secp256k1_ctz64_var := {|
  fn_return := tint;
  fn_callconv := cc_default;
  fn_params := ((_x, tulong) :: nil);
  fn_vars := nil;
  fn_temps := ((_t'1, tint) :: nil);
  fn_body :=
(Ssequence
  (Scall (Some _t'1)
    (Evar _secp256k1_ctz64_var_debruijn (Tfunction (tulong :: nil) tint
                                          cc_default))
    ((Etempvar _x tulong) :: nil))
  (Sreturn (Some (Etempvar _t'1 tint))))
|}.

Definition f_secp256k1_mul128 := {|
  fn_return := tlong;
  fn_callconv := cc_default;
  fn_params := ((_a, tlong) :: (_b, tlong) :: (_hi, (tptr tlong)) :: nil);
  fn_vars := nil;
  fn_temps := ((_ll, tulong) :: (_lh, tlong) :: (_hl, tlong) ::
               (_hh, tlong) :: (_mid34, tulong) :: nil);
  fn_body :=
(Ssequence
  (Sset _ll
    (Ebinop Omul (Ecast (Ecast (Etempvar _a tlong) tuint) tulong)
      (Ecast (Etempvar _b tlong) tuint) tulong))
  (Ssequence
    (Sset _lh
      (Ebinop Omul (Ecast (Etempvar _a tlong) tuint)
        (Ebinop Oshr (Etempvar _b tlong) (Econst_int (Int.repr 32) tint)
          tlong) tlong))
    (Ssequence
      (Sset _hl
        (Ebinop Omul
          (Ebinop Oshr (Etempvar _a tlong) (Econst_int (Int.repr 32) tint)
            tlong) (Ecast (Etempvar _b tlong) tuint) tlong))
      (Ssequence
        (Sset _hh
          (Ebinop Omul
            (Ebinop Oshr (Etempvar _a tlong) (Econst_int (Int.repr 32) tint)
              tlong)
            (Ebinop Oshr (Etempvar _b tlong) (Econst_int (Int.repr 32) tint)
              tlong) tlong))
        (Ssequence
          (Sset _mid34
            (Ebinop Oadd
              (Ebinop Oadd
                (Ebinop Oshr (Etempvar _ll tulong)
                  (Econst_int (Int.repr 32) tint) tulong)
                (Ecast (Etempvar _lh tlong) tuint) tulong)
              (Ecast (Etempvar _hl tlong) tuint) tulong))
          (Ssequence
            (Sassign (Ederef (Etempvar _hi (tptr tlong)) tlong)
              (Ebinop Oadd
                (Ebinop Oadd
                  (Ebinop Oadd (Etempvar _hh tlong)
                    (Ebinop Oshr (Etempvar _lh tlong)
                      (Econst_int (Int.repr 32) tint) tlong) tlong)
                  (Ebinop Oshr (Etempvar _hl tlong)
                    (Econst_int (Int.repr 32) tint) tlong) tlong)
                (Ebinop Oshr (Etempvar _mid34 tulong)
                  (Econst_int (Int.repr 32) tint) tulong) tulong))
            (Sreturn (Some (Ebinop Oadd
                             (Ebinop Oshl (Etempvar _mid34 tulong)
                               (Econst_int (Int.repr 32) tint) tulong)
                             (Ecast (Etempvar _ll tulong) tuint) tulong)))))))))
|}.

Definition f_secp256k1_i128_mul := {|
  fn_return := tvoid;
  fn_callconv := cc_default;
  fn_params := ((_r, (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                (_a, tlong) :: (_b, tlong) :: nil);
  fn_vars := ((_hi, tlong) :: nil);
  fn_temps := ((_t'1, tlong) :: (_t'2, tlong) :: nil);
  fn_body :=
(Ssequence
  (Ssequence
    (Scall (Some _t'1)
      (Evar _secp256k1_mul128 (Tfunction
                                (tlong :: tlong :: (tptr tlong) :: nil) tlong
                                cc_default))
      ((Etempvar _a tlong) :: (Etempvar _b tlong) ::
       (Eaddrof (Evar _hi tlong) (tptr tlong)) :: nil))
    (Sassign
      (Efield
        (Ederef (Etempvar _r (tptr (Tstruct _secp256k1_uint128 noattr)))
          (Tstruct _secp256k1_uint128 noattr)) _lo tulong)
      (Ecast (Etempvar _t'1 tlong) tulong)))
  (Ssequence
    (Sset _t'2 (Evar _hi tlong))
    (Sassign
      (Efield
        (Ederef (Etempvar _r (tptr (Tstruct _secp256k1_uint128 noattr)))
          (Tstruct _secp256k1_uint128 noattr)) _hi tulong)
      (Ecast (Etempvar _t'2 tlong) tulong))))
|}.

Definition f_secp256k1_i128_accum_mul := {|
  fn_return := tvoid;
  fn_callconv := cc_default;
  fn_params := ((_r, (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                (_a, tlong) :: (_b, tlong) :: nil);
  fn_vars := ((_hi, tlong) :: nil);
  fn_temps := ((_lo, tulong) :: (_t'1, tlong) :: (_t'6, tulong) ::
               (_t'5, tulong) :: (_t'4, tlong) :: (_t'3, tlong) ::
               (_t'2, tulong) :: nil);
  fn_body :=
(Ssequence
  (Ssequence
    (Scall (Some _t'1)
      (Evar _secp256k1_mul128 (Tfunction
                                (tlong :: tlong :: (tptr tlong) :: nil) tlong
                                cc_default))
      ((Etempvar _a tlong) :: (Etempvar _b tlong) ::
       (Eaddrof (Evar _hi tlong) (tptr tlong)) :: nil))
    (Sset _lo (Ecast (Etempvar _t'1 tlong) tulong)))
  (Ssequence
    (Ssequence
      (Sset _t'6
        (Efield
          (Ederef (Etempvar _r (tptr (Tstruct _secp256k1_uint128 noattr)))
            (Tstruct _secp256k1_uint128 noattr)) _lo tulong))
      (Sassign
        (Efield
          (Ederef (Etempvar _r (tptr (Tstruct _secp256k1_uint128 noattr)))
            (Tstruct _secp256k1_uint128 noattr)) _lo tulong)
        (Ebinop Oadd (Etempvar _t'6 tulong) (Etempvar _lo tulong) tulong)))
    (Ssequence
      (Ssequence
        (Sset _t'4 (Evar _hi tlong))
        (Ssequence
          (Sset _t'5
            (Efield
              (Ederef
                (Etempvar _r (tptr (Tstruct _secp256k1_uint128 noattr)))
                (Tstruct _secp256k1_uint128 noattr)) _lo tulong))
          (Sassign (Evar _hi tlong)
            (Ebinop Oadd (Etempvar _t'4 tlong)
              (Ebinop Olt (Etempvar _t'5 tulong) (Etempvar _lo tulong) tint)
              tlong))))
      (Ssequence
        (Sset _t'2
          (Efield
            (Ederef (Etempvar _r (tptr (Tstruct _secp256k1_uint128 noattr)))
              (Tstruct _secp256k1_uint128 noattr)) _hi tulong))
        (Ssequence
          (Sset _t'3 (Evar _hi tlong))
          (Sassign
            (Efield
              (Ederef
                (Etempvar _r (tptr (Tstruct _secp256k1_uint128 noattr)))
                (Tstruct _secp256k1_uint128 noattr)) _hi tulong)
            (Ebinop Oadd (Etempvar _t'2 tulong) (Etempvar _t'3 tlong) tulong)))))))
|}.

Definition f_secp256k1_i128_rshift := {|
  fn_return := tvoid;
  fn_callconv := cc_default;
  fn_params := ((_r, (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                (_n, tuint) :: nil);
  fn_vars := nil;
  fn_temps := ((_t'5, tulong) :: (_t'4, tulong) :: (_t'3, tulong) ::
               (_t'2, tulong) :: (_t'1, tulong) :: nil);
  fn_body :=
(Sifthenelse (Ebinop Oge (Etempvar _n tuint) (Econst_int (Int.repr 64) tint)
               tint)
  (Ssequence
    (Ssequence
      (Sset _t'5
        (Efield
          (Ederef (Etempvar _r (tptr (Tstruct _secp256k1_uint128 noattr)))
            (Tstruct _secp256k1_uint128 noattr)) _hi tulong))
      (Sassign
        (Efield
          (Ederef (Etempvar _r (tptr (Tstruct _secp256k1_uint128 noattr)))
            (Tstruct _secp256k1_uint128 noattr)) _lo tulong)
        (Ecast
          (Ebinop Oshr (Ecast (Etempvar _t'5 tulong) tlong)
            (Ebinop Osub (Etempvar _n tuint) (Econst_int (Int.repr 64) tint)
              tuint) tlong) tulong)))
    (Ssequence
      (Sset _t'4
        (Efield
          (Ederef (Etempvar _r (tptr (Tstruct _secp256k1_uint128 noattr)))
            (Tstruct _secp256k1_uint128 noattr)) _hi tulong))
      (Sassign
        (Efield
          (Ederef (Etempvar _r (tptr (Tstruct _secp256k1_uint128 noattr)))
            (Tstruct _secp256k1_uint128 noattr)) _hi tulong)
        (Ecast
          (Ebinop Oshr (Ecast (Etempvar _t'4 tulong) tlong)
            (Econst_int (Int.repr 63) tint) tlong) tulong))))
  (Sifthenelse (Ebinop Ogt (Etempvar _n tuint) (Econst_int (Int.repr 0) tint)
                 tint)
    (Ssequence
      (Ssequence
        (Sset _t'2
          (Efield
            (Ederef (Etempvar _r (tptr (Tstruct _secp256k1_uint128 noattr)))
              (Tstruct _secp256k1_uint128 noattr)) _hi tulong))
        (Ssequence
          (Sset _t'3
            (Efield
              (Ederef
                (Etempvar _r (tptr (Tstruct _secp256k1_uint128 noattr)))
                (Tstruct _secp256k1_uint128 noattr)) _lo tulong))
          (Sassign
            (Efield
              (Ederef
                (Etempvar _r (tptr (Tstruct _secp256k1_uint128 noattr)))
                (Tstruct _secp256k1_uint128 noattr)) _lo tulong)
            (Ebinop Oor
              (Ebinop Oshl
                (Ebinop Omul (Econst_int (Int.repr 1) tuint)
                  (Etempvar _t'2 tulong) tulong)
                (Ebinop Osub (Econst_int (Int.repr 64) tint)
                  (Etempvar _n tuint) tuint) tulong)
              (Ebinop Oshr (Etempvar _t'3 tulong) (Etempvar _n tuint) tulong)
              tulong))))
      (Ssequence
        (Sset _t'1
          (Efield
            (Ederef (Etempvar _r (tptr (Tstruct _secp256k1_uint128 noattr)))
              (Tstruct _secp256k1_uint128 noattr)) _hi tulong))
        (Sassign
          (Efield
            (Ederef (Etempvar _r (tptr (Tstruct _secp256k1_uint128 noattr)))
              (Tstruct _secp256k1_uint128 noattr)) _hi tulong)
          (Ecast
            (Ebinop Oshr (Ecast (Etempvar _t'1 tulong) tlong)
              (Etempvar _n tuint) tlong) tulong))))
    Sskip))
|}.

Definition f_secp256k1_i128_to_u64 := {|
  fn_return := tulong;
  fn_callconv := cc_default;
  fn_params := ((_a, (tptr (Tstruct _secp256k1_uint128 noattr))) :: nil);
  fn_vars := nil;
  fn_temps := ((_t'1, tulong) :: nil);
  fn_body :=
(Ssequence
  (Sset _t'1
    (Efield
      (Ederef (Etempvar _a (tptr (Tstruct _secp256k1_uint128 noattr)))
        (Tstruct _secp256k1_uint128 noattr)) _lo tulong))
  (Sreturn (Some (Etempvar _t'1 tulong))))
|}.

Definition f_secp256k1_i128_to_i64 := {|
  fn_return := tlong;
  fn_callconv := cc_default;
  fn_params := ((_a, (tptr (Tstruct _secp256k1_uint128 noattr))) :: nil);
  fn_vars := nil;
  fn_temps := ((_t'1, tulong) :: nil);
  fn_body :=
(Ssequence
  (Scall (Some _t'1)
    (Evar _secp256k1_i128_to_u64 (Tfunction
                                   ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                    nil) tulong cc_default))
    ((Etempvar _a (tptr (Tstruct _secp256k1_uint128 noattr))) :: nil))
  (Sreturn (Some (Ecast (Etempvar _t'1 tulong) tlong))))
|}.

Definition f_secp256k1_modinv64_divsteps_62_var := {|
  fn_return := tlong;
  fn_callconv := cc_default;
  fn_params := ((_eta, tlong) :: (_f0, tulong) :: (_g0, tulong) ::
                (_t, (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr))) ::
                nil);
  fn_vars := nil;
  fn_temps := ((_u, tulong) :: (_v, tulong) :: (_q, tulong) ::
               (_r, tulong) :: (_f, tulong) :: (_g, tulong) ::
               (_m, tulong) :: (_w, tuint) :: (_i, tint) :: (_limit, tint) ::
               (_zeros, tint) :: (_tmp, tulong) :: (_t'3, tint) ::
               (_t'2, tint) :: (_t'1, tint) :: nil);
  fn_body :=
(Ssequence
  (Sset _u (Ecast (Econst_int (Int.repr 1) tint) tulong))
  (Ssequence
    (Sset _v (Ecast (Econst_int (Int.repr 0) tint) tulong))
    (Ssequence
      (Sset _q (Ecast (Econst_int (Int.repr 0) tint) tulong))
      (Ssequence
        (Sset _r (Ecast (Econst_int (Int.repr 1) tint) tulong))
        (Ssequence
          (Sset _f (Etempvar _f0 tulong))
          (Ssequence
            (Sset _g (Etempvar _g0 tulong))
            (Ssequence
              (Sset _i (Econst_int (Int.repr 62) tint))
              (Ssequence
                (Sloop
                  (Ssequence
                    Sskip
                    (Ssequence
                      (Ssequence
                        (Scall (Some _t'1)
                          (Evar _secp256k1_ctz64_var (Tfunction
                                                       (tulong :: nil) tint
                                                       cc_default))
                          ((Ebinop Oor (Etempvar _g tulong)
                             (Ebinop Oshl
                               (Econst_long (Int64.repr (-1)) tulong)
                               (Etempvar _i tint) tulong) tulong) :: nil))
                        (Sset _zeros (Etempvar _t'1 tint)))
                      (Ssequence
                        (Sset _g
                          (Ebinop Oshr (Etempvar _g tulong)
                            (Etempvar _zeros tint) tulong))
                        (Ssequence
                          (Sset _u
                            (Ebinop Oshl (Etempvar _u tulong)
                              (Etempvar _zeros tint) tulong))
                          (Ssequence
                            (Sset _v
                              (Ebinop Oshl (Etempvar _v tulong)
                                (Etempvar _zeros tint) tulong))
                            (Ssequence
                              (Sset _eta
                                (Ebinop Osub (Etempvar _eta tlong)
                                  (Etempvar _zeros tint) tlong))
                              (Ssequence
                                (Sset _i
                                  (Ebinop Osub (Etempvar _i tint)
                                    (Etempvar _zeros tint) tint))
                                (Ssequence
                                  (Sifthenelse (Ebinop Oeq (Etempvar _i tint)
                                                 (Econst_int (Int.repr 0) tint)
                                                 tint)
                                    Sbreak
                                    Sskip)
                                  (Ssequence
                                    (Sifthenelse (Ebinop Olt
                                                   (Etempvar _eta tlong)
                                                   (Econst_int (Int.repr 0) tint)
                                                   tint)
                                      (Ssequence
                                        (Sset _eta
                                          (Eunop Oneg (Etempvar _eta tlong)
                                            tlong))
                                        (Ssequence
                                          (Sset _tmp (Etempvar _f tulong))
                                          (Ssequence
                                            (Sset _f (Etempvar _g tulong))
                                            (Ssequence
                                              (Sset _g
                                                (Eunop Oneg
                                                  (Etempvar _tmp tulong)
                                                  tulong))
                                              (Ssequence
                                                (Sset _tmp
                                                  (Etempvar _u tulong))
                                                (Ssequence
                                                  (Sset _u
                                                    (Etempvar _q tulong))
                                                  (Ssequence
                                                    (Sset _q
                                                      (Eunop Oneg
                                                        (Etempvar _tmp tulong)
                                                        tulong))
                                                    (Ssequence
                                                      (Sset _tmp
                                                        (Etempvar _v tulong))
                                                      (Ssequence
                                                        (Sset _v
                                                          (Etempvar _r tulong))
                                                        (Ssequence
                                                          (Sset _r
                                                            (Eunop Oneg
                                                              (Etempvar _tmp tulong)
                                                              tulong))
                                                          (Ssequence
                                                            (Ssequence
                                                              (Sifthenelse 
                                                                (Ebinop Ogt
                                                                  (Ebinop Oadd
                                                                    (Ecast
                                                                    (Etempvar _eta tlong)
                                                                    tint)
                                                                    (Econst_int (Int.repr 1) tint)
                                                                    tint)
                                                                  (Etempvar _i tint)
                                                                  tint)
                                                                (Sset _t'2
                                                                  (Ecast
                                                                    (Etempvar _i tint)
                                                                    tint))
                                                                (Sset _t'2
                                                                  (Ecast
                                                                    (Ebinop Oadd
                                                                    (Ecast
                                                                    (Etempvar _eta tlong)
                                                                    tint)
                                                                    (Econst_int (Int.repr 1) tint)
                                                                    tint)
                                                                    tint)))
                                                              (Sset _limit
                                                                (Etempvar _t'2 tint)))
                                                            (Ssequence
                                                              (Sset _m
                                                                (Ebinop Oand
                                                                  (Ebinop Oshr
                                                                    (Econst_long (Int64.repr (-1)) tulong)
                                                                    (Ebinop Osub
                                                                    (Econst_int (Int.repr 64) tint)
                                                                    (Etempvar _limit tint)
                                                                    tint)
                                                                    tulong)
                                                                  (Econst_int (Int.repr 63) tuint)
                                                                  tulong))
                                                              (Sset _w
                                                                (Ecast
                                                                  (Ebinop Oand
                                                                    (Ebinop Omul
                                                                    (Ebinop Omul
                                                                    (Etempvar _f tulong)
                                                                    (Etempvar _g tulong)
                                                                    tulong)
                                                                    (Ebinop Osub
                                                                    (Ebinop Omul
                                                                    (Etempvar _f tulong)
                                                                    (Etempvar _f tulong)
                                                                    tulong)
                                                                    (Econst_int (Int.repr 2) tint)
                                                                    tulong)
                                                                    tulong)
                                                                    (Etempvar _m tulong)
                                                                    tulong)
                                                                  tuint))))))))))))))
                                      (Ssequence
                                        (Ssequence
                                          (Sifthenelse (Ebinop Ogt
                                                         (Ebinop Oadd
                                                           (Ecast
                                                             (Etempvar _eta tlong)
                                                             tint)
                                                           (Econst_int (Int.repr 1) tint)
                                                           tint)
                                                         (Etempvar _i tint)
                                                         tint)
                                            (Sset _t'3
                                              (Ecast (Etempvar _i tint) tint))
                                            (Sset _t'3
                                              (Ecast
                                                (Ebinop Oadd
                                                  (Ecast
                                                    (Etempvar _eta tlong)
                                                    tint)
                                                  (Econst_int (Int.repr 1) tint)
                                                  tint) tint)))
                                          (Sset _limit (Etempvar _t'3 tint)))
                                        (Ssequence
                                          (Sset _m
                                            (Ebinop Oand
                                              (Ebinop Oshr
                                                (Econst_long (Int64.repr (-1)) tulong)
                                                (Ebinop Osub
                                                  (Econst_int (Int.repr 64) tint)
                                                  (Etempvar _limit tint)
                                                  tint) tulong)
                                              (Econst_int (Int.repr 15) tuint)
                                              tulong))
                                          (Ssequence
                                            (Sset _w
                                              (Ecast
                                                (Ebinop Oadd
                                                  (Etempvar _f tulong)
                                                  (Ebinop Oshl
                                                    (Ebinop Oand
                                                      (Ebinop Oadd
                                                        (Etempvar _f tulong)
                                                        (Econst_int (Int.repr 1) tint)
                                                        tulong)
                                                      (Econst_int (Int.repr 4) tint)
                                                      tulong)
                                                    (Econst_int (Int.repr 1) tint)
                                                    tulong) tulong) tuint))
                                            (Sset _w
                                              (Ecast
                                                (Ebinop Oand
                                                  (Ebinop Omul
                                                    (Eunop Oneg
                                                      (Etempvar _w tuint)
                                                      tuint)
                                                    (Etempvar _g tulong)
                                                    tulong)
                                                  (Etempvar _m tulong)
                                                  tulong) tuint))))))
                                    (Ssequence
                                      (Sset _g
                                        (Ebinop Oadd (Etempvar _g tulong)
                                          (Ebinop Omul (Etempvar _f tulong)
                                            (Etempvar _w tuint) tulong)
                                          tulong))
                                      (Ssequence
                                        (Sset _q
                                          (Ebinop Oadd (Etempvar _q tulong)
                                            (Ebinop Omul (Etempvar _u tulong)
                                              (Etempvar _w tuint) tulong)
                                            tulong))
                                        (Sset _r
                                          (Ebinop Oadd (Etempvar _r tulong)
                                            (Ebinop Omul (Etempvar _v tulong)
                                              (Etempvar _w tuint) tulong)
                                            tulong)))))))))))))
                  Sskip)
                (Ssequence
                  (Sassign
                    (Efield
                      (Ederef
                        (Etempvar _t (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)))
                        (Tstruct _secp256k1_modinv64_trans2x2 noattr)) _u
                      tlong) (Ecast (Etempvar _u tulong) tlong))
                  (Ssequence
                    (Sassign
                      (Efield
                        (Ederef
                          (Etempvar _t (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)))
                          (Tstruct _secp256k1_modinv64_trans2x2 noattr)) _v
                        tlong) (Ecast (Etempvar _v tulong) tlong))
                    (Ssequence
                      (Sassign
                        (Efield
                          (Ederef
                            (Etempvar _t (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)))
                            (Tstruct _secp256k1_modinv64_trans2x2 noattr)) _q
                          tlong) (Ecast (Etempvar _q tulong) tlong))
                      (Ssequence
                        (Sassign
                          (Efield
                            (Ederef
                              (Etempvar _t (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)))
                              (Tstruct _secp256k1_modinv64_trans2x2 noattr))
                            _r tlong) (Ecast (Etempvar _r tulong) tlong))
                        (Sreturn (Some (Etempvar _eta tlong)))))))))))))))
|}.

Definition f_secp256k1_modinv64_521_signed62_copy := {|
  fn_return := tvoid;
  fn_callconv := cc_default;
  fn_params := ((_r,
                 (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                (_a,
                 (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                nil);
  fn_vars := nil;
  fn_temps := ((_t'9, tlong) :: (_t'8, tlong) :: (_t'7, tlong) ::
               (_t'6, tlong) :: (_t'5, tlong) :: (_t'4, tlong) ::
               (_t'3, tlong) :: (_t'2, tlong) :: (_t'1, tlong) :: nil);
  fn_body :=
(Ssequence
  (Ssequence
    (Sset _t'9
      (Ederef
        (Ebinop Oadd
          (Efield
            (Ederef
              (Etempvar _a (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
              (Tstruct _secp256k1_modinv64_521_signed62 noattr)) _v
            (tarray tlong 9)) (Econst_int (Int.repr 0) tint) (tptr tlong))
        tlong))
    (Sassign
      (Ederef
        (Ebinop Oadd
          (Efield
            (Ederef
              (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
              (Tstruct _secp256k1_modinv64_521_signed62 noattr)) _v
            (tarray tlong 9)) (Econst_int (Int.repr 0) tint) (tptr tlong))
        tlong) (Etempvar _t'9 tlong)))
  (Ssequence
    (Ssequence
      (Sset _t'8
        (Ederef
          (Ebinop Oadd
            (Efield
              (Ederef
                (Etempvar _a (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                (Tstruct _secp256k1_modinv64_521_signed62 noattr)) _v
              (tarray tlong 9)) (Econst_int (Int.repr 1) tint) (tptr tlong))
          tlong))
      (Sassign
        (Ederef
          (Ebinop Oadd
            (Efield
              (Ederef
                (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                (Tstruct _secp256k1_modinv64_521_signed62 noattr)) _v
              (tarray tlong 9)) (Econst_int (Int.repr 1) tint) (tptr tlong))
          tlong) (Etempvar _t'8 tlong)))
    (Ssequence
      (Ssequence
        (Sset _t'7
          (Ederef
            (Ebinop Oadd
              (Efield
                (Ederef
                  (Etempvar _a (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                  (Tstruct _secp256k1_modinv64_521_signed62 noattr)) _v
                (tarray tlong 9)) (Econst_int (Int.repr 2) tint)
              (tptr tlong)) tlong))
        (Sassign
          (Ederef
            (Ebinop Oadd
              (Efield
                (Ederef
                  (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                  (Tstruct _secp256k1_modinv64_521_signed62 noattr)) _v
                (tarray tlong 9)) (Econst_int (Int.repr 2) tint)
              (tptr tlong)) tlong) (Etempvar _t'7 tlong)))
      (Ssequence
        (Ssequence
          (Sset _t'6
            (Ederef
              (Ebinop Oadd
                (Efield
                  (Ederef
                    (Etempvar _a (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                    (Tstruct _secp256k1_modinv64_521_signed62 noattr)) _v
                  (tarray tlong 9)) (Econst_int (Int.repr 3) tint)
                (tptr tlong)) tlong))
          (Sassign
            (Ederef
              (Ebinop Oadd
                (Efield
                  (Ederef
                    (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                    (Tstruct _secp256k1_modinv64_521_signed62 noattr)) _v
                  (tarray tlong 9)) (Econst_int (Int.repr 3) tint)
                (tptr tlong)) tlong) (Etempvar _t'6 tlong)))
        (Ssequence
          (Ssequence
            (Sset _t'5
              (Ederef
                (Ebinop Oadd
                  (Efield
                    (Ederef
                      (Etempvar _a (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                      (Tstruct _secp256k1_modinv64_521_signed62 noattr)) _v
                    (tarray tlong 9)) (Econst_int (Int.repr 4) tint)
                  (tptr tlong)) tlong))
            (Sassign
              (Ederef
                (Ebinop Oadd
                  (Efield
                    (Ederef
                      (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                      (Tstruct _secp256k1_modinv64_521_signed62 noattr)) _v
                    (tarray tlong 9)) (Econst_int (Int.repr 4) tint)
                  (tptr tlong)) tlong) (Etempvar _t'5 tlong)))
          (Ssequence
            (Ssequence
              (Sset _t'4
                (Ederef
                  (Ebinop Oadd
                    (Efield
                      (Ederef
                        (Etempvar _a (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                        (Tstruct _secp256k1_modinv64_521_signed62 noattr)) _v
                      (tarray tlong 9)) (Econst_int (Int.repr 5) tint)
                    (tptr tlong)) tlong))
              (Sassign
                (Ederef
                  (Ebinop Oadd
                    (Efield
                      (Ederef
                        (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                        (Tstruct _secp256k1_modinv64_521_signed62 noattr)) _v
                      (tarray tlong 9)) (Econst_int (Int.repr 5) tint)
                    (tptr tlong)) tlong) (Etempvar _t'4 tlong)))
            (Ssequence
              (Ssequence
                (Sset _t'3
                  (Ederef
                    (Ebinop Oadd
                      (Efield
                        (Ederef
                          (Etempvar _a (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                          (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                        _v (tarray tlong 9)) (Econst_int (Int.repr 6) tint)
                      (tptr tlong)) tlong))
                (Sassign
                  (Ederef
                    (Ebinop Oadd
                      (Efield
                        (Ederef
                          (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                          (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                        _v (tarray tlong 9)) (Econst_int (Int.repr 6) tint)
                      (tptr tlong)) tlong) (Etempvar _t'3 tlong)))
              (Ssequence
                (Ssequence
                  (Sset _t'2
                    (Ederef
                      (Ebinop Oadd
                        (Efield
                          (Ederef
                            (Etempvar _a (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                            (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                          _v (tarray tlong 9)) (Econst_int (Int.repr 7) tint)
                        (tptr tlong)) tlong))
                  (Sassign
                    (Ederef
                      (Ebinop Oadd
                        (Efield
                          (Ederef
                            (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                            (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                          _v (tarray tlong 9)) (Econst_int (Int.repr 7) tint)
                        (tptr tlong)) tlong) (Etempvar _t'2 tlong)))
                (Ssequence
                  (Sset _t'1
                    (Ederef
                      (Ebinop Oadd
                        (Efield
                          (Ederef
                            (Etempvar _a (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                            (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                          _v (tarray tlong 9)) (Econst_int (Int.repr 8) tint)
                        (tptr tlong)) tlong))
                  (Sassign
                    (Ederef
                      (Ebinop Oadd
                        (Efield
                          (Ederef
                            (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                            (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                          _v (tarray tlong 9)) (Econst_int (Int.repr 8) tint)
                        (tptr tlong)) tlong) (Etempvar _t'1 tlong)))))))))))
|}.

Definition f_secp256k1_modinv64_521_normalize_62 := {|
  fn_return := tvoid;
  fn_callconv := cc_default;
  fn_params := ((_r,
                 (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                (_sign, tlong) ::
                (_modinfo,
                 (tptr (Tstruct _secp256k1_modinv64_521_modinfo noattr))) ::
                nil);
  fn_vars := nil;
  fn_temps := ((_M62, tlong) :: (_cond_negate, tlong) ::
               (_vcond_add, tlong) :: (_vcond_negate, tlong) :: (_i, tint) ::
               (_t'13, tlong) :: (_t'12, tlong) :: (_t'11, tlong) ::
               (_t'10, tlong) :: (_t'9, tlong) :: (_t'8, tlong) ::
               (_t'7, tlong) :: (_t'6, tlong) :: (_t'5, tlong) ::
               (_t'4, tlong) :: (_t'3, tlong) :: (_t'2, tlong) ::
               (_t'1, tlong) :: nil);
  fn_body :=
(Ssequence
  (Sset _M62
    (Ecast
      (Ebinop Oshr (Econst_long (Int64.repr (-1)) tulong)
        (Econst_int (Int.repr 2) tint) tulong) tlong))
  (Ssequence
    (Ssequence
      (Sset _i (Econst_int (Int.repr 0) tint))
      (Sloop
        (Sifthenelse (Ebinop Olt (Etempvar _i tint)
                       (Econst_int (Int.repr 9) tint) tint)
          Sskip
          Sbreak)
        (Sset _i
          (Ebinop Oadd (Etempvar _i tint) (Econst_int (Int.repr 1) tint)
            tint))))
    (Ssequence
      (Ssequence
        (Sset _i (Econst_int (Int.repr 0) tint))
        (Sloop
          (Sifthenelse (Ebinop Olt (Etempvar _i tint)
                         (Econst_int (Int.repr 8) tint) tint)
            Sskip
            Sbreak)
          (Sset _i
            (Ebinop Oadd (Etempvar _i tint) (Econst_int (Int.repr 1) tint)
              tint))))
      (Ssequence
        (Ssequence
          (Sset _t'13
            (Ederef
              (Ebinop Oadd
                (Efield
                  (Ederef
                    (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                    (Tstruct _secp256k1_modinv64_521_signed62 noattr)) _v
                  (tarray tlong 9)) (Econst_int (Int.repr 8) tint)
                (tptr tlong)) tlong))
          (Sset _vcond_add
            (Ebinop Oshr (Etempvar _t'13 tlong)
              (Econst_int (Int.repr 63) tint) tlong)))
        (Ssequence
          (Sset _vcond_negate
            (Ebinop Oshr (Etempvar _sign tlong)
              (Econst_int (Int.repr 63) tint) tlong))
          (Ssequence
            (Sset _cond_negate (Etempvar _vcond_negate tlong))
            (Ssequence
              (Ssequence
                (Sset _i (Econst_int (Int.repr 0) tint))
                (Sloop
                  (Ssequence
                    (Sifthenelse (Ebinop Olt (Etempvar _i tint)
                                   (Econst_int (Int.repr 9) tint) tint)
                      Sskip
                      Sbreak)
                    (Ssequence
                      (Ssequence
                        (Sset _t'11
                          (Ederef
                            (Ebinop Oadd
                              (Efield
                                (Ederef
                                  (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                  (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                _v (tarray tlong 9)) (Etempvar _i tint)
                              (tptr tlong)) tlong))
                        (Ssequence
                          (Sset _t'12
                            (Ederef
                              (Ebinop Oadd
                                (Efield
                                  (Efield
                                    (Ederef
                                      (Etempvar _modinfo (tptr (Tstruct _secp256k1_modinv64_521_modinfo noattr)))
                                      (Tstruct _secp256k1_modinv64_521_modinfo noattr))
                                    _modulus
                                    (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                  _v (tarray tlong 9)) (Etempvar _i tint)
                                (tptr tlong)) tlong))
                          (Sassign
                            (Ederef
                              (Ebinop Oadd
                                (Efield
                                  (Ederef
                                    (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                    (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                  _v (tarray tlong 9)) (Etempvar _i tint)
                                (tptr tlong)) tlong)
                            (Ebinop Oadd (Etempvar _t'11 tlong)
                              (Ebinop Oand (Etempvar _t'12 tlong)
                                (Etempvar _vcond_add tlong) tlong) tlong))))
                      (Ssequence
                        (Sset _t'10
                          (Ederef
                            (Ebinop Oadd
                              (Efield
                                (Ederef
                                  (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                  (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                _v (tarray tlong 9)) (Etempvar _i tint)
                              (tptr tlong)) tlong))
                        (Sassign
                          (Ederef
                            (Ebinop Oadd
                              (Efield
                                (Ederef
                                  (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                  (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                _v (tarray tlong 9)) (Etempvar _i tint)
                              (tptr tlong)) tlong)
                          (Ebinop Osub
                            (Ebinop Oxor (Etempvar _t'10 tlong)
                              (Etempvar _cond_negate tlong) tlong)
                            (Etempvar _cond_negate tlong) tlong)))))
                  (Sset _i
                    (Ebinop Oadd (Etempvar _i tint)
                      (Econst_int (Int.repr 1) tint) tint))))
              (Ssequence
                (Ssequence
                  (Sset _i (Econst_int (Int.repr 0) tint))
                  (Sloop
                    (Ssequence
                      (Sifthenelse (Ebinop Olt (Etempvar _i tint)
                                     (Econst_int (Int.repr 8) tint) tint)
                        Sskip
                        Sbreak)
                      (Ssequence
                        (Ssequence
                          (Sset _t'8
                            (Ederef
                              (Ebinop Oadd
                                (Efield
                                  (Ederef
                                    (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                    (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                  _v (tarray tlong 9))
                                (Ebinop Oadd (Etempvar _i tint)
                                  (Econst_int (Int.repr 1) tint) tint)
                                (tptr tlong)) tlong))
                          (Ssequence
                            (Sset _t'9
                              (Ederef
                                (Ebinop Oadd
                                  (Efield
                                    (Ederef
                                      (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                      (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                    _v (tarray tlong 9)) (Etempvar _i tint)
                                  (tptr tlong)) tlong))
                            (Sassign
                              (Ederef
                                (Ebinop Oadd
                                  (Efield
                                    (Ederef
                                      (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                      (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                    _v (tarray tlong 9))
                                  (Ebinop Oadd (Etempvar _i tint)
                                    (Econst_int (Int.repr 1) tint) tint)
                                  (tptr tlong)) tlong)
                              (Ebinop Oadd (Etempvar _t'8 tlong)
                                (Ebinop Oshr (Etempvar _t'9 tlong)
                                  (Econst_int (Int.repr 62) tint) tlong)
                                tlong))))
                        (Ssequence
                          (Sset _t'7
                            (Ederef
                              (Ebinop Oadd
                                (Efield
                                  (Ederef
                                    (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                    (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                  _v (tarray tlong 9)) (Etempvar _i tint)
                                (tptr tlong)) tlong))
                          (Sassign
                            (Ederef
                              (Ebinop Oadd
                                (Efield
                                  (Ederef
                                    (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                    (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                  _v (tarray tlong 9)) (Etempvar _i tint)
                                (tptr tlong)) tlong)
                            (Ebinop Oand (Etempvar _t'7 tlong)
                              (Etempvar _M62 tlong) tlong)))))
                    (Sset _i
                      (Ebinop Oadd (Etempvar _i tint)
                        (Econst_int (Int.repr 1) tint) tint))))
                (Ssequence
                  (Ssequence
                    (Sset _t'6
                      (Ederef
                        (Ebinop Oadd
                          (Efield
                            (Ederef
                              (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                              (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                            _v (tarray tlong 9))
                          (Econst_int (Int.repr 8) tint) (tptr tlong)) tlong))
                    (Sset _vcond_add
                      (Ebinop Oshr (Etempvar _t'6 tlong)
                        (Econst_int (Int.repr 63) tint) tlong)))
                  (Ssequence
                    (Ssequence
                      (Sset _i (Econst_int (Int.repr 0) tint))
                      (Sloop
                        (Ssequence
                          (Sifthenelse (Ebinop Olt (Etempvar _i tint)
                                         (Econst_int (Int.repr 9) tint) tint)
                            Sskip
                            Sbreak)
                          (Ssequence
                            (Sset _t'4
                              (Ederef
                                (Ebinop Oadd
                                  (Efield
                                    (Ederef
                                      (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                      (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                    _v (tarray tlong 9)) (Etempvar _i tint)
                                  (tptr tlong)) tlong))
                            (Ssequence
                              (Sset _t'5
                                (Ederef
                                  (Ebinop Oadd
                                    (Efield
                                      (Efield
                                        (Ederef
                                          (Etempvar _modinfo (tptr (Tstruct _secp256k1_modinv64_521_modinfo noattr)))
                                          (Tstruct _secp256k1_modinv64_521_modinfo noattr))
                                        _modulus
                                        (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                      _v (tarray tlong 9)) (Etempvar _i tint)
                                    (tptr tlong)) tlong))
                              (Sassign
                                (Ederef
                                  (Ebinop Oadd
                                    (Efield
                                      (Ederef
                                        (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                        (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                      _v (tarray tlong 9)) (Etempvar _i tint)
                                    (tptr tlong)) tlong)
                                (Ebinop Oadd (Etempvar _t'4 tlong)
                                  (Ebinop Oand (Etempvar _t'5 tlong)
                                    (Etempvar _vcond_add tlong) tlong) tlong)))))
                        (Sset _i
                          (Ebinop Oadd (Etempvar _i tint)
                            (Econst_int (Int.repr 1) tint) tint))))
                    (Ssequence
                      (Ssequence
                        (Sset _i (Econst_int (Int.repr 0) tint))
                        (Sloop
                          (Ssequence
                            (Sifthenelse (Ebinop Olt (Etempvar _i tint)
                                           (Econst_int (Int.repr 8) tint)
                                           tint)
                              Sskip
                              Sbreak)
                            (Ssequence
                              (Ssequence
                                (Sset _t'2
                                  (Ederef
                                    (Ebinop Oadd
                                      (Efield
                                        (Ederef
                                          (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                          (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                        _v (tarray tlong 9))
                                      (Ebinop Oadd (Etempvar _i tint)
                                        (Econst_int (Int.repr 1) tint) tint)
                                      (tptr tlong)) tlong))
                                (Ssequence
                                  (Sset _t'3
                                    (Ederef
                                      (Ebinop Oadd
                                        (Efield
                                          (Ederef
                                            (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                            (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                          _v (tarray tlong 9))
                                        (Etempvar _i tint) (tptr tlong))
                                      tlong))
                                  (Sassign
                                    (Ederef
                                      (Ebinop Oadd
                                        (Efield
                                          (Ederef
                                            (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                            (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                          _v (tarray tlong 9))
                                        (Ebinop Oadd (Etempvar _i tint)
                                          (Econst_int (Int.repr 1) tint)
                                          tint) (tptr tlong)) tlong)
                                    (Ebinop Oadd (Etempvar _t'2 tlong)
                                      (Ebinop Oshr (Etempvar _t'3 tlong)
                                        (Econst_int (Int.repr 62) tint)
                                        tlong) tlong))))
                              (Ssequence
                                (Sset _t'1
                                  (Ederef
                                    (Ebinop Oadd
                                      (Efield
                                        (Ederef
                                          (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                          (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                        _v (tarray tlong 9))
                                      (Etempvar _i tint) (tptr tlong)) tlong))
                                (Sassign
                                  (Ederef
                                    (Ebinop Oadd
                                      (Efield
                                        (Ederef
                                          (Etempvar _r (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                          (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                        _v (tarray tlong 9))
                                      (Etempvar _i tint) (tptr tlong)) tlong)
                                  (Ebinop Oand (Etempvar _t'1 tlong)
                                    (Etempvar _M62 tlong) tlong)))))
                          (Sset _i
                            (Ebinop Oadd (Etempvar _i tint)
                              (Econst_int (Int.repr 1) tint) tint))))
                      (Ssequence
                        (Sset _i (Econst_int (Int.repr 0) tint))
                        (Sloop
                          (Sifthenelse (Ebinop Olt (Etempvar _i tint)
                                         (Econst_int (Int.repr 9) tint) tint)
                            Sskip
                            Sbreak)
                          (Sset _i
                            (Ebinop Oadd (Etempvar _i tint)
                              (Econst_int (Int.repr 1) tint) tint)))))))))))))))
|}.

Definition f_secp256k1_modinv64_521_divsteps_61 := {|
  fn_return := tlong;
  fn_callconv := cc_default;
  fn_params := ((_zeta, tlong) :: (_f0, tulong) :: (_g0, tulong) ::
                (_t, (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr))) ::
                nil);
  fn_vars := nil;
  fn_temps := ((_u, tulong) :: (_v, tulong) :: (_q, tulong) ::
               (_r, tulong) :: (_c1, tulong) :: (_c2, tulong) ::
               (_mask1, tulong) :: (_mask2, tulong) :: (_f, tulong) ::
               (_g, tulong) :: (_x, tulong) :: (_y, tulong) ::
               (_z, tulong) :: (_i, tint) :: nil);
  fn_body :=
(Ssequence
  (Sset _u (Ecast (Econst_int (Int.repr 2) tint) tulong))
  (Ssequence
    (Sset _v (Ecast (Econst_int (Int.repr 0) tint) tulong))
    (Ssequence
      (Sset _q (Ecast (Econst_int (Int.repr 0) tint) tulong))
      (Ssequence
        (Sset _r (Ecast (Econst_int (Int.repr 2) tint) tulong))
        (Ssequence
          (Sset _f (Etempvar _f0 tulong))
          (Ssequence
            (Sset _g (Etempvar _g0 tulong))
            (Ssequence
              (Ssequence
                (Sset _i (Econst_int (Int.repr 1) tint))
                (Sloop
                  (Ssequence
                    (Sifthenelse (Ebinop Olt (Etempvar _i tint)
                                   (Econst_int (Int.repr 62) tint) tint)
                      Sskip
                      Sbreak)
                    (Ssequence
                      (Sset _c1
                        (Ebinop Oshr (Etempvar _zeta tlong)
                          (Econst_int (Int.repr 63) tint) tlong))
                      (Ssequence
                        (Sset _mask1 (Etempvar _c1 tulong))
                        (Ssequence
                          (Sset _c2
                            (Ebinop Oand (Etempvar _g tulong)
                              (Econst_int (Int.repr 1) tint) tulong))
                          (Ssequence
                            (Sset _mask2
                              (Eunop Oneg (Etempvar _c2 tulong) tulong))
                            (Ssequence
                              (Sset _x
                                (Ebinop Osub
                                  (Ebinop Oxor (Etempvar _f tulong)
                                    (Etempvar _mask1 tulong) tulong)
                                  (Etempvar _mask1 tulong) tulong))
                              (Ssequence
                                (Sset _y
                                  (Ebinop Osub
                                    (Ebinop Oxor (Etempvar _u tulong)
                                      (Etempvar _mask1 tulong) tulong)
                                    (Etempvar _mask1 tulong) tulong))
                                (Ssequence
                                  (Sset _z
                                    (Ebinop Osub
                                      (Ebinop Oxor (Etempvar _v tulong)
                                        (Etempvar _mask1 tulong) tulong)
                                      (Etempvar _mask1 tulong) tulong))
                                  (Ssequence
                                    (Sset _g
                                      (Ebinop Oadd (Etempvar _g tulong)
                                        (Ebinop Oand (Etempvar _x tulong)
                                          (Etempvar _mask2 tulong) tulong)
                                        tulong))
                                    (Ssequence
                                      (Sset _q
                                        (Ebinop Oadd (Etempvar _q tulong)
                                          (Ebinop Oand (Etempvar _y tulong)
                                            (Etempvar _mask2 tulong) tulong)
                                          tulong))
                                      (Ssequence
                                        (Sset _r
                                          (Ebinop Oadd (Etempvar _r tulong)
                                            (Ebinop Oand (Etempvar _z tulong)
                                              (Etempvar _mask2 tulong)
                                              tulong) tulong))
                                        (Ssequence
                                          (Sset _mask1
                                            (Ebinop Oand
                                              (Etempvar _mask1 tulong)
                                              (Etempvar _mask2 tulong)
                                              tulong))
                                          (Ssequence
                                            (Sset _zeta
                                              (Ebinop Osub
                                                (Ebinop Oxor
                                                  (Etempvar _zeta tlong)
                                                  (Etempvar _mask1 tulong)
                                                  tulong)
                                                (Econst_int (Int.repr 1) tint)
                                                tulong))
                                            (Ssequence
                                              (Sset _f
                                                (Ebinop Oadd
                                                  (Etempvar _f tulong)
                                                  (Ebinop Oand
                                                    (Etempvar _g tulong)
                                                    (Etempvar _mask1 tulong)
                                                    tulong) tulong))
                                              (Ssequence
                                                (Sset _u
                                                  (Ebinop Oadd
                                                    (Etempvar _u tulong)
                                                    (Ebinop Oand
                                                      (Etempvar _q tulong)
                                                      (Etempvar _mask1 tulong)
                                                      tulong) tulong))
                                                (Ssequence
                                                  (Sset _v
                                                    (Ebinop Oadd
                                                      (Etempvar _v tulong)
                                                      (Ebinop Oand
                                                        (Etempvar _r tulong)
                                                        (Etempvar _mask1 tulong)
                                                        tulong) tulong))
                                                  (Ssequence
                                                    (Sset _g
                                                      (Ebinop Oshr
                                                        (Etempvar _g tulong)
                                                        (Econst_int (Int.repr 1) tint)
                                                        tulong))
                                                    (Ssequence
                                                      (Sset _u
                                                        (Ebinop Oshl
                                                          (Etempvar _u tulong)
                                                          (Econst_int (Int.repr 1) tint)
                                                          tulong))
                                                      (Sset _v
                                                        (Ebinop Oshl
                                                          (Etempvar _v tulong)
                                                          (Econst_int (Int.repr 1) tint)
                                                          tulong))))))))))))))))))))
                  (Sset _i
                    (Ebinop Oadd (Etempvar _i tint)
                      (Econst_int (Int.repr 1) tint) tint))))
              (Ssequence
                (Sassign
                  (Efield
                    (Ederef
                      (Etempvar _t (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)))
                      (Tstruct _secp256k1_modinv64_trans2x2 noattr)) _u
                    tlong) (Ecast (Etempvar _u tulong) tlong))
                (Ssequence
                  (Sassign
                    (Efield
                      (Ederef
                        (Etempvar _t (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)))
                        (Tstruct _secp256k1_modinv64_trans2x2 noattr)) _v
                      tlong) (Ecast (Etempvar _v tulong) tlong))
                  (Ssequence
                    (Sassign
                      (Efield
                        (Ederef
                          (Etempvar _t (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)))
                          (Tstruct _secp256k1_modinv64_trans2x2 noattr)) _q
                        tlong) (Ecast (Etempvar _q tulong) tlong))
                    (Ssequence
                      (Sassign
                        (Efield
                          (Ederef
                            (Etempvar _t (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)))
                            (Tstruct _secp256k1_modinv64_trans2x2 noattr)) _r
                          tlong) (Ecast (Etempvar _r tulong) tlong))
                      (Sreturn (Some (Etempvar _zeta tlong))))))))))))))
|}.

Definition f_secp256k1_modinv64_521_update_de_62 := {|
  fn_return := tvoid;
  fn_callconv := cc_default;
  fn_params := ((_d,
                 (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                (_e,
                 (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                (_t, (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr))) ::
                (_modinfo,
                 (tptr (Tstruct _secp256k1_modinv64_521_modinfo noattr))) ::
                nil);
  fn_vars := ((_cd, (Tstruct _secp256k1_uint128 noattr)) ::
              (_ce, (Tstruct _secp256k1_uint128 noattr)) :: nil);
  fn_temps := ((_M62, tulong) :: (_i, tint) :: (_di, tlong) ::
               (_ei, tlong) :: (_u, tlong) :: (_v, tlong) :: (_q, tlong) ::
               (_r, tlong) :: (_md, tlong) :: (_me, tlong) :: (_sd, tlong) ::
               (_se, tlong) :: (_t'6, tlong) :: (_t'5, tlong) ::
               (_t'4, tulong) :: (_t'3, tulong) :: (_t'2, tulong) ::
               (_t'1, tulong) :: (_t'19, tlong) :: (_t'18, tlong) ::
               (_t'17, tlong) :: (_t'16, tlong) :: (_t'15, tlong) ::
               (_t'14, tlong) :: (_t'13, tulong) :: (_t'12, tulong) ::
               (_t'11, tlong) :: (_t'10, tlong) :: (_t'9, tlong) ::
               (_t'8, tlong) :: (_t'7, tlong) :: nil);
  fn_body :=
(Ssequence
  (Sset _M62
    (Ebinop Oshr (Econst_long (Int64.repr (-1)) tulong)
      (Econst_int (Int.repr 2) tint) tulong))
  (Ssequence
    (Sset _u
      (Efield
        (Ederef
          (Etempvar _t (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)))
          (Tstruct _secp256k1_modinv64_trans2x2 noattr)) _u tlong))
    (Ssequence
      (Sset _v
        (Efield
          (Ederef
            (Etempvar _t (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)))
            (Tstruct _secp256k1_modinv64_trans2x2 noattr)) _v tlong))
      (Ssequence
        (Sset _q
          (Efield
            (Ederef
              (Etempvar _t (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)))
              (Tstruct _secp256k1_modinv64_trans2x2 noattr)) _q tlong))
        (Ssequence
          (Sset _r
            (Efield
              (Ederef
                (Etempvar _t (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)))
                (Tstruct _secp256k1_modinv64_trans2x2 noattr)) _r tlong))
          (Ssequence
            (Ssequence
              (Sset _i (Econst_int (Int.repr 0) tint))
              (Sloop
                (Sifthenelse (Ebinop Olt (Etempvar _i tint)
                               (Econst_int (Int.repr 8) tint) tint)
                  Sskip
                  Sbreak)
                (Sset _i
                  (Ebinop Oadd (Etempvar _i tint)
                    (Econst_int (Int.repr 1) tint) tint))))
            (Ssequence
              (Ssequence
                (Sset _t'19
                  (Ederef
                    (Ebinop Oadd
                      (Efield
                        (Ederef
                          (Etempvar _d (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                          (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                        _v (tarray tlong 9)) (Econst_int (Int.repr 8) tint)
                      (tptr tlong)) tlong))
                (Sset _sd
                  (Ebinop Oshr (Etempvar _t'19 tlong)
                    (Econst_int (Int.repr 63) tint) tlong)))
              (Ssequence
                (Ssequence
                  (Sset _t'18
                    (Ederef
                      (Ebinop Oadd
                        (Efield
                          (Ederef
                            (Etempvar _e (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                            (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                          _v (tarray tlong 9)) (Econst_int (Int.repr 8) tint)
                        (tptr tlong)) tlong))
                  (Sset _se
                    (Ebinop Oshr (Etempvar _t'18 tlong)
                      (Econst_int (Int.repr 63) tint) tlong)))
                (Ssequence
                  (Sset _md
                    (Ebinop Oadd
                      (Ebinop Oand (Etempvar _u tlong) (Etempvar _sd tlong)
                        tlong)
                      (Ebinop Oand (Etempvar _v tlong) (Etempvar _se tlong)
                        tlong) tlong))
                  (Ssequence
                    (Sset _me
                      (Ebinop Oadd
                        (Ebinop Oand (Etempvar _q tlong) (Etempvar _sd tlong)
                          tlong)
                        (Ebinop Oand (Etempvar _r tlong) (Etempvar _se tlong)
                          tlong) tlong))
                    (Ssequence
                      (Ssequence
                        (Sset _t'17
                          (Ederef
                            (Ebinop Oadd
                              (Efield
                                (Ederef
                                  (Etempvar _d (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                  (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                _v (tarray tlong 9))
                              (Econst_int (Int.repr 0) tint) (tptr tlong))
                            tlong))
                        (Scall None
                          (Evar _secp256k1_i128_mul (Tfunction
                                                      ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                       tlong :: tlong :: nil)
                                                      tvoid cc_default))
                          ((Eaddrof
                             (Evar _cd (Tstruct _secp256k1_uint128 noattr))
                             (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                           (Etempvar _u tlong) :: (Etempvar _t'17 tlong) ::
                           nil)))
                      (Ssequence
                        (Ssequence
                          (Sset _t'16
                            (Ederef
                              (Ebinop Oadd
                                (Efield
                                  (Ederef
                                    (Etempvar _e (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                    (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                  _v (tarray tlong 9))
                                (Econst_int (Int.repr 0) tint) (tptr tlong))
                              tlong))
                          (Scall None
                            (Evar _secp256k1_i128_accum_mul (Tfunction
                                                              ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                               tlong ::
                                                               tlong :: nil)
                                                              tvoid
                                                              cc_default))
                            ((Eaddrof
                               (Evar _cd (Tstruct _secp256k1_uint128 noattr))
                               (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                             (Etempvar _v tlong) :: (Etempvar _t'16 tlong) ::
                             nil)))
                        (Ssequence
                          (Ssequence
                            (Sset _t'15
                              (Ederef
                                (Ebinop Oadd
                                  (Efield
                                    (Ederef
                                      (Etempvar _d (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                      (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                    _v (tarray tlong 9))
                                  (Econst_int (Int.repr 0) tint)
                                  (tptr tlong)) tlong))
                            (Scall None
                              (Evar _secp256k1_i128_mul (Tfunction
                                                          ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                           tlong :: tlong ::
                                                           nil) tvoid
                                                          cc_default))
                              ((Eaddrof
                                 (Evar _ce (Tstruct _secp256k1_uint128 noattr))
                                 (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                               (Etempvar _q tlong) ::
                               (Etempvar _t'15 tlong) :: nil)))
                          (Ssequence
                            (Ssequence
                              (Sset _t'14
                                (Ederef
                                  (Ebinop Oadd
                                    (Efield
                                      (Ederef
                                        (Etempvar _e (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                        (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                      _v (tarray tlong 9))
                                    (Econst_int (Int.repr 0) tint)
                                    (tptr tlong)) tlong))
                              (Scall None
                                (Evar _secp256k1_i128_accum_mul (Tfunction
                                                                  ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                                   tlong ::
                                                                   tlong ::
                                                                   nil) tvoid
                                                                  cc_default))
                                ((Eaddrof
                                   (Evar _ce (Tstruct _secp256k1_uint128 noattr))
                                   (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                 (Etempvar _r tlong) ::
                                 (Etempvar _t'14 tlong) :: nil)))
                            (Ssequence
                              (Ssequence
                                (Scall (Some _t'1)
                                  (Evar _secp256k1_i128_to_u64 (Tfunction
                                                                 ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                                  nil) tulong
                                                                 cc_default))
                                  ((Eaddrof
                                     (Evar _cd (Tstruct _secp256k1_uint128 noattr))
                                     (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                   nil))
                                (Ssequence
                                  (Sset _t'13
                                    (Efield
                                      (Ederef
                                        (Etempvar _modinfo (tptr (Tstruct _secp256k1_modinv64_521_modinfo noattr)))
                                        (Tstruct _secp256k1_modinv64_521_modinfo noattr))
                                      _modulus_inv62 tulong))
                                  (Sset _md
                                    (Ebinop Osub (Etempvar _md tlong)
                                      (Ebinop Oand
                                        (Ebinop Oadd
                                          (Ebinop Omul
                                            (Etempvar _t'13 tulong)
                                            (Etempvar _t'1 tulong) tulong)
                                          (Etempvar _md tlong) tulong)
                                        (Etempvar _M62 tulong) tulong)
                                      tulong))))
                              (Ssequence
                                (Ssequence
                                  (Scall (Some _t'2)
                                    (Evar _secp256k1_i128_to_u64 (Tfunction
                                                                   ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                                    nil)
                                                                   tulong
                                                                   cc_default))
                                    ((Eaddrof
                                       (Evar _ce (Tstruct _secp256k1_uint128 noattr))
                                       (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                     nil))
                                  (Ssequence
                                    (Sset _t'12
                                      (Efield
                                        (Ederef
                                          (Etempvar _modinfo (tptr (Tstruct _secp256k1_modinv64_521_modinfo noattr)))
                                          (Tstruct _secp256k1_modinv64_521_modinfo noattr))
                                        _modulus_inv62 tulong))
                                    (Sset _me
                                      (Ebinop Osub (Etempvar _me tlong)
                                        (Ebinop Oand
                                          (Ebinop Oadd
                                            (Ebinop Omul
                                              (Etempvar _t'12 tulong)
                                              (Etempvar _t'2 tulong) tulong)
                                            (Etempvar _me tlong) tulong)
                                          (Etempvar _M62 tulong) tulong)
                                        tulong))))
                                (Ssequence
                                  (Ssequence
                                    (Sset _t'11
                                      (Ederef
                                        (Ebinop Oadd
                                          (Efield
                                            (Efield
                                              (Ederef
                                                (Etempvar _modinfo (tptr (Tstruct _secp256k1_modinv64_521_modinfo noattr)))
                                                (Tstruct _secp256k1_modinv64_521_modinfo noattr))
                                              _modulus
                                              (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                            _v (tarray tlong 9))
                                          (Econst_int (Int.repr 0) tint)
                                          (tptr tlong)) tlong))
                                    (Scall None
                                      (Evar _secp256k1_i128_accum_mul 
                                      (Tfunction
                                        ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                         tlong :: tlong :: nil) tvoid
                                        cc_default))
                                      ((Eaddrof
                                         (Evar _cd (Tstruct _secp256k1_uint128 noattr))
                                         (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                       (Etempvar _t'11 tlong) ::
                                       (Etempvar _md tlong) :: nil)))
                                  (Ssequence
                                    (Ssequence
                                      (Sset _t'10
                                        (Ederef
                                          (Ebinop Oadd
                                            (Efield
                                              (Efield
                                                (Ederef
                                                  (Etempvar _modinfo (tptr (Tstruct _secp256k1_modinv64_521_modinfo noattr)))
                                                  (Tstruct _secp256k1_modinv64_521_modinfo noattr))
                                                _modulus
                                                (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                              _v (tarray tlong 9))
                                            (Econst_int (Int.repr 0) tint)
                                            (tptr tlong)) tlong))
                                      (Scall None
                                        (Evar _secp256k1_i128_accum_mul 
                                        (Tfunction
                                          ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                           tlong :: tlong :: nil) tvoid
                                          cc_default))
                                        ((Eaddrof
                                           (Evar _ce (Tstruct _secp256k1_uint128 noattr))
                                           (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                         (Etempvar _t'10 tlong) ::
                                         (Etempvar _me tlong) :: nil)))
                                    (Ssequence
                                      (Scall None
                                        (Evar _secp256k1_i128_rshift 
                                        (Tfunction
                                          ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                           tuint :: nil) tvoid cc_default))
                                        ((Eaddrof
                                           (Evar _cd (Tstruct _secp256k1_uint128 noattr))
                                           (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                         (Econst_int (Int.repr 62) tint) ::
                                         nil))
                                      (Ssequence
                                        (Scall None
                                          (Evar _secp256k1_i128_rshift 
                                          (Tfunction
                                            ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                             tuint :: nil) tvoid cc_default))
                                          ((Eaddrof
                                             (Evar _ce (Tstruct _secp256k1_uint128 noattr))
                                             (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                           (Econst_int (Int.repr 62) tint) ::
                                           nil))
                                        (Ssequence
                                          (Ssequence
                                            (Sset _i
                                              (Econst_int (Int.repr 1) tint))
                                            (Sloop
                                              (Ssequence
                                                (Sifthenelse (Ebinop Olt
                                                               (Etempvar _i tint)
                                                               (Econst_int (Int.repr 9) tint)
                                                               tint)
                                                  Sskip
                                                  Sbreak)
                                                (Ssequence
                                                  (Sset _di
                                                    (Ederef
                                                      (Ebinop Oadd
                                                        (Efield
                                                          (Ederef
                                                            (Etempvar _d (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                                            (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                          _v
                                                          (tarray tlong 9))
                                                        (Etempvar _i tint)
                                                        (tptr tlong)) tlong))
                                                  (Ssequence
                                                    (Sset _ei
                                                      (Ederef
                                                        (Ebinop Oadd
                                                          (Efield
                                                            (Ederef
                                                              (Etempvar _e (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                                              (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                            _v
                                                            (tarray tlong 9))
                                                          (Etempvar _i tint)
                                                          (tptr tlong))
                                                        tlong))
                                                    (Ssequence
                                                      (Scall None
                                                        (Evar _secp256k1_i128_accum_mul 
                                                        (Tfunction
                                                          ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                           tlong :: tlong ::
                                                           nil) tvoid
                                                          cc_default))
                                                        ((Eaddrof
                                                           (Evar _cd (Tstruct _secp256k1_uint128 noattr))
                                                           (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                                         (Etempvar _u tlong) ::
                                                         (Etempvar _di tlong) ::
                                                         nil))
                                                      (Ssequence
                                                        (Scall None
                                                          (Evar _secp256k1_i128_accum_mul 
                                                          (Tfunction
                                                            ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                             tlong ::
                                                             tlong :: nil)
                                                            tvoid cc_default))
                                                          ((Eaddrof
                                                             (Evar _cd (Tstruct _secp256k1_uint128 noattr))
                                                             (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                                           (Etempvar _v tlong) ::
                                                           (Etempvar _ei tlong) ::
                                                           nil))
                                                        (Ssequence
                                                          (Scall None
                                                            (Evar _secp256k1_i128_accum_mul 
                                                            (Tfunction
                                                              ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                               tlong ::
                                                               tlong :: nil)
                                                              tvoid
                                                              cc_default))
                                                            ((Eaddrof
                                                               (Evar _ce (Tstruct _secp256k1_uint128 noattr))
                                                               (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                                             (Etempvar _q tlong) ::
                                                             (Etempvar _di tlong) ::
                                                             nil))
                                                          (Ssequence
                                                            (Scall None
                                                              (Evar _secp256k1_i128_accum_mul 
                                                              (Tfunction
                                                                ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                                 tlong ::
                                                                 tlong ::
                                                                 nil) tvoid
                                                                cc_default))
                                                              ((Eaddrof
                                                                 (Evar _ce (Tstruct _secp256k1_uint128 noattr))
                                                                 (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                                               (Etempvar _r tlong) ::
                                                               (Etempvar _ei tlong) ::
                                                               nil))
                                                            (Ssequence
                                                              (Ssequence
                                                                (Sset _t'7
                                                                  (Ederef
                                                                    (Ebinop Oadd
                                                                    (Efield
                                                                    (Efield
                                                                    (Ederef
                                                                    (Etempvar _modinfo (tptr (Tstruct _secp256k1_modinv64_521_modinfo noattr)))
                                                                    (Tstruct _secp256k1_modinv64_521_modinfo noattr))
                                                                    _modulus
                                                                    (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                                    _v
                                                                    (tarray tlong 9))
                                                                    (Etempvar _i tint)
                                                                    (tptr tlong))
                                                                    tlong))
                                                                (Sifthenelse (Etempvar _t'7 tlong)
                                                                  (Ssequence
                                                                    (Ssequence
                                                                    (Sset _t'9
                                                                    (Ederef
                                                                    (Ebinop Oadd
                                                                    (Efield
                                                                    (Efield
                                                                    (Ederef
                                                                    (Etempvar _modinfo (tptr (Tstruct _secp256k1_modinv64_521_modinfo noattr)))
                                                                    (Tstruct _secp256k1_modinv64_521_modinfo noattr))
                                                                    _modulus
                                                                    (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                                    _v
                                                                    (tarray tlong 9))
                                                                    (Etempvar _i tint)
                                                                    (tptr tlong))
                                                                    tlong))
                                                                    (Scall None
                                                                    (Evar _secp256k1_i128_accum_mul 
                                                                    (Tfunction
                                                                    ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                                    tlong ::
                                                                    tlong ::
                                                                    nil)
                                                                    tvoid
                                                                    cc_default))
                                                                    ((Eaddrof
                                                                    (Evar _cd (Tstruct _secp256k1_uint128 noattr))
                                                                    (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                                                    (Etempvar _t'9 tlong) ::
                                                                    (Etempvar _md tlong) ::
                                                                    nil)))
                                                                    (Ssequence
                                                                    (Sset _t'8
                                                                    (Ederef
                                                                    (Ebinop Oadd
                                                                    (Efield
                                                                    (Efield
                                                                    (Ederef
                                                                    (Etempvar _modinfo (tptr (Tstruct _secp256k1_modinv64_521_modinfo noattr)))
                                                                    (Tstruct _secp256k1_modinv64_521_modinfo noattr))
                                                                    _modulus
                                                                    (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                                    _v
                                                                    (tarray tlong 9))
                                                                    (Etempvar _i tint)
                                                                    (tptr tlong))
                                                                    tlong))
                                                                    (Scall None
                                                                    (Evar _secp256k1_i128_accum_mul 
                                                                    (Tfunction
                                                                    ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                                    tlong ::
                                                                    tlong ::
                                                                    nil)
                                                                    tvoid
                                                                    cc_default))
                                                                    ((Eaddrof
                                                                    (Evar _ce (Tstruct _secp256k1_uint128 noattr))
                                                                    (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                                                    (Etempvar _t'8 tlong) ::
                                                                    (Etempvar _me tlong) ::
                                                                    nil))))
                                                                  Sskip))
                                                              (Ssequence
                                                                (Ssequence
                                                                  (Scall (Some _t'3)
                                                                    (Evar _secp256k1_i128_to_u64 
                                                                    (Tfunction
                                                                    ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                                    nil)
                                                                    tulong
                                                                    cc_default))
                                                                    ((Eaddrof
                                                                    (Evar _cd (Tstruct _secp256k1_uint128 noattr))
                                                                    (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                                                    nil))
                                                                  (Sassign
                                                                    (Ederef
                                                                    (Ebinop Oadd
                                                                    (Efield
                                                                    (Ederef
                                                                    (Etempvar _d (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                                                    (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                                    _v
                                                                    (tarray tlong 9))
                                                                    (Ebinop Osub
                                                                    (Etempvar _i tint)
                                                                    (Econst_int (Int.repr 1) tint)
                                                                    tint)
                                                                    (tptr tlong))
                                                                    tlong)
                                                                    (Ebinop Oand
                                                                    (Etempvar _t'3 tulong)
                                                                    (Etempvar _M62 tulong)
                                                                    tulong)))
                                                                (Ssequence
                                                                  (Ssequence
                                                                    (Scall (Some _t'4)
                                                                    (Evar _secp256k1_i128_to_u64 
                                                                    (Tfunction
                                                                    ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                                    nil)
                                                                    tulong
                                                                    cc_default))
                                                                    ((Eaddrof
                                                                    (Evar _ce (Tstruct _secp256k1_uint128 noattr))
                                                                    (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                                                    nil))
                                                                    (Sassign
                                                                    (Ederef
                                                                    (Ebinop Oadd
                                                                    (Efield
                                                                    (Ederef
                                                                    (Etempvar _e (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                                                    (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                                    _v
                                                                    (tarray tlong 9))
                                                                    (Ebinop Osub
                                                                    (Etempvar _i tint)
                                                                    (Econst_int (Int.repr 1) tint)
                                                                    tint)
                                                                    (tptr tlong))
                                                                    tlong)
                                                                    (Ebinop Oand
                                                                    (Etempvar _t'4 tulong)
                                                                    (Etempvar _M62 tulong)
                                                                    tulong)))
                                                                  (Ssequence
                                                                    (Scall None
                                                                    (Evar _secp256k1_i128_rshift 
                                                                    (Tfunction
                                                                    ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                                    tuint ::
                                                                    nil)
                                                                    tvoid
                                                                    cc_default))
                                                                    ((Eaddrof
                                                                    (Evar _cd (Tstruct _secp256k1_uint128 noattr))
                                                                    (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                                                    (Econst_int (Int.repr 62) tint) ::
                                                                    nil))
                                                                    (Scall None
                                                                    (Evar _secp256k1_i128_rshift 
                                                                    (Tfunction
                                                                    ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                                    tuint ::
                                                                    nil)
                                                                    tvoid
                                                                    cc_default))
                                                                    ((Eaddrof
                                                                    (Evar _ce (Tstruct _secp256k1_uint128 noattr))
                                                                    (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                                                    (Econst_int (Int.repr 62) tint) ::
                                                                    nil)))))))))))))
                                              (Sset _i
                                                (Ebinop Oadd
                                                  (Etempvar _i tint)
                                                  (Econst_int (Int.repr 1) tint)
                                                  tint))))
                                          (Ssequence
                                            (Ssequence
                                              (Scall (Some _t'5)
                                                (Evar _secp256k1_i128_to_i64 
                                                (Tfunction
                                                  ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                   nil) tlong cc_default))
                                                ((Eaddrof
                                                   (Evar _cd (Tstruct _secp256k1_uint128 noattr))
                                                   (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                                 nil))
                                              (Sassign
                                                (Ederef
                                                  (Ebinop Oadd
                                                    (Efield
                                                      (Ederef
                                                        (Etempvar _d (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                                        (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                      _v (tarray tlong 9))
                                                    (Econst_int (Int.repr 8) tint)
                                                    (tptr tlong)) tlong)
                                                (Etempvar _t'5 tlong)))
                                            (Ssequence
                                              (Scall (Some _t'6)
                                                (Evar _secp256k1_i128_to_i64 
                                                (Tfunction
                                                  ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                   nil) tlong cc_default))
                                                ((Eaddrof
                                                   (Evar _ce (Tstruct _secp256k1_uint128 noattr))
                                                   (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                                 nil))
                                              (Sassign
                                                (Ederef
                                                  (Ebinop Oadd
                                                    (Efield
                                                      (Ederef
                                                        (Etempvar _e (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                                        (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                      _v (tarray tlong 9))
                                                    (Econst_int (Int.repr 8) tint)
                                                    (tptr tlong)) tlong)
                                                (Etempvar _t'6 tlong)))))))))))))))))))))))))
|}.

Definition f_secp256k1_modinv64_521_update_fg_62 := {|
  fn_return := tvoid;
  fn_callconv := cc_default;
  fn_params := ((_f,
                 (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                (_g,
                 (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                (_t, (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr))) ::
                nil);
  fn_vars := ((_cf, (Tstruct _secp256k1_uint128 noattr)) ::
              (_cg, (Tstruct _secp256k1_uint128 noattr)) :: nil);
  fn_temps := ((_M62, tulong) :: (_u, tlong) :: (_v, tlong) :: (_q, tlong) ::
               (_r, tlong) :: (_fi, tlong) :: (_gi, tlong) :: (_i, tint) ::
               (_t'4, tlong) :: (_t'3, tlong) :: (_t'2, tulong) ::
               (_t'1, tulong) :: nil);
  fn_body :=
(Ssequence
  (Sset _M62
    (Ebinop Oshr (Econst_long (Int64.repr (-1)) tulong)
      (Econst_int (Int.repr 2) tint) tulong))
  (Ssequence
    (Sset _u
      (Efield
        (Ederef
          (Etempvar _t (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)))
          (Tstruct _secp256k1_modinv64_trans2x2 noattr)) _u tlong))
    (Ssequence
      (Sset _v
        (Efield
          (Ederef
            (Etempvar _t (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)))
            (Tstruct _secp256k1_modinv64_trans2x2 noattr)) _v tlong))
      (Ssequence
        (Sset _q
          (Efield
            (Ederef
              (Etempvar _t (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)))
              (Tstruct _secp256k1_modinv64_trans2x2 noattr)) _q tlong))
        (Ssequence
          (Sset _r
            (Efield
              (Ederef
                (Etempvar _t (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)))
                (Tstruct _secp256k1_modinv64_trans2x2 noattr)) _r tlong))
          (Ssequence
            (Ssequence
              (Sset _i (Econst_int (Int.repr 0) tint))
              (Sloop
                (Sifthenelse (Ebinop Olt (Etempvar _i tint)
                               (Econst_int (Int.repr 9) tint) tint)
                  Sskip
                  Sbreak)
                (Sset _i
                  (Ebinop Oadd (Etempvar _i tint)
                    (Econst_int (Int.repr 1) tint) tint))))
            (Ssequence
              (Sset _fi
                (Ederef
                  (Ebinop Oadd
                    (Efield
                      (Ederef
                        (Etempvar _f (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                        (Tstruct _secp256k1_modinv64_521_signed62 noattr)) _v
                      (tarray tlong 9)) (Econst_int (Int.repr 0) tint)
                    (tptr tlong)) tlong))
              (Ssequence
                (Sset _gi
                  (Ederef
                    (Ebinop Oadd
                      (Efield
                        (Ederef
                          (Etempvar _g (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                          (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                        _v (tarray tlong 9)) (Econst_int (Int.repr 0) tint)
                      (tptr tlong)) tlong))
                (Ssequence
                  (Scall None
                    (Evar _secp256k1_i128_mul (Tfunction
                                                ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                 tlong :: tlong :: nil) tvoid
                                                cc_default))
                    ((Eaddrof (Evar _cf (Tstruct _secp256k1_uint128 noattr))
                       (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                     (Etempvar _u tlong) :: (Etempvar _fi tlong) :: nil))
                  (Ssequence
                    (Scall None
                      (Evar _secp256k1_i128_accum_mul (Tfunction
                                                        ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                         tlong :: tlong ::
                                                         nil) tvoid
                                                        cc_default))
                      ((Eaddrof
                         (Evar _cf (Tstruct _secp256k1_uint128 noattr))
                         (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                       (Etempvar _v tlong) :: (Etempvar _gi tlong) :: nil))
                    (Ssequence
                      (Scall None
                        (Evar _secp256k1_i128_mul (Tfunction
                                                    ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                     tlong :: tlong :: nil)
                                                    tvoid cc_default))
                        ((Eaddrof
                           (Evar _cg (Tstruct _secp256k1_uint128 noattr))
                           (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                         (Etempvar _q tlong) :: (Etempvar _fi tlong) :: nil))
                      (Ssequence
                        (Scall None
                          (Evar _secp256k1_i128_accum_mul (Tfunction
                                                            ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                             tlong ::
                                                             tlong :: nil)
                                                            tvoid cc_default))
                          ((Eaddrof
                             (Evar _cg (Tstruct _secp256k1_uint128 noattr))
                             (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                           (Etempvar _r tlong) :: (Etempvar _gi tlong) ::
                           nil))
                        (Ssequence
                          (Scall None
                            (Evar _secp256k1_i128_rshift (Tfunction
                                                           ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                            tuint :: nil)
                                                           tvoid cc_default))
                            ((Eaddrof
                               (Evar _cf (Tstruct _secp256k1_uint128 noattr))
                               (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                             (Econst_int (Int.repr 62) tint) :: nil))
                          (Ssequence
                            (Scall None
                              (Evar _secp256k1_i128_rshift (Tfunction
                                                             ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                              tuint :: nil)
                                                             tvoid
                                                             cc_default))
                              ((Eaddrof
                                 (Evar _cg (Tstruct _secp256k1_uint128 noattr))
                                 (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                               (Econst_int (Int.repr 62) tint) :: nil))
                            (Ssequence
                              (Ssequence
                                (Sset _i (Econst_int (Int.repr 1) tint))
                                (Sloop
                                  (Ssequence
                                    (Sifthenelse (Ebinop Olt
                                                   (Etempvar _i tint)
                                                   (Econst_int (Int.repr 9) tint)
                                                   tint)
                                      Sskip
                                      Sbreak)
                                    (Ssequence
                                      (Sset _fi
                                        (Ederef
                                          (Ebinop Oadd
                                            (Efield
                                              (Ederef
                                                (Etempvar _f (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                                (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                              _v (tarray tlong 9))
                                            (Etempvar _i tint) (tptr tlong))
                                          tlong))
                                      (Ssequence
                                        (Sset _gi
                                          (Ederef
                                            (Ebinop Oadd
                                              (Efield
                                                (Ederef
                                                  (Etempvar _g (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                                  (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                _v (tarray tlong 9))
                                              (Etempvar _i tint)
                                              (tptr tlong)) tlong))
                                        (Ssequence
                                          (Scall None
                                            (Evar _secp256k1_i128_accum_mul 
                                            (Tfunction
                                              ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                               tlong :: tlong :: nil) tvoid
                                              cc_default))
                                            ((Eaddrof
                                               (Evar _cf (Tstruct _secp256k1_uint128 noattr))
                                               (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                             (Etempvar _u tlong) ::
                                             (Etempvar _fi tlong) :: nil))
                                          (Ssequence
                                            (Scall None
                                              (Evar _secp256k1_i128_accum_mul 
                                              (Tfunction
                                                ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                 tlong :: tlong :: nil) tvoid
                                                cc_default))
                                              ((Eaddrof
                                                 (Evar _cf (Tstruct _secp256k1_uint128 noattr))
                                                 (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                               (Etempvar _v tlong) ::
                                               (Etempvar _gi tlong) :: nil))
                                            (Ssequence
                                              (Scall None
                                                (Evar _secp256k1_i128_accum_mul 
                                                (Tfunction
                                                  ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                   tlong :: tlong :: nil)
                                                  tvoid cc_default))
                                                ((Eaddrof
                                                   (Evar _cg (Tstruct _secp256k1_uint128 noattr))
                                                   (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                                 (Etempvar _q tlong) ::
                                                 (Etempvar _fi tlong) :: nil))
                                              (Ssequence
                                                (Scall None
                                                  (Evar _secp256k1_i128_accum_mul 
                                                  (Tfunction
                                                    ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                     tlong :: tlong :: nil)
                                                    tvoid cc_default))
                                                  ((Eaddrof
                                                     (Evar _cg (Tstruct _secp256k1_uint128 noattr))
                                                     (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                                   (Etempvar _r tlong) ::
                                                   (Etempvar _gi tlong) ::
                                                   nil))
                                                (Ssequence
                                                  (Ssequence
                                                    (Scall (Some _t'1)
                                                      (Evar _secp256k1_i128_to_u64 
                                                      (Tfunction
                                                        ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                         nil) tulong
                                                        cc_default))
                                                      ((Eaddrof
                                                         (Evar _cf (Tstruct _secp256k1_uint128 noattr))
                                                         (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                                       nil))
                                                    (Sassign
                                                      (Ederef
                                                        (Ebinop Oadd
                                                          (Efield
                                                            (Ederef
                                                              (Etempvar _f (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                                              (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                            _v
                                                            (tarray tlong 9))
                                                          (Ebinop Osub
                                                            (Etempvar _i tint)
                                                            (Econst_int (Int.repr 1) tint)
                                                            tint)
                                                          (tptr tlong))
                                                        tlong)
                                                      (Ebinop Oand
                                                        (Etempvar _t'1 tulong)
                                                        (Etempvar _M62 tulong)
                                                        tulong)))
                                                  (Ssequence
                                                    (Scall None
                                                      (Evar _secp256k1_i128_rshift 
                                                      (Tfunction
                                                        ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                         tuint :: nil) tvoid
                                                        cc_default))
                                                      ((Eaddrof
                                                         (Evar _cf (Tstruct _secp256k1_uint128 noattr))
                                                         (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                                       (Econst_int (Int.repr 62) tint) ::
                                                       nil))
                                                    (Ssequence
                                                      (Ssequence
                                                        (Scall (Some _t'2)
                                                          (Evar _secp256k1_i128_to_u64 
                                                          (Tfunction
                                                            ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                             nil) tulong
                                                            cc_default))
                                                          ((Eaddrof
                                                             (Evar _cg (Tstruct _secp256k1_uint128 noattr))
                                                             (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                                           nil))
                                                        (Sassign
                                                          (Ederef
                                                            (Ebinop Oadd
                                                              (Efield
                                                                (Ederef
                                                                  (Etempvar _g (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                                                  (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                                _v
                                                                (tarray tlong 9))
                                                              (Ebinop Osub
                                                                (Etempvar _i tint)
                                                                (Econst_int (Int.repr 1) tint)
                                                                tint)
                                                              (tptr tlong))
                                                            tlong)
                                                          (Ebinop Oand
                                                            (Etempvar _t'2 tulong)
                                                            (Etempvar _M62 tulong)
                                                            tulong)))
                                                      (Scall None
                                                        (Evar _secp256k1_i128_rshift 
                                                        (Tfunction
                                                          ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                           tuint :: nil)
                                                          tvoid cc_default))
                                                        ((Eaddrof
                                                           (Evar _cg (Tstruct _secp256k1_uint128 noattr))
                                                           (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                                         (Econst_int (Int.repr 62) tint) ::
                                                         nil))))))))))))
                                  (Sset _i
                                    (Ebinop Oadd (Etempvar _i tint)
                                      (Econst_int (Int.repr 1) tint) tint))))
                              (Ssequence
                                (Ssequence
                                  (Scall (Some _t'3)
                                    (Evar _secp256k1_i128_to_i64 (Tfunction
                                                                   ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                                    nil)
                                                                   tlong
                                                                   cc_default))
                                    ((Eaddrof
                                       (Evar _cf (Tstruct _secp256k1_uint128 noattr))
                                       (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                     nil))
                                  (Sassign
                                    (Ederef
                                      (Ebinop Oadd
                                        (Efield
                                          (Ederef
                                            (Etempvar _f (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                            (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                          _v (tarray tlong 9))
                                        (Econst_int (Int.repr 8) tint)
                                        (tptr tlong)) tlong)
                                    (Etempvar _t'3 tlong)))
                                (Ssequence
                                  (Scall (Some _t'4)
                                    (Evar _secp256k1_i128_to_i64 (Tfunction
                                                                   ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                                    nil)
                                                                   tlong
                                                                   cc_default))
                                    ((Eaddrof
                                       (Evar _cg (Tstruct _secp256k1_uint128 noattr))
                                       (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                     nil))
                                  (Sassign
                                    (Ederef
                                      (Ebinop Oadd
                                        (Efield
                                          (Ederef
                                            (Etempvar _g (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                            (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                          _v (tarray tlong 9))
                                        (Econst_int (Int.repr 8) tint)
                                        (tptr tlong)) tlong)
                                    (Etempvar _t'4 tlong)))))))))))))))))))
|}.

Definition f_secp256k1_modinv64_521_update_fg_62_var := {|
  fn_return := tvoid;
  fn_callconv := cc_default;
  fn_params := ((_len, tint) ::
                (_f,
                 (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                (_g,
                 (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                (_t, (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr))) ::
                nil);
  fn_vars := ((_cf, (Tstruct _secp256k1_uint128 noattr)) ::
              (_cg, (Tstruct _secp256k1_uint128 noattr)) :: nil);
  fn_temps := ((_M62, tulong) :: (_u, tlong) :: (_v, tlong) :: (_q, tlong) ::
               (_r, tlong) :: (_fi, tlong) :: (_gi, tlong) :: (_i, tint) ::
               (_t'4, tlong) :: (_t'3, tlong) :: (_t'2, tulong) ::
               (_t'1, tulong) :: nil);
  fn_body :=
(Ssequence
  (Sset _M62
    (Ebinop Oshr (Econst_long (Int64.repr (-1)) tulong)
      (Econst_int (Int.repr 2) tint) tulong))
  (Ssequence
    (Sset _u
      (Efield
        (Ederef
          (Etempvar _t (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)))
          (Tstruct _secp256k1_modinv64_trans2x2 noattr)) _u tlong))
    (Ssequence
      (Sset _v
        (Efield
          (Ederef
            (Etempvar _t (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)))
            (Tstruct _secp256k1_modinv64_trans2x2 noattr)) _v tlong))
      (Ssequence
        (Sset _q
          (Efield
            (Ederef
              (Etempvar _t (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)))
              (Tstruct _secp256k1_modinv64_trans2x2 noattr)) _q tlong))
        (Ssequence
          (Sset _r
            (Efield
              (Ederef
                (Etempvar _t (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)))
                (Tstruct _secp256k1_modinv64_trans2x2 noattr)) _r tlong))
          (Ssequence
            (Ssequence
              (Sset _i (Econst_int (Int.repr 0) tint))
              (Sloop
                (Sifthenelse (Ebinop Olt (Etempvar _i tint)
                               (Etempvar _len tint) tint)
                  Sskip
                  Sbreak)
                (Sset _i
                  (Ebinop Oadd (Etempvar _i tint)
                    (Econst_int (Int.repr 1) tint) tint))))
            (Ssequence
              (Sset _fi
                (Ederef
                  (Ebinop Oadd
                    (Efield
                      (Ederef
                        (Etempvar _f (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                        (Tstruct _secp256k1_modinv64_521_signed62 noattr)) _v
                      (tarray tlong 9)) (Econst_int (Int.repr 0) tint)
                    (tptr tlong)) tlong))
              (Ssequence
                (Sset _gi
                  (Ederef
                    (Ebinop Oadd
                      (Efield
                        (Ederef
                          (Etempvar _g (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                          (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                        _v (tarray tlong 9)) (Econst_int (Int.repr 0) tint)
                      (tptr tlong)) tlong))
                (Ssequence
                  (Scall None
                    (Evar _secp256k1_i128_mul (Tfunction
                                                ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                 tlong :: tlong :: nil) tvoid
                                                cc_default))
                    ((Eaddrof (Evar _cf (Tstruct _secp256k1_uint128 noattr))
                       (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                     (Etempvar _u tlong) :: (Etempvar _fi tlong) :: nil))
                  (Ssequence
                    (Scall None
                      (Evar _secp256k1_i128_accum_mul (Tfunction
                                                        ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                         tlong :: tlong ::
                                                         nil) tvoid
                                                        cc_default))
                      ((Eaddrof
                         (Evar _cf (Tstruct _secp256k1_uint128 noattr))
                         (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                       (Etempvar _v tlong) :: (Etempvar _gi tlong) :: nil))
                    (Ssequence
                      (Scall None
                        (Evar _secp256k1_i128_mul (Tfunction
                                                    ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                     tlong :: tlong :: nil)
                                                    tvoid cc_default))
                        ((Eaddrof
                           (Evar _cg (Tstruct _secp256k1_uint128 noattr))
                           (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                         (Etempvar _q tlong) :: (Etempvar _fi tlong) :: nil))
                      (Ssequence
                        (Scall None
                          (Evar _secp256k1_i128_accum_mul (Tfunction
                                                            ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                             tlong ::
                                                             tlong :: nil)
                                                            tvoid cc_default))
                          ((Eaddrof
                             (Evar _cg (Tstruct _secp256k1_uint128 noattr))
                             (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                           (Etempvar _r tlong) :: (Etempvar _gi tlong) ::
                           nil))
                        (Ssequence
                          (Scall None
                            (Evar _secp256k1_i128_rshift (Tfunction
                                                           ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                            tuint :: nil)
                                                           tvoid cc_default))
                            ((Eaddrof
                               (Evar _cf (Tstruct _secp256k1_uint128 noattr))
                               (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                             (Econst_int (Int.repr 62) tint) :: nil))
                          (Ssequence
                            (Scall None
                              (Evar _secp256k1_i128_rshift (Tfunction
                                                             ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                              tuint :: nil)
                                                             tvoid
                                                             cc_default))
                              ((Eaddrof
                                 (Evar _cg (Tstruct _secp256k1_uint128 noattr))
                                 (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                               (Econst_int (Int.repr 62) tint) :: nil))
                            (Ssequence
                              (Ssequence
                                (Sset _i (Econst_int (Int.repr 1) tint))
                                (Sloop
                                  (Ssequence
                                    (Sifthenelse (Ebinop Olt
                                                   (Etempvar _i tint)
                                                   (Etempvar _len tint) tint)
                                      Sskip
                                      Sbreak)
                                    (Ssequence
                                      (Sset _fi
                                        (Ederef
                                          (Ebinop Oadd
                                            (Efield
                                              (Ederef
                                                (Etempvar _f (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                                (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                              _v (tarray tlong 9))
                                            (Etempvar _i tint) (tptr tlong))
                                          tlong))
                                      (Ssequence
                                        (Sset _gi
                                          (Ederef
                                            (Ebinop Oadd
                                              (Efield
                                                (Ederef
                                                  (Etempvar _g (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                                  (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                _v (tarray tlong 9))
                                              (Etempvar _i tint)
                                              (tptr tlong)) tlong))
                                        (Ssequence
                                          (Scall None
                                            (Evar _secp256k1_i128_accum_mul 
                                            (Tfunction
                                              ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                               tlong :: tlong :: nil) tvoid
                                              cc_default))
                                            ((Eaddrof
                                               (Evar _cf (Tstruct _secp256k1_uint128 noattr))
                                               (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                             (Etempvar _u tlong) ::
                                             (Etempvar _fi tlong) :: nil))
                                          (Ssequence
                                            (Scall None
                                              (Evar _secp256k1_i128_accum_mul 
                                              (Tfunction
                                                ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                 tlong :: tlong :: nil) tvoid
                                                cc_default))
                                              ((Eaddrof
                                                 (Evar _cf (Tstruct _secp256k1_uint128 noattr))
                                                 (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                               (Etempvar _v tlong) ::
                                               (Etempvar _gi tlong) :: nil))
                                            (Ssequence
                                              (Scall None
                                                (Evar _secp256k1_i128_accum_mul 
                                                (Tfunction
                                                  ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                   tlong :: tlong :: nil)
                                                  tvoid cc_default))
                                                ((Eaddrof
                                                   (Evar _cg (Tstruct _secp256k1_uint128 noattr))
                                                   (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                                 (Etempvar _q tlong) ::
                                                 (Etempvar _fi tlong) :: nil))
                                              (Ssequence
                                                (Scall None
                                                  (Evar _secp256k1_i128_accum_mul 
                                                  (Tfunction
                                                    ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                     tlong :: tlong :: nil)
                                                    tvoid cc_default))
                                                  ((Eaddrof
                                                     (Evar _cg (Tstruct _secp256k1_uint128 noattr))
                                                     (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                                   (Etempvar _r tlong) ::
                                                   (Etempvar _gi tlong) ::
                                                   nil))
                                                (Ssequence
                                                  (Ssequence
                                                    (Scall (Some _t'1)
                                                      (Evar _secp256k1_i128_to_u64 
                                                      (Tfunction
                                                        ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                         nil) tulong
                                                        cc_default))
                                                      ((Eaddrof
                                                         (Evar _cf (Tstruct _secp256k1_uint128 noattr))
                                                         (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                                       nil))
                                                    (Sassign
                                                      (Ederef
                                                        (Ebinop Oadd
                                                          (Efield
                                                            (Ederef
                                                              (Etempvar _f (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                                              (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                            _v
                                                            (tarray tlong 9))
                                                          (Ebinop Osub
                                                            (Etempvar _i tint)
                                                            (Econst_int (Int.repr 1) tint)
                                                            tint)
                                                          (tptr tlong))
                                                        tlong)
                                                      (Ebinop Oand
                                                        (Etempvar _t'1 tulong)
                                                        (Etempvar _M62 tulong)
                                                        tulong)))
                                                  (Ssequence
                                                    (Scall None
                                                      (Evar _secp256k1_i128_rshift 
                                                      (Tfunction
                                                        ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                         tuint :: nil) tvoid
                                                        cc_default))
                                                      ((Eaddrof
                                                         (Evar _cf (Tstruct _secp256k1_uint128 noattr))
                                                         (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                                       (Econst_int (Int.repr 62) tint) ::
                                                       nil))
                                                    (Ssequence
                                                      (Ssequence
                                                        (Scall (Some _t'2)
                                                          (Evar _secp256k1_i128_to_u64 
                                                          (Tfunction
                                                            ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                             nil) tulong
                                                            cc_default))
                                                          ((Eaddrof
                                                             (Evar _cg (Tstruct _secp256k1_uint128 noattr))
                                                             (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                                           nil))
                                                        (Sassign
                                                          (Ederef
                                                            (Ebinop Oadd
                                                              (Efield
                                                                (Ederef
                                                                  (Etempvar _g (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                                                  (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                                _v
                                                                (tarray tlong 9))
                                                              (Ebinop Osub
                                                                (Etempvar _i tint)
                                                                (Econst_int (Int.repr 1) tint)
                                                                tint)
                                                              (tptr tlong))
                                                            tlong)
                                                          (Ebinop Oand
                                                            (Etempvar _t'2 tulong)
                                                            (Etempvar _M62 tulong)
                                                            tulong)))
                                                      (Scall None
                                                        (Evar _secp256k1_i128_rshift 
                                                        (Tfunction
                                                          ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                           tuint :: nil)
                                                          tvoid cc_default))
                                                        ((Eaddrof
                                                           (Evar _cg (Tstruct _secp256k1_uint128 noattr))
                                                           (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                                         (Econst_int (Int.repr 62) tint) ::
                                                         nil))))))))))))
                                  (Sset _i
                                    (Ebinop Oadd (Etempvar _i tint)
                                      (Econst_int (Int.repr 1) tint) tint))))
                              (Ssequence
                                (Ssequence
                                  (Scall (Some _t'3)
                                    (Evar _secp256k1_i128_to_i64 (Tfunction
                                                                   ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                                    nil)
                                                                   tlong
                                                                   cc_default))
                                    ((Eaddrof
                                       (Evar _cf (Tstruct _secp256k1_uint128 noattr))
                                       (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                     nil))
                                  (Sassign
                                    (Ederef
                                      (Ebinop Oadd
                                        (Efield
                                          (Ederef
                                            (Etempvar _f (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                            (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                          _v (tarray tlong 9))
                                        (Ebinop Osub (Etempvar _len tint)
                                          (Econst_int (Int.repr 1) tint)
                                          tint) (tptr tlong)) tlong)
                                    (Etempvar _t'3 tlong)))
                                (Ssequence
                                  (Scall (Some _t'4)
                                    (Evar _secp256k1_i128_to_i64 (Tfunction
                                                                   ((tptr (Tstruct _secp256k1_uint128 noattr)) ::
                                                                    nil)
                                                                   tlong
                                                                   cc_default))
                                    ((Eaddrof
                                       (Evar _cg (Tstruct _secp256k1_uint128 noattr))
                                       (tptr (Tstruct _secp256k1_uint128 noattr))) ::
                                     nil))
                                  (Sassign
                                    (Ederef
                                      (Ebinop Oadd
                                        (Efield
                                          (Ederef
                                            (Etempvar _g (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)))
                                            (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                          _v (tarray tlong 9))
                                        (Ebinop Osub (Etempvar _len tint)
                                          (Econst_int (Int.repr 1) tint)
                                          tint) (tptr tlong)) tlong)
                                    (Etempvar _t'4 tlong)))))))))))))))))))
|}.

Definition f_secp256k1_modinv64_521 := {|
  fn_return := tvoid;
  fn_callconv := cc_default;
  fn_params := ((_x,
                 (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                (_modinfo,
                 (tptr (Tstruct _secp256k1_modinv64_521_modinfo noattr))) ::
                nil);
  fn_vars := ((_d, (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
              (_e, (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
              (_f, (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
              (_g, (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
              (_t, (Tstruct _secp256k1_modinv64_trans2x2 noattr)) :: nil);
  fn_temps := ((_i, tint) :: (_zeta, tlong) :: (_t'1, tlong) ::
               (_t'4, tlong) :: (_t'3, tlong) :: (_t'2, tlong) :: nil);
  fn_body :=
(Ssequence
  (Sassign
    (Ederef
      (Ebinop Oadd
        (Efield (Evar _d (Tstruct _secp256k1_modinv64_521_signed62 noattr))
          _v (tarray tlong 9)) (Econst_int (Int.repr 0) tint) (tptr tlong))
      tlong) (Econst_int (Int.repr 0) tint))
  (Ssequence
    (Sassign
      (Ederef
        (Ebinop Oadd
          (Efield (Evar _d (Tstruct _secp256k1_modinv64_521_signed62 noattr))
            _v (tarray tlong 9)) (Econst_int (Int.repr 1) tint) (tptr tlong))
        tlong) (Econst_int (Int.repr 0) tint))
    (Ssequence
      (Sassign
        (Ederef
          (Ebinop Oadd
            (Efield
              (Evar _d (Tstruct _secp256k1_modinv64_521_signed62 noattr)) _v
              (tarray tlong 9)) (Econst_int (Int.repr 2) tint) (tptr tlong))
          tlong) (Econst_int (Int.repr 0) tint))
      (Ssequence
        (Sassign
          (Ederef
            (Ebinop Oadd
              (Efield
                (Evar _d (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                _v (tarray tlong 9)) (Econst_int (Int.repr 3) tint)
              (tptr tlong)) tlong) (Econst_int (Int.repr 0) tint))
        (Ssequence
          (Sassign
            (Ederef
              (Ebinop Oadd
                (Efield
                  (Evar _d (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                  _v (tarray tlong 9)) (Econst_int (Int.repr 4) tint)
                (tptr tlong)) tlong) (Econst_int (Int.repr 0) tint))
          (Ssequence
            (Sassign
              (Ederef
                (Ebinop Oadd
                  (Efield
                    (Evar _d (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                    _v (tarray tlong 9)) (Econst_int (Int.repr 5) tint)
                  (tptr tlong)) tlong) (Econst_int (Int.repr 0) tint))
            (Ssequence
              (Sassign
                (Ederef
                  (Ebinop Oadd
                    (Efield
                      (Evar _d (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                      _v (tarray tlong 9)) (Econst_int (Int.repr 6) tint)
                    (tptr tlong)) tlong) (Econst_int (Int.repr 0) tint))
              (Ssequence
                (Sassign
                  (Ederef
                    (Ebinop Oadd
                      (Efield
                        (Evar _d (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                        _v (tarray tlong 9)) (Econst_int (Int.repr 7) tint)
                      (tptr tlong)) tlong) (Econst_int (Int.repr 0) tint))
                (Ssequence
                  (Sassign
                    (Ederef
                      (Ebinop Oadd
                        (Efield
                          (Evar _d (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                          _v (tarray tlong 9)) (Econst_int (Int.repr 8) tint)
                        (tptr tlong)) tlong) (Econst_int (Int.repr 0) tint))
                  (Ssequence
                    (Sassign
                      (Ederef
                        (Ebinop Oadd
                          (Efield
                            (Evar _e (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                            _v (tarray tlong 9))
                          (Econst_int (Int.repr 0) tint) (tptr tlong)) tlong)
                      (Econst_int (Int.repr 1) tint))
                    (Ssequence
                      (Sassign
                        (Ederef
                          (Ebinop Oadd
                            (Efield
                              (Evar _e (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                              _v (tarray tlong 9))
                            (Econst_int (Int.repr 1) tint) (tptr tlong))
                          tlong) (Econst_int (Int.repr 0) tint))
                      (Ssequence
                        (Sassign
                          (Ederef
                            (Ebinop Oadd
                              (Efield
                                (Evar _e (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                _v (tarray tlong 9))
                              (Econst_int (Int.repr 2) tint) (tptr tlong))
                            tlong) (Econst_int (Int.repr 0) tint))
                        (Ssequence
                          (Sassign
                            (Ederef
                              (Ebinop Oadd
                                (Efield
                                  (Evar _e (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                  _v (tarray tlong 9))
                                (Econst_int (Int.repr 3) tint) (tptr tlong))
                              tlong) (Econst_int (Int.repr 0) tint))
                          (Ssequence
                            (Sassign
                              (Ederef
                                (Ebinop Oadd
                                  (Efield
                                    (Evar _e (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                    _v (tarray tlong 9))
                                  (Econst_int (Int.repr 4) tint)
                                  (tptr tlong)) tlong)
                              (Econst_int (Int.repr 0) tint))
                            (Ssequence
                              (Sassign
                                (Ederef
                                  (Ebinop Oadd
                                    (Efield
                                      (Evar _e (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                      _v (tarray tlong 9))
                                    (Econst_int (Int.repr 5) tint)
                                    (tptr tlong)) tlong)
                                (Econst_int (Int.repr 0) tint))
                              (Ssequence
                                (Sassign
                                  (Ederef
                                    (Ebinop Oadd
                                      (Efield
                                        (Evar _e (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                        _v (tarray tlong 9))
                                      (Econst_int (Int.repr 6) tint)
                                      (tptr tlong)) tlong)
                                  (Econst_int (Int.repr 0) tint))
                                (Ssequence
                                  (Sassign
                                    (Ederef
                                      (Ebinop Oadd
                                        (Efield
                                          (Evar _e (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                          _v (tarray tlong 9))
                                        (Econst_int (Int.repr 7) tint)
                                        (tptr tlong)) tlong)
                                    (Econst_int (Int.repr 0) tint))
                                  (Ssequence
                                    (Sassign
                                      (Ederef
                                        (Ebinop Oadd
                                          (Efield
                                            (Evar _e (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                            _v (tarray tlong 9))
                                          (Econst_int (Int.repr 8) tint)
                                          (tptr tlong)) tlong)
                                      (Econst_int (Int.repr 0) tint))
                                    (Ssequence
                                      (Sset _zeta
                                        (Ecast
                                          (Eunop Oneg
                                            (Econst_int (Int.repr 1) tint)
                                            tint) tlong))
                                      (Ssequence
                                        (Scall None
                                          (Evar _secp256k1_modinv64_521_signed62_copy 
                                          (Tfunction
                                            ((tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
                                             (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
                                             nil) tvoid cc_default))
                                          ((Eaddrof
                                             (Evar _f (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                             (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                                           (Eaddrof
                                             (Efield
                                               (Ederef
                                                 (Etempvar _modinfo (tptr (Tstruct _secp256k1_modinv64_521_modinfo noattr)))
                                                 (Tstruct _secp256k1_modinv64_521_modinfo noattr))
                                               _modulus
                                               (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                             (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                                           nil))
                                        (Ssequence
                                          (Scall None
                                            (Evar _secp256k1_modinv64_521_signed62_copy 
                                            (Tfunction
                                              ((tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
                                               (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
                                               nil) tvoid cc_default))
                                            ((Eaddrof
                                               (Evar _g (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                               (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                                             (Etempvar _x (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                                             nil))
                                          (Ssequence
                                            (Ssequence
                                              (Sset _i
                                                (Econst_int (Int.repr 0) tint))
                                              (Sloop
                                                (Ssequence
                                                  (Sifthenelse (Ebinop Olt
                                                                 (Etempvar _i tint)
                                                                 (Econst_int (Int.repr 20) tint)
                                                                 tint)
                                                    Sskip
                                                    Sbreak)
                                                  (Ssequence
                                                    (Ssequence
                                                      (Ssequence
                                                        (Sset _t'3
                                                          (Ederef
                                                            (Ebinop Oadd
                                                              (Efield
                                                                (Evar _f (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                                _v
                                                                (tarray tlong 9))
                                                              (Econst_int (Int.repr 0) tint)
                                                              (tptr tlong))
                                                            tlong))
                                                        (Ssequence
                                                          (Sset _t'4
                                                            (Ederef
                                                              (Ebinop Oadd
                                                                (Efield
                                                                  (Evar _g (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                                  _v
                                                                  (tarray tlong 9))
                                                                (Econst_int (Int.repr 0) tint)
                                                                (tptr tlong))
                                                              tlong))
                                                          (Scall (Some _t'1)
                                                            (Evar _secp256k1_modinv64_521_divsteps_61 
                                                            (Tfunction
                                                              (tlong ::
                                                               tulong ::
                                                               tulong ::
                                                               (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)) ::
                                                               nil) tlong
                                                              cc_default))
                                                            ((Etempvar _zeta tlong) ::
                                                             (Etempvar _t'3 tlong) ::
                                                             (Etempvar _t'4 tlong) ::
                                                             (Eaddrof
                                                               (Evar _t (Tstruct _secp256k1_modinv64_trans2x2 noattr))
                                                               (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr))) ::
                                                             nil))))
                                                      (Sset _zeta
                                                        (Etempvar _t'1 tlong)))
                                                    (Ssequence
                                                      (Scall None
                                                        (Evar _secp256k1_modinv64_521_update_de_62 
                                                        (Tfunction
                                                          ((tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
                                                           (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
                                                           (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)) ::
                                                           (tptr (Tstruct _secp256k1_modinv64_521_modinfo noattr)) ::
                                                           nil) tvoid
                                                          cc_default))
                                                        ((Eaddrof
                                                           (Evar _d (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                           (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                                                         (Eaddrof
                                                           (Evar _e (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                           (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                                                         (Eaddrof
                                                           (Evar _t (Tstruct _secp256k1_modinv64_trans2x2 noattr))
                                                           (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr))) ::
                                                         (Etempvar _modinfo (tptr (Tstruct _secp256k1_modinv64_521_modinfo noattr))) ::
                                                         nil))
                                                      (Scall None
                                                        (Evar _secp256k1_modinv64_521_update_fg_62 
                                                        (Tfunction
                                                          ((tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
                                                           (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
                                                           (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)) ::
                                                           nil) tvoid
                                                          cc_default))
                                                        ((Eaddrof
                                                           (Evar _f (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                           (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                                                         (Eaddrof
                                                           (Evar _g (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                           (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                                                         (Eaddrof
                                                           (Evar _t (Tstruct _secp256k1_modinv64_trans2x2 noattr))
                                                           (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr))) ::
                                                         nil)))))
                                                (Sset _i
                                                  (Ebinop Oadd
                                                    (Etempvar _i tint)
                                                    (Econst_int (Int.repr 1) tint)
                                                    tint))))
                                            (Ssequence
                                              (Ssequence
                                                (Sset _t'2
                                                  (Ederef
                                                    (Ebinop Oadd
                                                      (Efield
                                                        (Evar _f (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                        _v (tarray tlong 9))
                                                      (Econst_int (Int.repr 8) tint)
                                                      (tptr tlong)) tlong))
                                                (Scall None
                                                  (Evar _secp256k1_modinv64_521_normalize_62 
                                                  (Tfunction
                                                    ((tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
                                                     tlong ::
                                                     (tptr (Tstruct _secp256k1_modinv64_521_modinfo noattr)) ::
                                                     nil) tvoid cc_default))
                                                  ((Eaddrof
                                                     (Evar _d (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                     (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                                                   (Etempvar _t'2 tlong) ::
                                                   (Etempvar _modinfo (tptr (Tstruct _secp256k1_modinv64_521_modinfo noattr))) ::
                                                   nil)))
                                              (Scall None
                                                (Evar _secp256k1_modinv64_521_signed62_copy 
                                                (Tfunction
                                                  ((tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
                                                   (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
                                                   nil) tvoid cc_default))
                                                ((Etempvar _x (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                                                 (Eaddrof
                                                   (Evar _d (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                   (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                                                 nil)))))))))))))))))))))))))
|}.

Definition f_secp256k1_modinv64_521_var := {|
  fn_return := tvoid;
  fn_callconv := cc_default;
  fn_params := ((_x,
                 (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                (_modinfo,
                 (tptr (Tstruct _secp256k1_modinv64_521_modinfo noattr))) ::
                nil);
  fn_vars := ((_d, (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
              (_e, (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
              (_f, (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
              (_g, (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
              (_t, (Tstruct _secp256k1_modinv64_trans2x2 noattr)) :: nil);
  fn_temps := ((_j, tint) :: (_len, tint) :: (_eta, tlong) ::
               (_cond, tlong) :: (_fn, tlong) :: (_gn, tlong) ::
               (_t'1, tlong) :: (_t'8, tlong) :: (_t'7, tlong) ::
               (_t'6, tlong) :: (_t'5, tlong) :: (_t'4, tlong) ::
               (_t'3, tlong) :: (_t'2, tlong) :: nil);
  fn_body :=
(Ssequence
  (Sassign
    (Ederef
      (Ebinop Oadd
        (Efield (Evar _d (Tstruct _secp256k1_modinv64_521_signed62 noattr))
          _v (tarray tlong 9)) (Econst_int (Int.repr 0) tint) (tptr tlong))
      tlong) (Econst_int (Int.repr 0) tint))
  (Ssequence
    (Sassign
      (Ederef
        (Ebinop Oadd
          (Efield (Evar _d (Tstruct _secp256k1_modinv64_521_signed62 noattr))
            _v (tarray tlong 9)) (Econst_int (Int.repr 1) tint) (tptr tlong))
        tlong) (Econst_int (Int.repr 0) tint))
    (Ssequence
      (Sassign
        (Ederef
          (Ebinop Oadd
            (Efield
              (Evar _d (Tstruct _secp256k1_modinv64_521_signed62 noattr)) _v
              (tarray tlong 9)) (Econst_int (Int.repr 2) tint) (tptr tlong))
          tlong) (Econst_int (Int.repr 0) tint))
      (Ssequence
        (Sassign
          (Ederef
            (Ebinop Oadd
              (Efield
                (Evar _d (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                _v (tarray tlong 9)) (Econst_int (Int.repr 3) tint)
              (tptr tlong)) tlong) (Econst_int (Int.repr 0) tint))
        (Ssequence
          (Sassign
            (Ederef
              (Ebinop Oadd
                (Efield
                  (Evar _d (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                  _v (tarray tlong 9)) (Econst_int (Int.repr 4) tint)
                (tptr tlong)) tlong) (Econst_int (Int.repr 0) tint))
          (Ssequence
            (Sassign
              (Ederef
                (Ebinop Oadd
                  (Efield
                    (Evar _d (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                    _v (tarray tlong 9)) (Econst_int (Int.repr 5) tint)
                  (tptr tlong)) tlong) (Econst_int (Int.repr 0) tint))
            (Ssequence
              (Sassign
                (Ederef
                  (Ebinop Oadd
                    (Efield
                      (Evar _d (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                      _v (tarray tlong 9)) (Econst_int (Int.repr 6) tint)
                    (tptr tlong)) tlong) (Econst_int (Int.repr 0) tint))
              (Ssequence
                (Sassign
                  (Ederef
                    (Ebinop Oadd
                      (Efield
                        (Evar _d (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                        _v (tarray tlong 9)) (Econst_int (Int.repr 7) tint)
                      (tptr tlong)) tlong) (Econst_int (Int.repr 0) tint))
                (Ssequence
                  (Sassign
                    (Ederef
                      (Ebinop Oadd
                        (Efield
                          (Evar _d (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                          _v (tarray tlong 9)) (Econst_int (Int.repr 8) tint)
                        (tptr tlong)) tlong) (Econst_int (Int.repr 0) tint))
                  (Ssequence
                    (Sassign
                      (Ederef
                        (Ebinop Oadd
                          (Efield
                            (Evar _e (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                            _v (tarray tlong 9))
                          (Econst_int (Int.repr 0) tint) (tptr tlong)) tlong)
                      (Econst_int (Int.repr 1) tint))
                    (Ssequence
                      (Sassign
                        (Ederef
                          (Ebinop Oadd
                            (Efield
                              (Evar _e (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                              _v (tarray tlong 9))
                            (Econst_int (Int.repr 1) tint) (tptr tlong))
                          tlong) (Econst_int (Int.repr 0) tint))
                      (Ssequence
                        (Sassign
                          (Ederef
                            (Ebinop Oadd
                              (Efield
                                (Evar _e (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                _v (tarray tlong 9))
                              (Econst_int (Int.repr 2) tint) (tptr tlong))
                            tlong) (Econst_int (Int.repr 0) tint))
                        (Ssequence
                          (Sassign
                            (Ederef
                              (Ebinop Oadd
                                (Efield
                                  (Evar _e (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                  _v (tarray tlong 9))
                                (Econst_int (Int.repr 3) tint) (tptr tlong))
                              tlong) (Econst_int (Int.repr 0) tint))
                          (Ssequence
                            (Sassign
                              (Ederef
                                (Ebinop Oadd
                                  (Efield
                                    (Evar _e (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                    _v (tarray tlong 9))
                                  (Econst_int (Int.repr 4) tint)
                                  (tptr tlong)) tlong)
                              (Econst_int (Int.repr 0) tint))
                            (Ssequence
                              (Sassign
                                (Ederef
                                  (Ebinop Oadd
                                    (Efield
                                      (Evar _e (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                      _v (tarray tlong 9))
                                    (Econst_int (Int.repr 5) tint)
                                    (tptr tlong)) tlong)
                                (Econst_int (Int.repr 0) tint))
                              (Ssequence
                                (Sassign
                                  (Ederef
                                    (Ebinop Oadd
                                      (Efield
                                        (Evar _e (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                        _v (tarray tlong 9))
                                      (Econst_int (Int.repr 6) tint)
                                      (tptr tlong)) tlong)
                                  (Econst_int (Int.repr 0) tint))
                                (Ssequence
                                  (Sassign
                                    (Ederef
                                      (Ebinop Oadd
                                        (Efield
                                          (Evar _e (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                          _v (tarray tlong 9))
                                        (Econst_int (Int.repr 7) tint)
                                        (tptr tlong)) tlong)
                                    (Econst_int (Int.repr 0) tint))
                                  (Ssequence
                                    (Sassign
                                      (Ederef
                                        (Ebinop Oadd
                                          (Efield
                                            (Evar _e (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                            _v (tarray tlong 9))
                                          (Econst_int (Int.repr 8) tint)
                                          (tptr tlong)) tlong)
                                      (Econst_int (Int.repr 0) tint))
                                    (Ssequence
                                      (Sset _len
                                        (Econst_int (Int.repr 9) tint))
                                      (Ssequence
                                        (Sset _eta
                                          (Ecast
                                            (Eunop Oneg
                                              (Econst_int (Int.repr 1) tint)
                                              tint) tlong))
                                        (Ssequence
                                          (Scall None
                                            (Evar _secp256k1_modinv64_521_signed62_copy 
                                            (Tfunction
                                              ((tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
                                               (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
                                               nil) tvoid cc_default))
                                            ((Eaddrof
                                               (Evar _f (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                               (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                                             (Eaddrof
                                               (Efield
                                                 (Ederef
                                                   (Etempvar _modinfo (tptr (Tstruct _secp256k1_modinv64_521_modinfo noattr)))
                                                   (Tstruct _secp256k1_modinv64_521_modinfo noattr))
                                                 _modulus
                                                 (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                               (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                                             nil))
                                          (Ssequence
                                            (Scall None
                                              (Evar _secp256k1_modinv64_521_signed62_copy 
                                              (Tfunction
                                                ((tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
                                                 (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
                                                 nil) tvoid cc_default))
                                              ((Eaddrof
                                                 (Evar _g (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                 (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                                               (Etempvar _x (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                                               nil))
                                            (Ssequence
                                              (Sloop
                                                (Ssequence
                                                  Sskip
                                                  (Ssequence
                                                    (Ssequence
                                                      (Ssequence
                                                        (Sset _t'7
                                                          (Ederef
                                                            (Ebinop Oadd
                                                              (Efield
                                                                (Evar _f (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                                _v
                                                                (tarray tlong 9))
                                                              (Econst_int (Int.repr 0) tint)
                                                              (tptr tlong))
                                                            tlong))
                                                        (Ssequence
                                                          (Sset _t'8
                                                            (Ederef
                                                              (Ebinop Oadd
                                                                (Efield
                                                                  (Evar _g (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                                  _v
                                                                  (tarray tlong 9))
                                                                (Econst_int (Int.repr 0) tint)
                                                                (tptr tlong))
                                                              tlong))
                                                          (Scall (Some _t'1)
                                                            (Evar _secp256k1_modinv64_divsteps_62_var 
                                                            (Tfunction
                                                              (tlong ::
                                                               tulong ::
                                                               tulong ::
                                                               (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)) ::
                                                               nil) tlong
                                                              cc_default))
                                                            ((Etempvar _eta tlong) ::
                                                             (Etempvar _t'7 tlong) ::
                                                             (Etempvar _t'8 tlong) ::
                                                             (Eaddrof
                                                               (Evar _t (Tstruct _secp256k1_modinv64_trans2x2 noattr))
                                                               (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr))) ::
                                                             nil))))
                                                      (Sset _eta
                                                        (Etempvar _t'1 tlong)))
                                                    (Ssequence
                                                      (Scall None
                                                        (Evar _secp256k1_modinv64_521_update_de_62 
                                                        (Tfunction
                                                          ((tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
                                                           (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
                                                           (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)) ::
                                                           (tptr (Tstruct _secp256k1_modinv64_521_modinfo noattr)) ::
                                                           nil) tvoid
                                                          cc_default))
                                                        ((Eaddrof
                                                           (Evar _d (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                           (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                                                         (Eaddrof
                                                           (Evar _e (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                           (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                                                         (Eaddrof
                                                           (Evar _t (Tstruct _secp256k1_modinv64_trans2x2 noattr))
                                                           (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr))) ::
                                                         (Etempvar _modinfo (tptr (Tstruct _secp256k1_modinv64_521_modinfo noattr))) ::
                                                         nil))
                                                      (Ssequence
                                                        (Scall None
                                                          (Evar _secp256k1_modinv64_521_update_fg_62_var 
                                                          (Tfunction
                                                            (tint ::
                                                             (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
                                                             (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
                                                             (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr)) ::
                                                             nil) tvoid
                                                            cc_default))
                                                          ((Etempvar _len tint) ::
                                                           (Eaddrof
                                                             (Evar _f (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                             (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                                                           (Eaddrof
                                                             (Evar _g (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                             (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                                                           (Eaddrof
                                                             (Evar _t (Tstruct _secp256k1_modinv64_trans2x2 noattr))
                                                             (tptr (Tstruct _secp256k1_modinv64_trans2x2 noattr))) ::
                                                           nil))
                                                        (Ssequence
                                                          (Ssequence
                                                            (Sset _t'5
                                                              (Ederef
                                                                (Ebinop Oadd
                                                                  (Efield
                                                                    (Evar _g (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                                    _v
                                                                    (tarray tlong 9))
                                                                  (Econst_int (Int.repr 0) tint)
                                                                  (tptr tlong))
                                                                tlong))
                                                            (Sifthenelse 
                                                              (Ebinop Oeq
                                                                (Etempvar _t'5 tlong)
                                                                (Econst_int (Int.repr 0) tint)
                                                                tint)
                                                              (Ssequence
                                                                (Sset _cond
                                                                  (Ecast
                                                                    (Econst_int (Int.repr 0) tint)
                                                                    tlong))
                                                                (Ssequence
                                                                  (Ssequence
                                                                    (Sset _j
                                                                    (Econst_int (Int.repr 1) tint))
                                                                    (Sloop
                                                                    (Ssequence
                                                                    (Sifthenelse 
                                                                    (Ebinop Olt
                                                                    (Etempvar _j tint)
                                                                    (Etempvar _len tint)
                                                                    tint)
                                                                    Sskip
                                                                    Sbreak)
                                                                    (Ssequence
                                                                    (Sset _t'6
                                                                    (Ederef
                                                                    (Ebinop Oadd
                                                                    (Efield
                                                                    (Evar _g (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                                    _v
                                                                    (tarray tlong 9))
                                                                    (Etempvar _j tint)
                                                                    (tptr tlong))
                                                                    tlong))
                                                                    (Sset _cond
                                                                    (Ebinop Oor
                                                                    (Etempvar _cond tlong)
                                                                    (Etempvar _t'6 tlong)
                                                                    tlong))))
                                                                    (Sset _j
                                                                    (Ebinop Oadd
                                                                    (Etempvar _j tint)
                                                                    (Econst_int (Int.repr 1) tint)
                                                                    tint))))
                                                                  (Sifthenelse 
                                                                    (Ebinop Oeq
                                                                    (Etempvar _cond tlong)
                                                                    (Econst_int (Int.repr 0) tint)
                                                                    tint)
                                                                    Sbreak
                                                                    Sskip)))
                                                              Sskip))
                                                          (Ssequence
                                                            (Sset _fn
                                                              (Ederef
                                                                (Ebinop Oadd
                                                                  (Efield
                                                                    (Evar _f (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                                    _v
                                                                    (tarray tlong 9))
                                                                  (Ebinop Osub
                                                                    (Etempvar _len tint)
                                                                    (Econst_int (Int.repr 1) tint)
                                                                    tint)
                                                                  (tptr tlong))
                                                                tlong))
                                                            (Ssequence
                                                              (Sset _gn
                                                                (Ederef
                                                                  (Ebinop Oadd
                                                                    (Efield
                                                                    (Evar _g (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                                    _v
                                                                    (tarray tlong 9))
                                                                    (Ebinop Osub
                                                                    (Etempvar _len tint)
                                                                    (Econst_int (Int.repr 1) tint)
                                                                    tint)
                                                                    (tptr tlong))
                                                                  tlong))
                                                              (Ssequence
                                                                (Sset _cond
                                                                  (Ebinop Oshr
                                                                    (Ebinop Osub
                                                                    (Ecast
                                                                    (Etempvar _len tint)
                                                                    tlong)
                                                                    (Econst_int (Int.repr 2) tint)
                                                                    tlong)
                                                                    (Econst_int (Int.repr 63) tint)
                                                                    tlong))
                                                                (Ssequence
                                                                  (Sset _cond
                                                                    (Ebinop Oor
                                                                    (Etempvar _cond tlong)
                                                                    (Ebinop Oxor
                                                                    (Etempvar _fn tlong)
                                                                    (Ebinop Oshr
                                                                    (Etempvar _fn tlong)
                                                                    (Econst_int (Int.repr 63) tint)
                                                                    tlong)
                                                                    tlong)
                                                                    tlong))
                                                                  (Ssequence
                                                                    (Sset _cond
                                                                    (Ebinop Oor
                                                                    (Etempvar _cond tlong)
                                                                    (Ebinop Oxor
                                                                    (Etempvar _gn tlong)
                                                                    (Ebinop Oshr
                                                                    (Etempvar _gn tlong)
                                                                    (Econst_int (Int.repr 63) tint)
                                                                    tlong)
                                                                    tlong)
                                                                    tlong))
                                                                    (Sifthenelse 
                                                                    (Ebinop Oeq
                                                                    (Etempvar _cond tlong)
                                                                    (Econst_int (Int.repr 0) tint)
                                                                    tint)
                                                                    (Ssequence
                                                                    (Ssequence
                                                                    (Sset _t'4
                                                                    (Ederef
                                                                    (Ebinop Oadd
                                                                    (Efield
                                                                    (Evar _f (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                                    _v
                                                                    (tarray tlong 9))
                                                                    (Ebinop Osub
                                                                    (Etempvar _len tint)
                                                                    (Econst_int (Int.repr 2) tint)
                                                                    tint)
                                                                    (tptr tlong))
                                                                    tlong))
                                                                    (Sassign
                                                                    (Ederef
                                                                    (Ebinop Oadd
                                                                    (Efield
                                                                    (Evar _f (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                                    _v
                                                                    (tarray tlong 9))
                                                                    (Ebinop Osub
                                                                    (Etempvar _len tint)
                                                                    (Econst_int (Int.repr 2) tint)
                                                                    tint)
                                                                    (tptr tlong))
                                                                    tlong)
                                                                    (Ebinop Oor
                                                                    (Etempvar _t'4 tlong)
                                                                    (Ebinop Oshl
                                                                    (Ecast
                                                                    (Etempvar _fn tlong)
                                                                    tulong)
                                                                    (Econst_int (Int.repr 62) tint)
                                                                    tulong)
                                                                    tulong)))
                                                                    (Ssequence
                                                                    (Ssequence
                                                                    (Sset _t'3
                                                                    (Ederef
                                                                    (Ebinop Oadd
                                                                    (Efield
                                                                    (Evar _g (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                                    _v
                                                                    (tarray tlong 9))
                                                                    (Ebinop Osub
                                                                    (Etempvar _len tint)
                                                                    (Econst_int (Int.repr 2) tint)
                                                                    tint)
                                                                    (tptr tlong))
                                                                    tlong))
                                                                    (Sassign
                                                                    (Ederef
                                                                    (Ebinop Oadd
                                                                    (Efield
                                                                    (Evar _g (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                                    _v
                                                                    (tarray tlong 9))
                                                                    (Ebinop Osub
                                                                    (Etempvar _len tint)
                                                                    (Econst_int (Int.repr 2) tint)
                                                                    tint)
                                                                    (tptr tlong))
                                                                    tlong)
                                                                    (Ebinop Oor
                                                                    (Etempvar _t'3 tlong)
                                                                    (Ebinop Oshl
                                                                    (Ecast
                                                                    (Etempvar _gn tlong)
                                                                    tulong)
                                                                    (Econst_int (Int.repr 62) tint)
                                                                    tulong)
                                                                    tulong)))
                                                                    (Sset _len
                                                                    (Ebinop Osub
                                                                    (Etempvar _len tint)
                                                                    (Econst_int (Int.repr 1) tint)
                                                                    tint))))
                                                                    Sskip)))))))))))
                                                Sskip)
                                              (Ssequence
                                                (Ssequence
                                                  (Sset _t'2
                                                    (Ederef
                                                      (Ebinop Oadd
                                                        (Efield
                                                          (Evar _f (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                          _v
                                                          (tarray tlong 9))
                                                        (Ebinop Osub
                                                          (Etempvar _len tint)
                                                          (Econst_int (Int.repr 1) tint)
                                                          tint) (tptr tlong))
                                                      tlong))
                                                  (Scall None
                                                    (Evar _secp256k1_modinv64_521_normalize_62 
                                                    (Tfunction
                                                      ((tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
                                                       tlong ::
                                                       (tptr (Tstruct _secp256k1_modinv64_521_modinfo noattr)) ::
                                                       nil) tvoid cc_default))
                                                    ((Eaddrof
                                                       (Evar _d (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                       (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                                                     (Etempvar _t'2 tlong) ::
                                                     (Etempvar _modinfo (tptr (Tstruct _secp256k1_modinv64_521_modinfo noattr))) ::
                                                     nil)))
                                                (Scall None
                                                  (Evar _secp256k1_modinv64_521_signed62_copy 
                                                  (Tfunction
                                                    ((tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
                                                     (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr)) ::
                                                     nil) tvoid cc_default))
                                                  ((Etempvar _x (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                                                   (Eaddrof
                                                     (Evar _d (Tstruct _secp256k1_modinv64_521_signed62 noattr))
                                                     (tptr (Tstruct _secp256k1_modinv64_521_signed62 noattr))) ::
                                                   nil))))))))))))))))))))))))))
|}.

Definition v_secp521r1_verif_roots := {|
  gvar_info := (tarray (tptr (Tfunction nil tvoid cc_default)) 2);
  gvar_init := (Init_addrof _secp256k1_modinv64_521 (Ptrofs.repr 0) ::
                Init_addrof _secp256k1_modinv64_521_var (Ptrofs.repr 0) ::
                nil);
  gvar_readonly := true;
  gvar_volatile := false
|}.

Definition composites : list composite_definition :=
(Composite _secp256k1_uint128 Struct
   (Member_plain _lo tulong :: Member_plain _hi tulong :: nil)
   noattr ::
 Composite _secp256k1_modinv64_521_signed62 Struct
   (Member_plain _v (tarray tlong 9) :: nil)
   noattr ::
 Composite _secp256k1_modinv64_521_modinfo Struct
   (Member_plain _modulus (Tstruct _secp256k1_modinv64_521_signed62 noattr) ::
    Member_plain _modulus_inv62 tulong :: nil)
   noattr ::
 Composite _secp256k1_modinv64_trans2x2 Struct
   (Member_plain _u tlong :: Member_plain _v tlong ::
    Member_plain _q tlong :: Member_plain _r tlong :: nil)
   noattr :: nil).

Definition global_definitions : list (ident * globdef fundef type) :=
((___compcert_va_int32,
   Gfun(External (EF_runtime "__compcert_va_int32"
                   (mksignature (AST.Xptr :: nil) AST.Xint cc_default))
     ((tptr tvoid) :: nil) tuint cc_default)) ::
 (___compcert_va_int64,
   Gfun(External (EF_runtime "__compcert_va_int64"
                   (mksignature (AST.Xptr :: nil) AST.Xlong cc_default))
     ((tptr tvoid) :: nil) tulong cc_default)) ::
 (___compcert_va_float64,
   Gfun(External (EF_runtime "__compcert_va_float64"
                   (mksignature (AST.Xptr :: nil) AST.Xfloat cc_default))
     ((tptr tvoid) :: nil) tdouble cc_default)) ::
 (___compcert_va_composite,
   Gfun(External (EF_runtime "__compcert_va_composite"
                   (mksignature (AST.Xptr :: AST.Xlong :: nil) AST.Xptr
                     cc_default)) ((tptr tvoid) :: tulong :: nil)
     (tptr tvoid) cc_default)) ::
 (___compcert_i64_dtos,
   Gfun(External (EF_runtime "__compcert_i64_dtos"
                   (mksignature (AST.Xfloat :: nil) AST.Xlong cc_default))
     (tdouble :: nil) tlong cc_default)) ::
 (___compcert_i64_dtou,
   Gfun(External (EF_runtime "__compcert_i64_dtou"
                   (mksignature (AST.Xfloat :: nil) AST.Xlong cc_default))
     (tdouble :: nil) tulong cc_default)) ::
 (___compcert_i64_stod,
   Gfun(External (EF_runtime "__compcert_i64_stod"
                   (mksignature (AST.Xlong :: nil) AST.Xfloat cc_default))
     (tlong :: nil) tdouble cc_default)) ::
 (___compcert_i64_utod,
   Gfun(External (EF_runtime "__compcert_i64_utod"
                   (mksignature (AST.Xlong :: nil) AST.Xfloat cc_default))
     (tulong :: nil) tdouble cc_default)) ::
 (___compcert_i64_stof,
   Gfun(External (EF_runtime "__compcert_i64_stof"
                   (mksignature (AST.Xlong :: nil) AST.Xsingle cc_default))
     (tlong :: nil) tfloat cc_default)) ::
 (___compcert_i64_utof,
   Gfun(External (EF_runtime "__compcert_i64_utof"
                   (mksignature (AST.Xlong :: nil) AST.Xsingle cc_default))
     (tulong :: nil) tfloat cc_default)) ::
 (___compcert_i64_sdiv,
   Gfun(External (EF_runtime "__compcert_i64_sdiv"
                   (mksignature (AST.Xlong :: AST.Xlong :: nil) AST.Xlong
                     cc_default)) (tlong :: tlong :: nil) tlong cc_default)) ::
 (___compcert_i64_udiv,
   Gfun(External (EF_runtime "__compcert_i64_udiv"
                   (mksignature (AST.Xlong :: AST.Xlong :: nil) AST.Xlong
                     cc_default)) (tulong :: tulong :: nil) tulong
     cc_default)) ::
 (___compcert_i64_smod,
   Gfun(External (EF_runtime "__compcert_i64_smod"
                   (mksignature (AST.Xlong :: AST.Xlong :: nil) AST.Xlong
                     cc_default)) (tlong :: tlong :: nil) tlong cc_default)) ::
 (___compcert_i64_umod,
   Gfun(External (EF_runtime "__compcert_i64_umod"
                   (mksignature (AST.Xlong :: AST.Xlong :: nil) AST.Xlong
                     cc_default)) (tulong :: tulong :: nil) tulong
     cc_default)) ::
 (___compcert_i64_shl,
   Gfun(External (EF_runtime "__compcert_i64_shl"
                   (mksignature (AST.Xlong :: AST.Xint :: nil) AST.Xlong
                     cc_default)) (tlong :: tint :: nil) tlong cc_default)) ::
 (___compcert_i64_shr,
   Gfun(External (EF_runtime "__compcert_i64_shr"
                   (mksignature (AST.Xlong :: AST.Xint :: nil) AST.Xlong
                     cc_default)) (tulong :: tint :: nil) tulong cc_default)) ::
 (___compcert_i64_sar,
   Gfun(External (EF_runtime "__compcert_i64_sar"
                   (mksignature (AST.Xlong :: AST.Xint :: nil) AST.Xlong
                     cc_default)) (tlong :: tint :: nil) tlong cc_default)) ::
 (___compcert_i64_smulh,
   Gfun(External (EF_runtime "__compcert_i64_smulh"
                   (mksignature (AST.Xlong :: AST.Xlong :: nil) AST.Xlong
                     cc_default)) (tlong :: tlong :: nil) tlong cc_default)) ::
 (___compcert_i64_umulh,
   Gfun(External (EF_runtime "__compcert_i64_umulh"
                   (mksignature (AST.Xlong :: AST.Xlong :: nil) AST.Xlong
                     cc_default)) (tulong :: tulong :: nil) tulong
     cc_default)) ::
 (___builtin_ais_annot,
   Gfun(External (EF_builtin "__builtin_ais_annot"
                   (mksignature (AST.Xptr :: nil) AST.Xvoid
                     {|cc_vararg:=(Some 1); cc_unproto:=false; cc_structret:=false|}))
     ((tptr tschar) :: nil) tvoid
     {|cc_vararg:=(Some 1); cc_unproto:=false; cc_structret:=false|})) ::
 (___builtin_bswap64,
   Gfun(External (EF_builtin "__builtin_bswap64"
                   (mksignature (AST.Xlong :: nil) AST.Xlong cc_default))
     (tulong :: nil) tulong cc_default)) ::
 (___builtin_bswap,
   Gfun(External (EF_builtin "__builtin_bswap"
                   (mksignature (AST.Xint :: nil) AST.Xint cc_default))
     (tuint :: nil) tuint cc_default)) ::
 (___builtin_bswap32,
   Gfun(External (EF_builtin "__builtin_bswap32"
                   (mksignature (AST.Xint :: nil) AST.Xint cc_default))
     (tuint :: nil) tuint cc_default)) ::
 (___builtin_bswap16,
   Gfun(External (EF_builtin "__builtin_bswap16"
                   (mksignature (AST.Xint16unsigned :: nil)
                     AST.Xint16unsigned cc_default)) (tushort :: nil) tushort
     cc_default)) ::
 (___builtin_clz,
   Gfun(External (EF_builtin "__builtin_clz"
                   (mksignature (AST.Xint :: nil) AST.Xint cc_default))
     (tuint :: nil) tint cc_default)) ::
 (___builtin_clzl,
   Gfun(External (EF_builtin "__builtin_clzl"
                   (mksignature (AST.Xlong :: nil) AST.Xint cc_default))
     (tulong :: nil) tint cc_default)) ::
 (___builtin_clzll,
   Gfun(External (EF_builtin "__builtin_clzll"
                   (mksignature (AST.Xlong :: nil) AST.Xint cc_default))
     (tulong :: nil) tint cc_default)) ::
 (___builtin_ctz,
   Gfun(External (EF_builtin "__builtin_ctz"
                   (mksignature (AST.Xint :: nil) AST.Xint cc_default))
     (tuint :: nil) tint cc_default)) ::
 (___builtin_ctzl,
   Gfun(External (EF_builtin "__builtin_ctzl"
                   (mksignature (AST.Xlong :: nil) AST.Xint cc_default))
     (tulong :: nil) tint cc_default)) ::
 (___builtin_ctzll,
   Gfun(External (EF_builtin "__builtin_ctzll"
                   (mksignature (AST.Xlong :: nil) AST.Xint cc_default))
     (tulong :: nil) tint cc_default)) ::
 (___builtin_fabs,
   Gfun(External (EF_builtin "__builtin_fabs"
                   (mksignature (AST.Xfloat :: nil) AST.Xfloat cc_default))
     (tdouble :: nil) tdouble cc_default)) ::
 (___builtin_fabsf,
   Gfun(External (EF_builtin "__builtin_fabsf"
                   (mksignature (AST.Xsingle :: nil) AST.Xsingle cc_default))
     (tfloat :: nil) tfloat cc_default)) ::
 (___builtin_fsqrt,
   Gfun(External (EF_builtin "__builtin_fsqrt"
                   (mksignature (AST.Xfloat :: nil) AST.Xfloat cc_default))
     (tdouble :: nil) tdouble cc_default)) ::
 (___builtin_sqrt,
   Gfun(External (EF_builtin "__builtin_sqrt"
                   (mksignature (AST.Xfloat :: nil) AST.Xfloat cc_default))
     (tdouble :: nil) tdouble cc_default)) ::
 (___builtin_memcpy_aligned,
   Gfun(External (EF_builtin "__builtin_memcpy_aligned"
                   (mksignature
                     (AST.Xptr :: AST.Xptr :: AST.Xlong :: AST.Xlong :: nil)
                     AST.Xvoid cc_default))
     ((tptr tvoid) :: (tptr tvoid) :: tulong :: tulong :: nil) tvoid
     cc_default)) ::
 (___builtin_sel,
   Gfun(External (EF_builtin "__builtin_sel"
                   (mksignature (AST.Xbool :: nil) AST.Xvoid
                     {|cc_vararg:=(Some 1); cc_unproto:=false; cc_structret:=false|}))
     (tbool :: nil) tvoid
     {|cc_vararg:=(Some 1); cc_unproto:=false; cc_structret:=false|})) ::
 (___builtin_annot,
   Gfun(External (EF_builtin "__builtin_annot"
                   (mksignature (AST.Xptr :: nil) AST.Xvoid
                     {|cc_vararg:=(Some 1); cc_unproto:=false; cc_structret:=false|}))
     ((tptr tschar) :: nil) tvoid
     {|cc_vararg:=(Some 1); cc_unproto:=false; cc_structret:=false|})) ::
 (___builtin_annot_intval,
   Gfun(External (EF_builtin "__builtin_annot_intval"
                   (mksignature (AST.Xptr :: AST.Xint :: nil) AST.Xint
                     cc_default)) ((tptr tschar) :: tint :: nil) tint
     cc_default)) ::
 (___builtin_membar,
   Gfun(External (EF_builtin "__builtin_membar"
                   (mksignature nil AST.Xvoid cc_default)) nil tvoid
     cc_default)) ::
 (___builtin_va_start,
   Gfun(External (EF_builtin "__builtin_va_start"
                   (mksignature (AST.Xptr :: nil) AST.Xvoid cc_default))
     ((tptr tvoid) :: nil) tvoid cc_default)) ::
 (___builtin_va_arg,
   Gfun(External (EF_builtin "__builtin_va_arg"
                   (mksignature (AST.Xptr :: AST.Xint :: nil) AST.Xvoid
                     cc_default)) ((tptr tvoid) :: tuint :: nil) tvoid
     cc_default)) ::
 (___builtin_va_copy,
   Gfun(External (EF_builtin "__builtin_va_copy"
                   (mksignature (AST.Xptr :: AST.Xptr :: nil) AST.Xvoid
                     cc_default)) ((tptr tvoid) :: (tptr tvoid) :: nil) tvoid
     cc_default)) ::
 (___builtin_va_end,
   Gfun(External (EF_builtin "__builtin_va_end"
                   (mksignature (AST.Xptr :: nil) AST.Xvoid cc_default))
     ((tptr tvoid) :: nil) tvoid cc_default)) ::
 (___builtin_unreachable,
   Gfun(External (EF_builtin "__builtin_unreachable"
                   (mksignature nil AST.Xvoid cc_default)) nil tvoid
     cc_default)) ::
 (___builtin_expect,
   Gfun(External (EF_builtin "__builtin_expect"
                   (mksignature (AST.Xlong :: AST.Xlong :: nil) AST.Xlong
                     cc_default)) (tlong :: tlong :: nil) tlong cc_default)) ::
 (___builtin_fmax,
   Gfun(External (EF_builtin "__builtin_fmax"
                   (mksignature (AST.Xfloat :: AST.Xfloat :: nil) AST.Xfloat
                     cc_default)) (tdouble :: tdouble :: nil) tdouble
     cc_default)) ::
 (___builtin_fmin,
   Gfun(External (EF_builtin "__builtin_fmin"
                   (mksignature (AST.Xfloat :: AST.Xfloat :: nil) AST.Xfloat
                     cc_default)) (tdouble :: tdouble :: nil) tdouble
     cc_default)) ::
 (___builtin_fmadd,
   Gfun(External (EF_builtin "__builtin_fmadd"
                   (mksignature
                     (AST.Xfloat :: AST.Xfloat :: AST.Xfloat :: nil)
                     AST.Xfloat cc_default))
     (tdouble :: tdouble :: tdouble :: nil) tdouble cc_default)) ::
 (___builtin_fmsub,
   Gfun(External (EF_builtin "__builtin_fmsub"
                   (mksignature
                     (AST.Xfloat :: AST.Xfloat :: AST.Xfloat :: nil)
                     AST.Xfloat cc_default))
     (tdouble :: tdouble :: tdouble :: nil) tdouble cc_default)) ::
 (___builtin_fnmadd,
   Gfun(External (EF_builtin "__builtin_fnmadd"
                   (mksignature
                     (AST.Xfloat :: AST.Xfloat :: AST.Xfloat :: nil)
                     AST.Xfloat cc_default))
     (tdouble :: tdouble :: tdouble :: nil) tdouble cc_default)) ::
 (___builtin_fnmsub,
   Gfun(External (EF_builtin "__builtin_fnmsub"
                   (mksignature
                     (AST.Xfloat :: AST.Xfloat :: AST.Xfloat :: nil)
                     AST.Xfloat cc_default))
     (tdouble :: tdouble :: tdouble :: nil) tdouble cc_default)) ::
 (___builtin_read16_reversed,
   Gfun(External (EF_builtin "__builtin_read16_reversed"
                   (mksignature (AST.Xptr :: nil) AST.Xint16unsigned
                     cc_default)) ((tptr tushort) :: nil) tushort
     cc_default)) ::
 (___builtin_read32_reversed,
   Gfun(External (EF_builtin "__builtin_read32_reversed"
                   (mksignature (AST.Xptr :: nil) AST.Xint cc_default))
     ((tptr tuint) :: nil) tuint cc_default)) ::
 (___builtin_write16_reversed,
   Gfun(External (EF_builtin "__builtin_write16_reversed"
                   (mksignature (AST.Xptr :: AST.Xint16unsigned :: nil)
                     AST.Xvoid cc_default))
     ((tptr tushort) :: tushort :: nil) tvoid cc_default)) ::
 (___builtin_write32_reversed,
   Gfun(External (EF_builtin "__builtin_write32_reversed"
                   (mksignature (AST.Xptr :: AST.Xint :: nil) AST.Xvoid
                     cc_default)) ((tptr tuint) :: tuint :: nil) tvoid
     cc_default)) ::
 (___builtin_debug,
   Gfun(External (EF_external "__builtin_debug"
                   (mksignature (AST.Xint :: nil) AST.Xvoid
                     {|cc_vararg:=(Some 1); cc_unproto:=false; cc_structret:=false|}))
     (tint :: nil) tvoid
     {|cc_vararg:=(Some 1); cc_unproto:=false; cc_structret:=false|})) ::
 (_debruijn, Gvar v_debruijn) ::
 (_secp256k1_ctz64_var_debruijn, Gfun(Internal f_secp256k1_ctz64_var_debruijn)) ::
 (_secp256k1_ctz64_var, Gfun(Internal f_secp256k1_ctz64_var)) ::
 (_secp256k1_mul128, Gfun(Internal f_secp256k1_mul128)) ::
 (_secp256k1_i128_mul, Gfun(Internal f_secp256k1_i128_mul)) ::
 (_secp256k1_i128_accum_mul, Gfun(Internal f_secp256k1_i128_accum_mul)) ::
 (_secp256k1_i128_rshift, Gfun(Internal f_secp256k1_i128_rshift)) ::
 (_secp256k1_i128_to_u64, Gfun(Internal f_secp256k1_i128_to_u64)) ::
 (_secp256k1_i128_to_i64, Gfun(Internal f_secp256k1_i128_to_i64)) ::
 (_secp256k1_modinv64_divsteps_62_var, Gfun(Internal f_secp256k1_modinv64_divsteps_62_var)) ::
 (_secp256k1_modinv64_521_signed62_copy, Gfun(Internal f_secp256k1_modinv64_521_signed62_copy)) ::
 (_secp256k1_modinv64_521_normalize_62, Gfun(Internal f_secp256k1_modinv64_521_normalize_62)) ::
 (_secp256k1_modinv64_521_divsteps_61, Gfun(Internal f_secp256k1_modinv64_521_divsteps_61)) ::
 (_secp256k1_modinv64_521_update_de_62, Gfun(Internal f_secp256k1_modinv64_521_update_de_62)) ::
 (_secp256k1_modinv64_521_update_fg_62, Gfun(Internal f_secp256k1_modinv64_521_update_fg_62)) ::
 (_secp256k1_modinv64_521_update_fg_62_var, Gfun(Internal f_secp256k1_modinv64_521_update_fg_62_var)) ::
 (_secp256k1_modinv64_521, Gfun(Internal f_secp256k1_modinv64_521)) ::
 (_secp256k1_modinv64_521_var, Gfun(Internal f_secp256k1_modinv64_521_var)) ::
 (_secp521r1_verif_roots, Gvar v_secp521r1_verif_roots) :: nil).

Definition public_idents : list ident :=
(_secp521r1_verif_roots :: ___builtin_debug :: ___builtin_write32_reversed ::
 ___builtin_write16_reversed :: ___builtin_read32_reversed ::
 ___builtin_read16_reversed :: ___builtin_fnmsub :: ___builtin_fnmadd ::
 ___builtin_fmsub :: ___builtin_fmadd :: ___builtin_fmin ::
 ___builtin_fmax :: ___builtin_expect :: ___builtin_unreachable ::
 ___builtin_va_end :: ___builtin_va_copy :: ___builtin_va_arg ::
 ___builtin_va_start :: ___builtin_membar :: ___builtin_annot_intval ::
 ___builtin_annot :: ___builtin_sel :: ___builtin_memcpy_aligned ::
 ___builtin_sqrt :: ___builtin_fsqrt :: ___builtin_fabsf ::
 ___builtin_fabs :: ___builtin_ctzll :: ___builtin_ctzl :: ___builtin_ctz ::
 ___builtin_clzll :: ___builtin_clzl :: ___builtin_clz ::
 ___builtin_bswap16 :: ___builtin_bswap32 :: ___builtin_bswap ::
 ___builtin_bswap64 :: ___builtin_ais_annot :: ___compcert_i64_umulh ::
 ___compcert_i64_smulh :: ___compcert_i64_sar :: ___compcert_i64_shr ::
 ___compcert_i64_shl :: ___compcert_i64_umod :: ___compcert_i64_smod ::
 ___compcert_i64_udiv :: ___compcert_i64_sdiv :: ___compcert_i64_utof ::
 ___compcert_i64_stof :: ___compcert_i64_utod :: ___compcert_i64_stod ::
 ___compcert_i64_dtou :: ___compcert_i64_dtos :: ___compcert_va_composite ::
 ___compcert_va_float64 :: ___compcert_va_int64 :: ___compcert_va_int32 ::
 nil).

Definition prog : Clight.program := 
  mkprogram composites global_definitions public_idents _main Logic.I.


