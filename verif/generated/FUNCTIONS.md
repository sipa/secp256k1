# The functions of the program and their proofs

Written by gen_all.py, in the order of the program (`fe_ge.v`). The files of the specifications and of
the lemmas are in the directory above this one.

| C function | Status | Specification | Lemma |
|---|---|---|---|
| `secp256k1_ctz64_var_debruijn` | proved | `ctz64_var_debruijn_spec` (spec_modinv_inner.v) | `body_ctz64_var_debruijn` (verif_ctz.v) |
| `secp256k1_ctz64_var` | proved | `ctz64_var_spec` (spec_modinv_inner.v) | `body_ctz64_var` (verif_ctz.v) |
| `secp256k1_mul128` | proved | `mul128_spec` (spec_modinv_inner.v) | `body_mul128` (verif_mi1_mul128.v) |
| `secp256k1_i128_mul` | proved | `i128_mul_spec` (spec_modinv_inner.v) | `body_i128_mul` (verif_mi1_mul.v) |
| `secp256k1_i128_accum_mul` | proved | `i128_accum_mul_spec` (spec_modinv_inner.v) | `body_i128_accum_mul` (verif_mi1_accum.v) |
| `secp256k1_i128_rshift` | proved | `i128_rshift_spec` (spec_modinv_inner.v) | `body_i128_rshift` (verif_mi1_rshift.v) |
| `secp256k1_i128_to_u64` | proved | `i128_to_u64_spec` (spec_modinv_inner.v) | `body_i128_to_u64` (verif_mi1_to.v) |
| `secp256k1_i128_to_i64` | proved | `i128_to_i64_spec` (spec_modinv_inner.v) | `body_i128_to_i64` (verif_mi1_to.v) |
| `secp256k1_modinv64_divsteps_62_var` | proved | `divsteps_62_var_spec` (spec_modinv_inner.v) | `body_divsteps_62_var` (verif_mi2_divsteps_var.v) |
| `secp256k1_modinv64_521_signed62_copy` | proved | `signed62_copy_spec` (spec_modinv_inner.v) | `body_signed62_copy` (verif_mi1_copy.v) |
| `secp256k1_modinv64_521_normalize_62` | proved | `normalize_62_spec` (spec_modinv_inner.v) | `body_normalize_62` (verif_mi6_normalize.v) |
| `secp256k1_modinv64_521_divsteps_61` | proved | `divsteps_61_spec` (spec_modinv_inner.v) | `body_divsteps_61` (verif_mi3_divsteps_61.v) |
| `secp256k1_modinv64_521_update_de_62` | proved | `update_de_62_spec` (spec_modinv_inner.v) | `body_update_de_62` (verif_mi5_update_de.v) |
| `secp256k1_modinv64_521_update_fg_62` | proved | `update_fg_62_spec` (spec_modinv_inner.v) | `body_update_fg_62` (verif_mi4_update_fg.v) |
| `secp256k1_modinv64_521_update_fg_62_var` | proved | `update_fg_62_var_spec` (spec_modinv_inner.v) | `body_update_fg_62_var` (verif_mi4_update_fg_var.v) |
| `secp256k1_modinv64_521` | proved | `modinv64_521_spec` (spec_modinv.v) | `body_modinv64_521` (verif_mi8_modinv.v) |
| `secp256k1_modinv64_521_var` | proved | `modinv64_521_var_spec` (spec_modinv.v) | `body_modinv64_521_var` (verif_mi7_modinv_var.v) |

17 functions: 17 proved, 0 assumed.

## What the theorem assumes

`all_correct` (all_correct.v) has no hypotheses.
