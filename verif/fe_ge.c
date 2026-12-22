/* The translation unit that clightgen translates for the proofs in this directory.
 *
 * It contains the code of the library that the proofs are about, with the code that it depends
 * on. The table at the end names the functions.
 * The tables of multiples of the generator are not part of it: precomputed_ecmult.h and
 * precomputed_ecmult_gen.h declare them, and pre_g.c and pre_gen.c are the translation units
 * that have them.
 *
 * Five things differ from how the library itself may compile this code. They are needed
 * because Verifiable C has no rules for the constructs, or to keep code out that the proofs
 * are not about, and the last three do not change what the code computes:
 * - USE_FORCE_WIDEMUL_INT128_STRUCT selects the 128-bit integers that int128_struct_impl.h
 *   builds from 64-bit integers. CompCert has no 128-bit integer type. Where the library uses
 *   a native 128-bit type instead (the default with GCC and Clang on 64-bit platforms), the
 *   functions of int128_native_impl.h take the place of the ones that are verified here.
 * - USE_FORCE_CTZ_DEBRUIJN selects the software emulation of counting trailing zero bits,
 *   secp256k1_ctz64_var_debruijn of util.h. Where the library uses a builtin function of the
 *   compiler instead (the default with GCC and Clang), that function takes the place of the
 *   one that is verified here: Verifiable C has no means to say what a builtin function does.
 * - "volatile" is defined away. The library uses it for local copies of the flag in conditional
 *   moves, to keep compilers from turning them into branches.
 * - ASSERT_INT_CONST_AND_DO(expr, stmt) is defined as just stmt. In the library it additionally
 *   contains a switch statement with expr as a case label, which only exists to make compilation
 *   fail if expr is not an integer constant expression.
 * - SECP256K1_API is defined as "static", which gives the functions of the public headers
 *   internal linkage. The module is part of secp256k1.c, which also has the context type and
 *   the argument checks that the module uses, and all other public functions of the library.
 *   CompCert leaves out static functions that nothing refers to, so only the functions of the
 *   table below, with what they call, are translated.
 */
#define USE_FORCE_WIDEMUL_INT128_STRUCT 1
#define USE_FORCE_CTZ_DEBRUIJN 1
#define volatile
#define SECP256K1_API static
#define SECP256K1_BUILD
#define ENABLE_MODULE_SECP521R1 1

#include "../include/secp256k1.h"
#include "../src/util.h"

#undef ASSERT_INT_CONST_AND_DO
#define ASSERT_INT_CONST_AND_DO(expr, stmt) stmt

#include "../src/int128_impl.h"
#include "../src/modinv64_impl.h"
#include "../src/secp521r1/field_impl.h"
#include "../src/secp521r1/scalar_impl.h"
#include "../src/secp521r1/group_impl.h"
#include "../src/secp521r1/ecmult_impl.h"
#include "../src/secp521r1/ecmult_gen_impl.h"
#include "../src/secp256k1.c"

/* CompCert leaves out static functions that nothing refers to, and all functions above are static.
 * This table refers to the functions that the proofs are about, so that all of them are
 * translated, together with the functions that they call. */
typedef void (*secp521r1_verif_fn)(void);
secp521r1_verif_fn const secp521r1_verif_roots[] = {
    /* The modular inverse. */
    (secp521r1_verif_fn)secp256k1_modinv64_521,
    (secp521r1_verif_fn)secp256k1_modinv64_521_var,
    /* The field. */
    (secp521r1_verif_fn)secp521r1_fe_clear,
    (secp521r1_verif_fn)secp521r1_fe_copy,
    (secp521r1_verif_fn)secp521r1_fe_equal,
    (secp521r1_verif_fn)secp521r1_fe_from_signed62,
    (secp521r1_verif_fn)secp521r1_fe_impl_add,
    (secp521r1_verif_fn)secp521r1_fe_impl_cmov,
    (secp521r1_verif_fn)secp521r1_fe_impl_cmp_var,
    (secp521r1_verif_fn)secp521r1_fe_impl_from_storage,
    (secp521r1_verif_fn)secp521r1_fe_impl_get_b66,
    (secp521r1_verif_fn)secp521r1_fe_impl_get_bounds,
    (secp521r1_verif_fn)secp521r1_fe_impl_half,
    (secp521r1_verif_fn)secp521r1_fe_impl_inv,
    (secp521r1_verif_fn)secp521r1_fe_impl_inv_var,
    (secp521r1_verif_fn)secp521r1_fe_impl_is_odd,
    (secp521r1_verif_fn)secp521r1_fe_impl_is_zero,
    (secp521r1_verif_fn)secp521r1_fe_impl_mul,
    (secp521r1_verif_fn)secp521r1_fe_impl_mul_int_unchecked,
    (secp521r1_verif_fn)secp521r1_fe_impl_negate_unchecked,
    (secp521r1_verif_fn)secp521r1_fe_impl_normalize,
    (secp521r1_verif_fn)secp521r1_fe_impl_normalize_var,
    (secp521r1_verif_fn)secp521r1_fe_impl_normalize_weak,
    (secp521r1_verif_fn)secp521r1_fe_impl_normalizes_to_zero,
    (secp521r1_verif_fn)secp521r1_fe_impl_normalizes_to_zero_var,
    (secp521r1_verif_fn)secp521r1_fe_impl_set_b66_limit,
    (secp521r1_verif_fn)secp521r1_fe_impl_set_b66_mod,
    (secp521r1_verif_fn)secp521r1_fe_impl_set_int_unchecked,
    (secp521r1_verif_fn)secp521r1_fe_impl_sqr,
    (secp521r1_verif_fn)secp521r1_fe_impl_sqrn,
    (secp521r1_verif_fn)secp521r1_fe_impl_to_storage,
    (secp521r1_verif_fn)secp521r1_fe_mul_inner,
    (secp521r1_verif_fn)secp521r1_fe_sqr_inner,
    (secp521r1_verif_fn)secp521r1_fe_sqrn_inner,
    (secp521r1_verif_fn)secp521r1_fe_sqrt,
    (secp521r1_verif_fn)secp521r1_fe_storage_cmov,
    (secp521r1_verif_fn)secp521r1_fe_to_signed62,
    (secp521r1_verif_fn)secp521r1_fe_verify,
    (secp521r1_verif_fn)secp521r1_fe_verify_magnitude,
    /* The scalars. */
    (secp521r1_verif_fn)secp521r1_scalar_clear,
    (secp521r1_verif_fn)secp521r1_scalar_copy,
    (secp521r1_verif_fn)secp521r1_scalar_get_bits_limb32,
    (secp521r1_verif_fn)secp521r1_scalar_get_bits_var,
    (secp521r1_verif_fn)secp521r1_scalar_set_b66,
    (secp521r1_verif_fn)secp521r1_scalar_set_b66_seckey,
    (secp521r1_verif_fn)secp521r1_scalar_set_int,
    (secp521r1_verif_fn)secp521r1_scalar_get_b66,
    (secp521r1_verif_fn)secp521r1_scalar_add,
    (secp521r1_verif_fn)secp521r1_scalar_mul,
    (secp521r1_verif_fn)secp521r1_scalar_negate,
    (secp521r1_verif_fn)secp521r1_scalar_half,
    (secp521r1_verif_fn)secp521r1_scalar_split_261,
    (secp521r1_verif_fn)secp521r1_scalar_is_zero,
    (secp521r1_verif_fn)secp521r1_scalar_eq,
    (secp521r1_verif_fn)secp521r1_scalar_cmov,
    (secp521r1_verif_fn)secp521r1_scalar_verify,
    /* The group. */
    (secp521r1_verif_fn)secp521r1_ge_clear,
    (secp521r1_verif_fn)secp521r1_ge_copy,
    (secp521r1_verif_fn)secp521r1_ge_eq_var,
    (secp521r1_verif_fn)secp521r1_ge_from_bytes,
    (secp521r1_verif_fn)secp521r1_ge_from_storage,
    (secp521r1_verif_fn)secp521r1_ge_is_in_correct_subgroup,
    (secp521r1_verif_fn)secp521r1_ge_is_infinity,
    (secp521r1_verif_fn)secp521r1_ge_is_valid_var,
    (secp521r1_verif_fn)secp521r1_ge_neg,
    (secp521r1_verif_fn)secp521r1_ge_set_all_gej_var,
    (secp521r1_verif_fn)secp521r1_ge_set_gej,
    (secp521r1_verif_fn)secp521r1_ge_set_gej_var,
    (secp521r1_verif_fn)secp521r1_ge_set_gej_zinv,
    (secp521r1_verif_fn)secp521r1_ge_set_infinity,
    (secp521r1_verif_fn)secp521r1_ge_set_xo_var,
    (secp521r1_verif_fn)secp521r1_ge_set_xy,
    (secp521r1_verif_fn)secp521r1_ge_storage_cmov,
    (secp521r1_verif_fn)secp521r1_ge_to_bytes,
    (secp521r1_verif_fn)secp521r1_ge_to_storage,
    (secp521r1_verif_fn)secp521r1_ge_verify,
    (secp521r1_verif_fn)secp521r1_gej_add_ge,
    (secp521r1_verif_fn)secp521r1_gej_add_ge_var,
    (secp521r1_verif_fn)secp521r1_gej_add_var,
    (secp521r1_verif_fn)secp521r1_gej_clear,
    (secp521r1_verif_fn)secp521r1_gej_copy,
    (secp521r1_verif_fn)secp521r1_gej_double,
    (secp521r1_verif_fn)secp521r1_gej_double_var,
    (secp521r1_verif_fn)secp521r1_gej_eq_ge_var,
    (secp521r1_verif_fn)secp521r1_gej_eq_var,
    (secp521r1_verif_fn)secp521r1_gej_is_infinity,
    (secp521r1_verif_fn)secp521r1_gej_neg,
    (secp521r1_verif_fn)secp521r1_gej_rescale,
    (secp521r1_verif_fn)secp521r1_gej_set_ge,
    (secp521r1_verif_fn)secp521r1_gej_set_infinity,
    (secp521r1_verif_fn)secp521r1_gej_verify,
    /* The multiplication of points. */
    (secp521r1_verif_fn)secp521r1_ecmult_odd_multiples_table_gej,
    (secp521r1_verif_fn)secp521r1_ecmult_table_verify,
    (secp521r1_verif_fn)secp521r1_ecmult_table_get_ge,
    (secp521r1_verif_fn)secp521r1_ecmult_table_get_ge_storage,
    (secp521r1_verif_fn)secp521r1_ecmult_wnaf,
    (secp521r1_verif_fn)secp521r1_ecmult_wnaf_small,
    (secp521r1_verif_fn)secp521r1_ecmult_strauss_wnaf,
    (secp521r1_verif_fn)secp521r1_ecmult,
    /* The multiplication of the generator. */
    (secp521r1_verif_fn)secp521r1_ecmult_gen_context_is_built,
    (secp521r1_verif_fn)secp521r1_ecmult_gen_gej,
    (secp521r1_verif_fn)secp521r1_ecmult_gen_ge,
    /* SHA256. */
    (secp521r1_verif_fn)secp256k1_sha256_transform,
    (secp521r1_verif_fn)secp256k1_sha256_initialize,
    (secp521r1_verif_fn)secp256k1_sha256_initialize_midstate,
    (secp521r1_verif_fn)secp256k1_sha256_initialize_tagged,
    (secp521r1_verif_fn)secp256k1_sha256_write,
    (secp521r1_verif_fn)secp256k1_sha256_finalize,
    (secp521r1_verif_fn)secp256k1_sha256_clear,
    /* Keys and Schnorr signatures. */
    (secp521r1_verif_fn)secp521r1_ec_seckey_verify,
    (secp521r1_verif_fn)secp521r1_ec_pubkey_parse,
    (secp521r1_verif_fn)secp521r1_ec_pubkey_serialize,
    (secp521r1_verif_fn)secp521r1_keypair_create,
    (secp521r1_verif_fn)secp521r1_keypair_sec,
    (secp521r1_verif_fn)secp521r1_keypair_pub,
    (secp521r1_verif_fn)secp521r1_schnorrsig_sign,
    (secp521r1_verif_fn)secp521r1_schnorrsig_verify
};
