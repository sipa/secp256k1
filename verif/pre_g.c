/* The translation unit with the two tables of multiples of the generator that the
 * multiplication of points (ecmult) reads: secp521r1_pre_g and secp521r1_pre_g_261 of
 * src/secp521r1/precomputed_ecmult.c, which the library compiles as a translation unit of its
 * own too. clightgen translates this file to generated/pre_g.v, and pre_g_table.v proves that
 * the entries of the tables are the points that spec_ecmult.v assumes.
 */
#include "../src/secp521r1/precomputed_ecmult.c"
