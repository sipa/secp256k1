/* The translation unit with the table of multiples of the generator that the multiplication
 * of the generator (ecmult_gen) reads: secp521r1_ecmult_gen_prec_table of
 * src/secp521r1/precomputed_ecmult_gen.c, which the library compiles as a translation unit of
 * its own too. clightgen translates this file to generated/pre_gen.v, and pre_gen_table.v
 * proves that the entries of the table are the points that spec_ecmult_gen.v assumes.
 *
 * The table is the one of the default configuration (11 blocks, 6 teeth, spacing 8), which is
 * also the configuration of fe_ge.c.
 */
#include "../src/secp521r1/precomputed_ecmult_gen.c"
