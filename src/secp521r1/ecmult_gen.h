/***********************************************************************
 * Copyright (c) 2026 Pieter Wuille, Peter Dettman                     *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP521R1_ECMULT_GEN_H
#define SECP521R1_ECMULT_GEN_H

/* For COMB_BLOCKS and COMB_TEETH. */
#include "../ecmult_gen.h"
#include "../hash.h"
#include "scalar.h"
#include "group.h"


/* Number of bits in a scalar outside exhaustive-test mode. */
#define SECP521R1_ECMULT_GEN_SCALAR_BITS 521

/* Configuration parameters for the signed-digit multi-comb algorithm, which
 * is the same algorithm as the one used for secp256k1 (see ecmult_gen.h and
 * ecmult_gen_impl.h):
 *
 * - SECP521R1_COMB_BLOCKS is the number of blocks the input is split into.
 *   Each has a corresponding table.
 * - SECP521R1_COMB_TEETH is the number of bits simultaneously covered by one
 *   table.
 * - SECP521R1_COMB_RANGE is the number of bits in supported scalars. For
 *   production purposes, only SECP521R1_ECMULT_GEN_SCALAR_BITS is reasonable,
 *   but smaller numbers are supported for exhaustive test mode.
 *
 * The comb's spacing (SECP521R1_COMB_SPACING), or the distance between the
 * teeth, is defined as
 * ceil(SECP521R1_COMB_RANGE / (SECP521R1_COMB_BLOCKS * SECP521R1_COMB_TEETH)).
 * Each block covers SECP521R1_COMB_SPACING * SECP521R1_COMB_TEETH consecutive
 * bits in the input.
 *
 * The size of the precomputed table is
 * SECP521R1_COMB_BLOCKS * (1 << (SECP521R1_COMB_TEETH - 1)) secp521r1_ge_storages.
 *
 * The number of point additions equals SECP521R1_COMB_BLOCKS * SECP521R1_COMB_SPACING.
 * Each point addition involves a cmov from (1 << (SECP521R1_COMB_TEETH - 1))
 * table entries and a conditional negation.
 *
 * The number of point doublings is SECP521R1_COMB_SPACING - 1. */

#if defined(EXHAUSTIVE_TEST_ORDER)
/* We need to control these values for exhaustive tests because
 * the table cannot have infinities in them (secp521r1_ge_storage
 * doesn't support infinities) */
#  undef SECP521R1_COMB_BLOCKS
#  undef SECP521R1_COMB_TEETH
#  if EXHAUSTIVE_TEST_ORDER == 7
#    define SECP521R1_COMB_RANGE 3
#    define SECP521R1_COMB_BLOCKS 1
#    define SECP521R1_COMB_TEETH 2
#  elif EXHAUSTIVE_TEST_ORDER == 13
#    define SECP521R1_COMB_RANGE 4
#    define SECP521R1_COMB_BLOCKS 1
#    define SECP521R1_COMB_TEETH 2
#  elif EXHAUSTIVE_TEST_ORDER == 199
#    define SECP521R1_COMB_RANGE 8
#    define SECP521R1_COMB_BLOCKS 2
#    define SECP521R1_COMB_TEETH 3
#  else
#    error "Unknown exhaustive test order"
#  endif
#  if (SECP521R1_COMB_RANGE >= 32) || ((EXHAUSTIVE_TEST_ORDER >> (SECP521R1_COMB_RANGE - 1)) != 1)
#    error "SECP521R1_COMB_RANGE != ceil(log2(EXHAUSTIVE_TEST_ORDER+1))"
#  endif
#else /* !defined(EXHAUSTIVE_TEST_ORDER) */
#  define SECP521R1_COMB_RANGE SECP521R1_ECMULT_GEN_SCALAR_BITS
#endif /* defined(EXHAUSTIVE_TEST_ORDER) */

/* Unless set explicitly, the configuration follows the one that is selected
 * for secp256k1 through COMB_BLOCKS and COMB_TEETH, i.e., the build option
 * that sets the size of the secp256k1 table (ecmult-gen-kb) also selects the
 * secp521r1 one:
 *
 *    secp256k1 (COMB_BLOCKS, COMB_TEETH)    secp521r1 configuration
 *    (2, 5), a 2 KiB table                  (2, 5), a 4.5 KiB table
 *    (11, 6), a 22 KiB table (default)      (11, 6), a 49.5 KiB table
 *    (43, 6), an 86 KiB table               (44, 6), a 198 KiB table
 *
 * Any other secp256k1 configuration results in (11, 6). */
#if !defined(SECP521R1_COMB_BLOCKS) && !defined(SECP521R1_COMB_TEETH)
#  if (COMB_BLOCKS == 2) && (COMB_TEETH == 5)
#    define SECP521R1_COMB_BLOCKS 2
#    define SECP521R1_COMB_TEETH 5
#  elif (COMB_BLOCKS == 43) && (COMB_TEETH == 6)
#    define SECP521R1_COMB_BLOCKS 44
#    define SECP521R1_COMB_TEETH 6
#  else
#    define SECP521R1_COMB_BLOCKS 11
#    define SECP521R1_COMB_TEETH 6
#  endif
#endif
#if !defined(SECP521R1_COMB_BLOCKS) || !defined(SECP521R1_COMB_TEETH)
#  error "SECP521R1_COMB_BLOCKS and SECP521R1_COMB_TEETH must be set together"
#endif
/* Use ceil(SECP521R1_COMB_RANGE / (SECP521R1_COMB_BLOCKS * SECP521R1_COMB_TEETH)) as SECP521R1_COMB_SPACING. */
#define SECP521R1_COMB_SPACING CEIL_DIV(SECP521R1_COMB_RANGE, SECP521R1_COMB_BLOCKS * SECP521R1_COMB_TEETH)

/* The remaining COMB_* parameters are derived values, don't modify these. */
/* - The number of bits covered by all the blocks; must be at least SECP521R1_COMB_RANGE. */
#define SECP521R1_COMB_BITS (SECP521R1_COMB_BLOCKS * SECP521R1_COMB_TEETH * SECP521R1_COMB_SPACING)
/* - The number of entries per table. */
#define SECP521R1_COMB_POINTS (1 << (SECP521R1_COMB_TEETH - 1))

/* Sanity checks. */
#if !(1 <= SECP521R1_COMB_BLOCKS && SECP521R1_COMB_BLOCKS <= SECP521R1_ECMULT_GEN_SCALAR_BITS)
#  error "SECP521R1_COMB_BLOCKS must be in the range [1, 521]"
#endif
#if !(1 <= SECP521R1_COMB_TEETH && SECP521R1_COMB_TEETH <= 8)
#  error "SECP521R1_COMB_TEETH must be in the range [1, 8]"
#endif
#if SECP521R1_COMB_BITS < SECP521R1_COMB_RANGE
#  error "SECP521R1_COMB_BLOCKS * SECP521R1_COMB_TEETH * SECP521R1_COMB_SPACING is too low"
#endif

/* These last 2 checks are not strictly required, but prevent gratuitously inefficient
 * configurations. Note that they compare with SECP521R1_ECMULT_GEN_SCALAR_BITS rather than SECP521R1_COMB_RANGE, so they do
 * permit somewhat excessive values for the exhaustive test case, where testing with
 * suboptimal parameters may be desirable. */
#if (SECP521R1_COMB_BLOCKS - 1) * SECP521R1_COMB_TEETH * SECP521R1_COMB_SPACING >= SECP521R1_ECMULT_GEN_SCALAR_BITS
#  error "SECP521R1_COMB_BLOCKS can be reduced"
#endif
#if SECP521R1_COMB_BLOCKS * (SECP521R1_COMB_TEETH - 1) * SECP521R1_COMB_SPACING >= SECP521R1_ECMULT_GEN_SCALAR_BITS
#  error "SECP521R1_COMB_TEETH can be reduced"
#endif

#ifdef DEBUG_CONFIG
#  pragma message DEBUG_CONFIG_DEF(SECP521R1_COMB_RANGE)
#  pragma message DEBUG_CONFIG_DEF(SECP521R1_COMB_BLOCKS)
#  pragma message DEBUG_CONFIG_DEF(SECP521R1_COMB_TEETH)
#  pragma message DEBUG_CONFIG_DEF(SECP521R1_COMB_SPACING)
#endif

typedef struct secp521r1_ecmult_gen_context {
    /* Whether the context has been built. */
    int built;

    /* Values chosen such that
     *
     *   n*G == comb(n + scalar_offset, G/2) + ge_offset.
     *
     * This expression lets us use scalar blinding and optimize the comb precomputation. See
     * ecmult_gen_impl.h for more details. */
    secp521r1_scalar scalar_offset;
    secp521r1_ge ge_offset;

    /* Factor used for projective blinding. This value is used to rescale the Z
     * coordinate of the first table lookup. */
    secp521r1_fe proj_blind;
} secp521r1_ecmult_gen_context;

static void secp521r1_ecmult_gen_context_build(secp521r1_ecmult_gen_context *ecmult_gen_ctx, const secp256k1_hash_ctx *hash_ctx);
static void secp521r1_ecmult_gen_context_clear(secp521r1_ecmult_gen_context *ecmult_gen_ctx);
static int secp521r1_ecmult_gen_context_is_built(const secp521r1_ecmult_gen_context *ecmult_gen_ctx);

/** Multiply with the generator: R = a*G */
static void secp521r1_ecmult_gen_gej(const secp521r1_ecmult_gen_context *ecmult_gen_ctx, secp521r1_gej *r, const secp521r1_scalar *a);
static void secp521r1_ecmult_gen_ge(const secp521r1_ecmult_gen_context *ecmult_gen_ctx, secp521r1_ge *r, const secp521r1_scalar *a);

static void secp521r1_ecmult_gen_blind(secp521r1_ecmult_gen_context *ecmult_gen_ctx, const secp256k1_hash_ctx *hash_ctx, const unsigned char *seed32);

#endif /* SECP521R1_ECMULT_GEN_H */
