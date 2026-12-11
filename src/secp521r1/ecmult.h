/***********************************************************************
 * Copyright (c) 2026 Pieter Wuille, Andrew Poelstra                   *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP521R1_ECMULT_H
#define SECP521R1_ECMULT_H

/* For ECMULT_TABLE_SIZE. */
#include "../ecmult.h"
#include "group.h"
#include "scalar.h"

/* See STATIC_ASSERT(sizeof(secp521r1_ge_storage) == 144) in group_impl.h. */
/** The window size of the precomputed tables of multiples of the secp521r1
 *  generator is SECP521R1_ECMULT_WINDOW_SIZE. It is separate from
 *  ECMULT_WINDOW_SIZE, the window size of the secp256k1 tables. Larger values
 *  result in possibly better performance at the cost of an exponentially
 *  larger precomputed table. The exact table size is
 *      ECMULT_TABLE_SIZE(SECP521R1_ECMULT_WINDOW_SIZE) * 144 bytes.
 *  Two tables of this size are used: one for G and one for 2^261*G, so that
 *  the two halves of the scalar that multiplies G share their doublings.
 */
#ifndef SECP521R1_ECMULT_WINDOW_SIZE
#  define SECP521R1_ECMULT_WINDOW_SIZE 14
#  ifdef DEBUG_CONFIG
#     pragma message DEBUG_CONFIG_MSG("SECP521R1_ECMULT_WINDOW_SIZE undefined, assuming default value")
#  endif
#endif

#ifdef DEBUG_CONFIG
#  pragma message DEBUG_CONFIG_DEF(SECP521R1_ECMULT_WINDOW_SIZE)
#endif

/* The limitations on ECMULT_WINDOW_SIZE in ecmult.h apply here as well. */
#if SECP521R1_ECMULT_WINDOW_SIZE < 2 || SECP521R1_ECMULT_WINDOW_SIZE > 24
#  error Set SECP521R1_ECMULT_WINDOW_SIZE to an integer in range [2..24].
#endif

/* Number of bits in a scalar. */
#define SECP521R1_ECMULT_SCALAR_BITS 521

/** Double multiply: R = na*A + ng*G
 *
 * Passing NULL as ng is equivalent to the zero scalar but a tiny bit faster.
 */
static void secp521r1_ecmult(secp521r1_gej *r, const secp521r1_gej *a, const secp521r1_scalar *na, const secp521r1_scalar *ng);

#endif /* SECP521R1_ECMULT_H */
