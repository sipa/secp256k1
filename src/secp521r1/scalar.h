/***********************************************************************
 * Copyright (c) 2026 Pieter Wuille                                    *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP521R1_SCALAR_H
#define SECP521R1_SCALAR_H

#include "../util.h"

#if defined(EXHAUSTIVE_TEST_ORDER)
#include "scalar_low.h"
#else
#include "scalar_9x64.h"
#endif

/** Clear a scalar to prevent the leak of sensitive data. */
static void secp521r1_scalar_clear(secp521r1_scalar *r);

/** Set a scalar equal to another one. This takes the place of an assignment. r and a can be the
 *  same scalar. */
static void secp521r1_scalar_copy(secp521r1_scalar *r, const secp521r1_scalar *a);

/** Access bits (1 <= count <= 32) from a scalar. All requested bits must belong to the same 32-bit limb. */
static uint32_t secp521r1_scalar_get_bits_limb32(const secp521r1_scalar *a, unsigned int offset, unsigned int count);

/** Access bits (1 <= count <= 32) from a scalar. offset + count must be <= 576. Not constant time in offset and count. */
static uint32_t secp521r1_scalar_get_bits_var(const secp521r1_scalar *a, unsigned int offset, unsigned int count);

/** Set a scalar from a big endian byte array. The scalar will be reduced modulo group order `n`.
 * In:      bin:        pointer to a 66-byte array.
 * Out:     r:          scalar to be set.
 *          overflow:   non-zero if the scalar was bigger or equal to `n` before reduction, zero otherwise (can be NULL).
 */
static void secp521r1_scalar_set_b66(secp521r1_scalar *r, const unsigned char *bin, int *overflow);

/** Set a scalar from a big endian byte array and returns 1 if it is a valid
 *  seckey and 0 otherwise. */
static int secp521r1_scalar_set_b66_seckey(secp521r1_scalar *r, const unsigned char *bin);

/** Set a scalar to an unsigned integer. */
static void secp521r1_scalar_set_int(secp521r1_scalar *r, unsigned int v);

/** Convert a scalar to a byte array. */
static void secp521r1_scalar_get_b66(unsigned char *bin, const secp521r1_scalar* a);

/** Add two scalars together (modulo the group order). Returns whether it overflowed. */
static int secp521r1_scalar_add(secp521r1_scalar *r, const secp521r1_scalar *a, const secp521r1_scalar *b);

/** Multiply two scalars (modulo the group order). */
static void secp521r1_scalar_mul(secp521r1_scalar *r, const secp521r1_scalar *a, const secp521r1_scalar *b);

/** Compute the complement of a scalar (modulo the group order). */
static void secp521r1_scalar_negate(secp521r1_scalar *r, const secp521r1_scalar *a);

/** Multiply a scalar with the multiplicative inverse of 2. */
static void secp521r1_scalar_half(secp521r1_scalar *r, const secp521r1_scalar *a);

/** Find r1 and r2 such that r1+r2*2^261 = k, with r1 below 2^261 and r2 below 2^260. */
static void secp521r1_scalar_split_261(secp521r1_scalar *r1, secp521r1_scalar *r2, const secp521r1_scalar *k);

/** Check whether a scalar equals zero. */
static int secp521r1_scalar_is_zero(const secp521r1_scalar *a);

/** Compare two scalars. */
static int secp521r1_scalar_eq(const secp521r1_scalar *a, const secp521r1_scalar *b);

/** If flag is 1, set *r equal to *a; if flag is 0, leave it. Constant-time.  Both *r and *a must be initialized. Flag must be 0 or 1. */
static void secp521r1_scalar_cmov(secp521r1_scalar *r, const secp521r1_scalar *a, int flag);

/** Check invariants on a scalar (no-op unless VERIFY is enabled). */
static void secp521r1_scalar_verify(const secp521r1_scalar *r);
#define SECP521R1_SCALAR_VERIFY(r) secp521r1_scalar_verify(r)

#endif /* SECP521R1_SCALAR_H */
