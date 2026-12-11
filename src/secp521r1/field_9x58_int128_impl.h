/***********************************************************************
 * Copyright (c) 2026 Pieter Wuille                                    *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP521R1_FIELD_INNER9X58_IMPL_H
#define SECP521R1_FIELD_INNER9X58_IMPL_H

#include <stdint.h>

#include "../int128.h"
#include "../util.h"

#define SECP521R1_VERIFY_BITS(x, n) VERIFY_CHECK(((x) >> (n)) == 0)
#define SECP521R1_VERIFY_BITS_128(x, n) VERIFY_CHECK(secp256k1_u128_check_bits((x), (n)))

/* Multiplication and squaring modulo p = 2^521 - 1 of field elements with 9 limbs in radix 2^58.
 *
 * As 2^(58*9) = 2^522 = 2 (mod p), the product of a and b is congruent to
 *
 *     sum(S_k * 2^(58*k), k = 0..8)
 *     with S_k = sum(a_i * b_j, i + j = k) + 2 * sum(a_i * b_j, i + j = k + 9).
 *
 * The factor 2 is applied to the limbs of one of the operands in advance: d_j = 2 * b_j. In a
 * squaring, the products a_i * a_j and a_j * a_i are computed only once, using the doubled
 * limbs d_j = 2 * a_j for both factors where needed, which leaves 45 products instead of 81.
 *
 * The limbs of the inputs are used as they are, without carrying them first. They are at most
 * 8 * (2^58 + 2^12) (magnitude 8), so the doubled limbs fit in 64 bits and
 *
 *     S_k <= 17 * 64 * (2^58 + 2^12)^2 < 2^126.1.
 *
 * A single 128-bit accumulator c runs through the columns in the order 8, 0, 1, ..., 7: the
 * products of a column are added to what the previous column left in c. After column 8,
 * c = l + 2^57 * h with l < 2^57, and h has weight 2^(58*8 + 57) = 2^521 = 1 (mod p), so h is the
 * carry into column 0. For k = 0..7, limb k of the result is the low 58 bits of c, and c >> 58
 * is the carry into the next column. All these carries are below 2^69, so c stays below 2^127.
 * Finally, the carry out of column 7 is added to l. The low 57 bits of this sum are limb 8, and
 * the rest, which is below 2^12, is added to limb 0 without propagating it further. The limbs of
 * the result are therefore
 *
 *     r_0 < 2^58 + 2^12,   r_1, ..., r_7 < 2^58,   r_8 < 2^57      (magnitude 1).
 *
 * The limbs of the result are kept in local variables and written at the end, so r can alias a.
 *
 * The products of a column are not in ascending order of the limbs: with the order below, the
 * group operations were 1% to 2% faster than with ascending order, and a square root 3% to 4%
 * (GCC 15.3 and Clang 22 on x86_64).
 */

#ifdef VERIFY
/* Checks that the limbs of a are within the limits of magnitude 8. */
static void secp521r1_fe_inner_verify(const uint64_t *a) {
    int i;
    for (i = 0; i < 8; i++) {
        VERIFY_CHECK(a[i] <= 8 * (((uint64_t)1 << 58) + ((uint64_t)1 << 12)));
    }
    VERIFY_CHECK(a[8] <= 8 * (((uint64_t)1 << 57) + ((uint64_t)1 << 12)));
}
#endif

/* Sets r = a * b. The limbs of a and b are within the limits of magnitude 8. r can alias a. */
static void secp521r1_fe_mul_inner(uint64_t *r, const uint64_t *a, const uint64_t * SECP256K1_RESTRICT b) {
    const uint64_t M58 = 0x3FFFFFFFFFFFFFFULL, M57 = 0x1FFFFFFFFFFFFFFULL;
    secp256k1_uint128 c;
    uint64_t d1, d2, d3, d4, d5, d6, d7, d8;
    uint64_t r0, r1, r2, r3, r4, r5, r6, r7, r8;

#ifdef VERIFY
    secp521r1_fe_inner_verify(a);
    secp521r1_fe_inner_verify(b);
#endif
    VERIFY_CHECK(r != b);
    VERIFY_CHECK(a != b);

    d1 = b[1] * 2;
    d2 = b[2] * 2;
    d3 = b[3] * 2;
    d4 = b[4] * 2;
    d5 = b[5] * 2;
    d6 = b[6] * 2;
    d7 = b[7] * 2;
    d8 = b[8] * 2;

    secp256k1_u128_mul(&c, a[1], b[7]);
    secp256k1_u128_accum_mul(&c, a[2], b[6]);
    secp256k1_u128_accum_mul(&c, a[3], b[5]);
    secp256k1_u128_accum_mul(&c, a[4], b[4]);
    secp256k1_u128_accum_mul(&c, a[5], b[3]);
    secp256k1_u128_accum_mul(&c, a[6], b[2]);
    secp256k1_u128_accum_mul(&c, a[7], b[1]);
    secp256k1_u128_accum_mul(&c, a[8], b[0]);
    secp256k1_u128_accum_mul(&c, a[0], b[8]);
    SECP521R1_VERIFY_BITS_128(&c, 126);
    r8 = secp256k1_u128_to_u64(&c) & M57;
    secp256k1_u128_rshift(&c, 57);
    SECP521R1_VERIFY_BITS_128(&c, 69);

    secp256k1_u128_accum_mul(&c, a[1], d8);
    secp256k1_u128_accum_mul(&c, a[2], d7);
    secp256k1_u128_accum_mul(&c, a[3], d6);
    secp256k1_u128_accum_mul(&c, a[4], d5);
    secp256k1_u128_accum_mul(&c, a[5], d4);
    secp256k1_u128_accum_mul(&c, a[6], d3);
    secp256k1_u128_accum_mul(&c, a[7], d2);
    secp256k1_u128_accum_mul(&c, a[8], d1);
    secp256k1_u128_accum_mul(&c, a[0], b[0]);
    SECP521R1_VERIFY_BITS_128(&c, 127);
    r0 = secp256k1_u128_to_u64(&c) & M58;
    secp256k1_u128_rshift(&c, 58);
    SECP521R1_VERIFY_BITS_128(&c, 69);

    secp256k1_u128_accum_mul(&c, a[1], b[0]);
    secp256k1_u128_accum_mul(&c, a[2], d8);
    secp256k1_u128_accum_mul(&c, a[3], d7);
    secp256k1_u128_accum_mul(&c, a[4], d6);
    secp256k1_u128_accum_mul(&c, a[5], d5);
    secp256k1_u128_accum_mul(&c, a[6], d4);
    secp256k1_u128_accum_mul(&c, a[7], d3);
    secp256k1_u128_accum_mul(&c, a[8], d2);
    secp256k1_u128_accum_mul(&c, a[0], b[1]);
    SECP521R1_VERIFY_BITS_128(&c, 127);
    r1 = secp256k1_u128_to_u64(&c) & M58;
    secp256k1_u128_rshift(&c, 58);
    SECP521R1_VERIFY_BITS_128(&c, 69);

    secp256k1_u128_accum_mul(&c, a[1], b[1]);
    secp256k1_u128_accum_mul(&c, a[2], b[0]);
    secp256k1_u128_accum_mul(&c, a[3], d8);
    secp256k1_u128_accum_mul(&c, a[4], d7);
    secp256k1_u128_accum_mul(&c, a[5], d6);
    secp256k1_u128_accum_mul(&c, a[6], d5);
    secp256k1_u128_accum_mul(&c, a[7], d4);
    secp256k1_u128_accum_mul(&c, a[8], d3);
    secp256k1_u128_accum_mul(&c, a[0], b[2]);
    SECP521R1_VERIFY_BITS_128(&c, 127);
    r2 = secp256k1_u128_to_u64(&c) & M58;
    secp256k1_u128_rshift(&c, 58);
    SECP521R1_VERIFY_BITS_128(&c, 69);

    secp256k1_u128_accum_mul(&c, a[1], b[2]);
    secp256k1_u128_accum_mul(&c, a[2], b[1]);
    secp256k1_u128_accum_mul(&c, a[3], b[0]);
    secp256k1_u128_accum_mul(&c, a[4], d8);
    secp256k1_u128_accum_mul(&c, a[5], d7);
    secp256k1_u128_accum_mul(&c, a[6], d6);
    secp256k1_u128_accum_mul(&c, a[7], d5);
    secp256k1_u128_accum_mul(&c, a[8], d4);
    secp256k1_u128_accum_mul(&c, a[0], b[3]);
    SECP521R1_VERIFY_BITS_128(&c, 127);
    r3 = secp256k1_u128_to_u64(&c) & M58;
    secp256k1_u128_rshift(&c, 58);
    SECP521R1_VERIFY_BITS_128(&c, 69);

    secp256k1_u128_accum_mul(&c, a[1], b[3]);
    secp256k1_u128_accum_mul(&c, a[2], b[2]);
    secp256k1_u128_accum_mul(&c, a[3], b[1]);
    secp256k1_u128_accum_mul(&c, a[4], b[0]);
    secp256k1_u128_accum_mul(&c, a[5], d8);
    secp256k1_u128_accum_mul(&c, a[6], d7);
    secp256k1_u128_accum_mul(&c, a[7], d6);
    secp256k1_u128_accum_mul(&c, a[8], d5);
    secp256k1_u128_accum_mul(&c, a[0], b[4]);
    SECP521R1_VERIFY_BITS_128(&c, 127);
    r4 = secp256k1_u128_to_u64(&c) & M58;
    secp256k1_u128_rshift(&c, 58);
    SECP521R1_VERIFY_BITS_128(&c, 69);

    secp256k1_u128_accum_mul(&c, a[1], b[4]);
    secp256k1_u128_accum_mul(&c, a[2], b[3]);
    secp256k1_u128_accum_mul(&c, a[3], b[2]);
    secp256k1_u128_accum_mul(&c, a[4], b[1]);
    secp256k1_u128_accum_mul(&c, a[5], b[0]);
    secp256k1_u128_accum_mul(&c, a[6], d8);
    secp256k1_u128_accum_mul(&c, a[7], d7);
    secp256k1_u128_accum_mul(&c, a[8], d6);
    secp256k1_u128_accum_mul(&c, a[0], b[5]);
    SECP521R1_VERIFY_BITS_128(&c, 127);
    r5 = secp256k1_u128_to_u64(&c) & M58;
    secp256k1_u128_rshift(&c, 58);
    SECP521R1_VERIFY_BITS_128(&c, 69);

    secp256k1_u128_accum_mul(&c, a[1], b[5]);
    secp256k1_u128_accum_mul(&c, a[2], b[4]);
    secp256k1_u128_accum_mul(&c, a[3], b[3]);
    secp256k1_u128_accum_mul(&c, a[4], b[2]);
    secp256k1_u128_accum_mul(&c, a[5], b[1]);
    secp256k1_u128_accum_mul(&c, a[6], b[0]);
    secp256k1_u128_accum_mul(&c, a[7], d8);
    secp256k1_u128_accum_mul(&c, a[8], d7);
    secp256k1_u128_accum_mul(&c, a[0], b[6]);
    SECP521R1_VERIFY_BITS_128(&c, 127);
    r6 = secp256k1_u128_to_u64(&c) & M58;
    secp256k1_u128_rshift(&c, 58);
    SECP521R1_VERIFY_BITS_128(&c, 69);

    secp256k1_u128_accum_mul(&c, a[1], b[6]);
    secp256k1_u128_accum_mul(&c, a[2], b[5]);
    secp256k1_u128_accum_mul(&c, a[3], b[4]);
    secp256k1_u128_accum_mul(&c, a[4], b[3]);
    secp256k1_u128_accum_mul(&c, a[5], b[2]);
    secp256k1_u128_accum_mul(&c, a[6], b[1]);
    secp256k1_u128_accum_mul(&c, a[7], b[0]);
    secp256k1_u128_accum_mul(&c, a[8], d8);
    secp256k1_u128_accum_mul(&c, a[0], b[7]);
    SECP521R1_VERIFY_BITS_128(&c, 127);
    r7 = secp256k1_u128_to_u64(&c) & M58;
    secp256k1_u128_rshift(&c, 58);
    SECP521R1_VERIFY_BITS_128(&c, 69);

    /* Add the carry out of column 7 to r8. What exceeds 57 bits has weight 2^521 = 1 (mod p)
     * and is below 2^12: it is added to r0 without propagating it further. */
    secp256k1_u128_accum_u64(&c, r8);
    SECP521R1_VERIFY_BITS_128(&c, 69);
    r8 = secp256k1_u128_to_u64(&c) & M57;
    secp256k1_u128_rshift(&c, 57);
    SECP521R1_VERIFY_BITS_128(&c, 12);
    r0 += secp256k1_u128_to_u64(&c);

    VERIFY_CHECK(r0 <= M58 + ((uint64_t)1 << 12));
    SECP521R1_VERIFY_BITS(r1, 58);
    SECP521R1_VERIFY_BITS(r2, 58);
    SECP521R1_VERIFY_BITS(r3, 58);
    SECP521R1_VERIFY_BITS(r4, 58);
    SECP521R1_VERIFY_BITS(r5, 58);
    SECP521R1_VERIFY_BITS(r6, 58);
    SECP521R1_VERIFY_BITS(r7, 58);
    SECP521R1_VERIFY_BITS(r8, 57);

    r[0] = r0;
    r[1] = r1;
    r[2] = r2;
    r[3] = r3;
    r[4] = r4;
    r[5] = r5;
    r[6] = r6;
    r[7] = r7;
    r[8] = r8;
}

/* Sets r = a^2. The limbs of a are within the limits of magnitude 8. r can alias a. */
static void secp521r1_fe_sqr_inner(uint64_t *r, const uint64_t *a) {
    const uint64_t M58 = 0x3FFFFFFFFFFFFFFULL, M57 = 0x1FFFFFFFFFFFFFFULL;
    secp256k1_uint128 c;
    uint64_t d1, d2, d3, d4, d5, d6, d7, d8;
    uint64_t r0, r1, r2, r3, r4, r5, r6, r7, r8;

#ifdef VERIFY
    secp521r1_fe_inner_verify(a);
#endif

    d1 = a[1] * 2;
    d2 = a[2] * 2;
    d3 = a[3] * 2;
    d4 = a[4] * 2;
    d5 = a[5] * 2;
    d6 = a[6] * 2;
    d7 = a[7] * 2;
    d8 = a[8] * 2;

    secp256k1_u128_mul(&c, a[4], a[4]);
    secp256k1_u128_accum_mul(&c, a[3], d5);
    secp256k1_u128_accum_mul(&c, a[2], d6);
    secp256k1_u128_accum_mul(&c, a[1], d7);
    secp256k1_u128_accum_mul(&c, a[0], d8);
    SECP521R1_VERIFY_BITS_128(&c, 126);
    r8 = secp256k1_u128_to_u64(&c) & M57;
    secp256k1_u128_rshift(&c, 57);
    SECP521R1_VERIFY_BITS_128(&c, 69);

    secp256k1_u128_accum_mul(&c, d4, d5);
    secp256k1_u128_accum_mul(&c, d3, d6);
    secp256k1_u128_accum_mul(&c, d2, d7);
    secp256k1_u128_accum_mul(&c, d1, d8);
    secp256k1_u128_accum_mul(&c, a[0], a[0]);
    SECP521R1_VERIFY_BITS_128(&c, 127);
    r0 = secp256k1_u128_to_u64(&c) & M58;
    secp256k1_u128_rshift(&c, 58);
    SECP521R1_VERIFY_BITS_128(&c, 69);

    secp256k1_u128_accum_mul(&c, a[5], d5);
    secp256k1_u128_accum_mul(&c, d4, d6);
    secp256k1_u128_accum_mul(&c, d3, d7);
    secp256k1_u128_accum_mul(&c, d2, d8);
    secp256k1_u128_accum_mul(&c, a[0], d1);
    SECP521R1_VERIFY_BITS_128(&c, 127);
    r1 = secp256k1_u128_to_u64(&c) & M58;
    secp256k1_u128_rshift(&c, 58);
    SECP521R1_VERIFY_BITS_128(&c, 69);

    secp256k1_u128_accum_mul(&c, d5, d6);
    secp256k1_u128_accum_mul(&c, d4, d7);
    secp256k1_u128_accum_mul(&c, d3, d8);
    secp256k1_u128_accum_mul(&c, a[1], a[1]);
    secp256k1_u128_accum_mul(&c, a[0], d2);
    SECP521R1_VERIFY_BITS_128(&c, 127);
    r2 = secp256k1_u128_to_u64(&c) & M58;
    secp256k1_u128_rshift(&c, 58);
    SECP521R1_VERIFY_BITS_128(&c, 69);

    secp256k1_u128_accum_mul(&c, a[6], d6);
    secp256k1_u128_accum_mul(&c, d5, d7);
    secp256k1_u128_accum_mul(&c, d4, d8);
    secp256k1_u128_accum_mul(&c, a[1], d2);
    secp256k1_u128_accum_mul(&c, a[0], d3);
    SECP521R1_VERIFY_BITS_128(&c, 127);
    r3 = secp256k1_u128_to_u64(&c) & M58;
    secp256k1_u128_rshift(&c, 58);
    SECP521R1_VERIFY_BITS_128(&c, 69);

    secp256k1_u128_accum_mul(&c, d6, d7);
    secp256k1_u128_accum_mul(&c, d5, d8);
    secp256k1_u128_accum_mul(&c, a[2], a[2]);
    secp256k1_u128_accum_mul(&c, a[1], d3);
    secp256k1_u128_accum_mul(&c, a[0], d4);
    SECP521R1_VERIFY_BITS_128(&c, 127);
    r4 = secp256k1_u128_to_u64(&c) & M58;
    secp256k1_u128_rshift(&c, 58);
    SECP521R1_VERIFY_BITS_128(&c, 69);

    secp256k1_u128_accum_mul(&c, a[7], d7);
    secp256k1_u128_accum_mul(&c, d6, d8);
    secp256k1_u128_accum_mul(&c, a[2], d3);
    secp256k1_u128_accum_mul(&c, a[1], d4);
    secp256k1_u128_accum_mul(&c, a[0], d5);
    SECP521R1_VERIFY_BITS_128(&c, 127);
    r5 = secp256k1_u128_to_u64(&c) & M58;
    secp256k1_u128_rshift(&c, 58);
    SECP521R1_VERIFY_BITS_128(&c, 69);

    secp256k1_u128_accum_mul(&c, d7, d8);
    secp256k1_u128_accum_mul(&c, a[3], a[3]);
    secp256k1_u128_accum_mul(&c, a[2], d4);
    secp256k1_u128_accum_mul(&c, a[1], d5);
    secp256k1_u128_accum_mul(&c, a[0], d6);
    SECP521R1_VERIFY_BITS_128(&c, 127);
    r6 = secp256k1_u128_to_u64(&c) & M58;
    secp256k1_u128_rshift(&c, 58);
    SECP521R1_VERIFY_BITS_128(&c, 69);

    secp256k1_u128_accum_mul(&c, a[8], d8);
    secp256k1_u128_accum_mul(&c, a[3], d4);
    secp256k1_u128_accum_mul(&c, a[2], d5);
    secp256k1_u128_accum_mul(&c, a[1], d6);
    secp256k1_u128_accum_mul(&c, a[0], d7);
    SECP521R1_VERIFY_BITS_128(&c, 127);
    r7 = secp256k1_u128_to_u64(&c) & M58;
    secp256k1_u128_rshift(&c, 58);
    SECP521R1_VERIFY_BITS_128(&c, 69);

    /* Add the carry out of column 7 to r8. What exceeds 57 bits has weight 2^521 = 1 (mod p)
     * and is below 2^12: it is added to r0 without propagating it further. */
    secp256k1_u128_accum_u64(&c, r8);
    SECP521R1_VERIFY_BITS_128(&c, 69);
    r8 = secp256k1_u128_to_u64(&c) & M57;
    secp256k1_u128_rshift(&c, 57);
    SECP521R1_VERIFY_BITS_128(&c, 12);
    r0 += secp256k1_u128_to_u64(&c);

    VERIFY_CHECK(r0 <= M58 + ((uint64_t)1 << 12));
    SECP521R1_VERIFY_BITS(r1, 58);
    SECP521R1_VERIFY_BITS(r2, 58);
    SECP521R1_VERIFY_BITS(r3, 58);
    SECP521R1_VERIFY_BITS(r4, 58);
    SECP521R1_VERIFY_BITS(r5, 58);
    SECP521R1_VERIFY_BITS(r6, 58);
    SECP521R1_VERIFY_BITS(r7, 58);
    SECP521R1_VERIFY_BITS(r8, 57);

    r[0] = r0;
    r[1] = r1;
    r[2] = r2;
    r[3] = r3;
    r[4] = r4;
    r[5] = r5;
    r[6] = r6;
    r[7] = r7;
    r[8] = r8;
}

/* Sets r = a^(2^n), for n >= 1. The limbs of a are within the limits of magnitude 8. r can
 * alias a.
 *
 * The squarings after the first one are the statements of secp521r1_fe_sqr_inner in a loop, on
 * limbs in local variables: the limbs are not stored and loaded again between two squarings. */
static void secp521r1_fe_sqrn_inner(uint64_t *r, const uint64_t *a, int n) {
    const uint64_t M58 = 0x3FFFFFFFFFFFFFFULL, M57 = 0x1FFFFFFFFFFFFFFULL;
    secp256k1_uint128 c;
    uint64_t d1, d2, d3, d4, d5, d6, d7, d8;
    uint64_t r0, r1, r2, r3, r4, r5, r6, r7, r8;
    uint64_t t0, t1, t2, t3, t4, t5, t6, t7, t8;

    VERIFY_CHECK(n >= 1);
    secp521r1_fe_sqr_inner(r, a);
    if (--n == 0) return;

    t0 = r[0];
    t1 = r[1];
    t2 = r[2];
    t3 = r[3];
    t4 = r[4];
    t5 = r[5];
    t6 = r[6];
    t7 = r[7];
    t8 = r[8];
    do {
        d1 = t1 * 2;
        d2 = t2 * 2;
        d3 = t3 * 2;
        d4 = t4 * 2;
        d5 = t5 * 2;
        d6 = t6 * 2;
        d7 = t7 * 2;
        d8 = t8 * 2;

        secp256k1_u128_mul(&c, t4, t4);
        secp256k1_u128_accum_mul(&c, t3, d5);
        secp256k1_u128_accum_mul(&c, t2, d6);
        secp256k1_u128_accum_mul(&c, t1, d7);
        secp256k1_u128_accum_mul(&c, t0, d8);
        SECP521R1_VERIFY_BITS_128(&c, 126);
        r8 = secp256k1_u128_to_u64(&c) & M57;
        secp256k1_u128_rshift(&c, 57);
        SECP521R1_VERIFY_BITS_128(&c, 69);

        secp256k1_u128_accum_mul(&c, d4, d5);
        secp256k1_u128_accum_mul(&c, d3, d6);
        secp256k1_u128_accum_mul(&c, d2, d7);
        secp256k1_u128_accum_mul(&c, d1, d8);
        secp256k1_u128_accum_mul(&c, t0, t0);
        SECP521R1_VERIFY_BITS_128(&c, 127);
        r0 = secp256k1_u128_to_u64(&c) & M58;
        secp256k1_u128_rshift(&c, 58);
        SECP521R1_VERIFY_BITS_128(&c, 69);

        secp256k1_u128_accum_mul(&c, t5, d5);
        secp256k1_u128_accum_mul(&c, d4, d6);
        secp256k1_u128_accum_mul(&c, d3, d7);
        secp256k1_u128_accum_mul(&c, d2, d8);
        secp256k1_u128_accum_mul(&c, t0, d1);
        SECP521R1_VERIFY_BITS_128(&c, 127);
        r1 = secp256k1_u128_to_u64(&c) & M58;
        secp256k1_u128_rshift(&c, 58);
        SECP521R1_VERIFY_BITS_128(&c, 69);

        secp256k1_u128_accum_mul(&c, d5, d6);
        secp256k1_u128_accum_mul(&c, d4, d7);
        secp256k1_u128_accum_mul(&c, d3, d8);
        secp256k1_u128_accum_mul(&c, t1, t1);
        secp256k1_u128_accum_mul(&c, t0, d2);
        SECP521R1_VERIFY_BITS_128(&c, 127);
        r2 = secp256k1_u128_to_u64(&c) & M58;
        secp256k1_u128_rshift(&c, 58);
        SECP521R1_VERIFY_BITS_128(&c, 69);

        secp256k1_u128_accum_mul(&c, t6, d6);
        secp256k1_u128_accum_mul(&c, d5, d7);
        secp256k1_u128_accum_mul(&c, d4, d8);
        secp256k1_u128_accum_mul(&c, t1, d2);
        secp256k1_u128_accum_mul(&c, t0, d3);
        SECP521R1_VERIFY_BITS_128(&c, 127);
        r3 = secp256k1_u128_to_u64(&c) & M58;
        secp256k1_u128_rshift(&c, 58);
        SECP521R1_VERIFY_BITS_128(&c, 69);

        secp256k1_u128_accum_mul(&c, d6, d7);
        secp256k1_u128_accum_mul(&c, d5, d8);
        secp256k1_u128_accum_mul(&c, t2, t2);
        secp256k1_u128_accum_mul(&c, t1, d3);
        secp256k1_u128_accum_mul(&c, t0, d4);
        SECP521R1_VERIFY_BITS_128(&c, 127);
        r4 = secp256k1_u128_to_u64(&c) & M58;
        secp256k1_u128_rshift(&c, 58);
        SECP521R1_VERIFY_BITS_128(&c, 69);

        secp256k1_u128_accum_mul(&c, t7, d7);
        secp256k1_u128_accum_mul(&c, d6, d8);
        secp256k1_u128_accum_mul(&c, t2, d3);
        secp256k1_u128_accum_mul(&c, t1, d4);
        secp256k1_u128_accum_mul(&c, t0, d5);
        SECP521R1_VERIFY_BITS_128(&c, 127);
        r5 = secp256k1_u128_to_u64(&c) & M58;
        secp256k1_u128_rshift(&c, 58);
        SECP521R1_VERIFY_BITS_128(&c, 69);

        secp256k1_u128_accum_mul(&c, d7, d8);
        secp256k1_u128_accum_mul(&c, t3, t3);
        secp256k1_u128_accum_mul(&c, t2, d4);
        secp256k1_u128_accum_mul(&c, t1, d5);
        secp256k1_u128_accum_mul(&c, t0, d6);
        SECP521R1_VERIFY_BITS_128(&c, 127);
        r6 = secp256k1_u128_to_u64(&c) & M58;
        secp256k1_u128_rshift(&c, 58);
        SECP521R1_VERIFY_BITS_128(&c, 69);

        secp256k1_u128_accum_mul(&c, t8, d8);
        secp256k1_u128_accum_mul(&c, t3, d4);
        secp256k1_u128_accum_mul(&c, t2, d5);
        secp256k1_u128_accum_mul(&c, t1, d6);
        secp256k1_u128_accum_mul(&c, t0, d7);
        SECP521R1_VERIFY_BITS_128(&c, 127);
        r7 = secp256k1_u128_to_u64(&c) & M58;
        secp256k1_u128_rshift(&c, 58);
        SECP521R1_VERIFY_BITS_128(&c, 69);

        /* Add the carry out of column 7 to r8. What exceeds 57 bits has weight 2^521 = 1 (mod p)
         * and is below 2^12: it is added to r0 without propagating it further. */
        secp256k1_u128_accum_u64(&c, r8);
        SECP521R1_VERIFY_BITS_128(&c, 69);
        r8 = secp256k1_u128_to_u64(&c) & M57;
        secp256k1_u128_rshift(&c, 57);
        SECP521R1_VERIFY_BITS_128(&c, 12);
        r0 += secp256k1_u128_to_u64(&c);

        t0 = r0;
        t1 = r1;
        t2 = r2;
        t3 = r3;
        t4 = r4;
        t5 = r5;
        t6 = r6;
        t7 = r7;
        t8 = r8;
    } while (--n);

    r[0] = t0;
    r[1] = t1;
    r[2] = t2;
    r[3] = t3;
    r[4] = t4;
    r[5] = t5;
    r[6] = t6;
    r[7] = t7;
    r[8] = t8;
}

#endif /* SECP521R1_FIELD_INNER9X58_IMPL_H */
