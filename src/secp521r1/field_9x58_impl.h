/***********************************************************************
 * Copyright (c) 2026 Pieter Wuille                                    *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP521R1_FIELD_REPR_IMPL_H
#define SECP521R1_FIELD_REPR_IMPL_H

#include "../checkmem.h"
#include "../util.h"
#include "field.h"
#include "../modinv64_impl.h"

#include "field_9x58_int128_impl.h"

/* The additions, negations, multiplications by small integers, halvings and conditional moves
 * below have one statement per limb instead of a loop over the limbs.
 *
 * GCC compiles such a loop as a loop from memory to memory. In the group operations, most of
 * these operations come in sequences of two or three between two multiplications or squarings,
 * and with loops every operation of a sequence stores its result, which the next one loads
 * again. With one statement per limb, GCC 15.3 merges the operations of a sequence, and a point
 * doubling is 4% faster. It combines statements into vector instructions, as it does with the
 * iterations of the loops. */

/* The largest values of the limbs 0..7 and of limb 8 of an element of magnitude 1. */
#define SECP521R1_FE_LIMB_BOUND (((uint64_t)1 << 58) + ((uint64_t)1 << 12))
#define SECP521R1_FE_LIMB8_BOUND (((uint64_t)1 << 57) + ((uint64_t)1 << 12))

SECP256K1_INLINE static void secp521r1_fe_copy(secp521r1_fe *r, const secp521r1_fe *a) {
    r->n[0] = a->n[0];
    r->n[1] = a->n[1];
    r->n[2] = a->n[2];
    r->n[3] = a->n[3];
    r->n[4] = a->n[4];
    r->n[5] = a->n[5];
    r->n[6] = a->n[6];
    r->n[7] = a->n[7];
    r->n[8] = a->n[8];
#ifdef VERIFY
    r->magnitude = a->magnitude;
    r->normalized = a->normalized;
#endif
}

#ifdef VERIFY
static void secp521r1_fe_impl_verify(const secp521r1_fe *a) {
    const uint64_t *d = a->n;
    int i;
    uint64_t all = 0x3FFFFFFFFFFFFFFULL;
    for (i = 0; i < 8; i++) {
        VERIFY_CHECK(d[i] <= SECP521R1_FE_LIMB_BOUND * (uint64_t)a->magnitude);
        all &= d[i];
    }
    VERIFY_CHECK(d[8] <= SECP521R1_FE_LIMB8_BOUND * (uint64_t)a->magnitude);
    if (a->normalized) {
        for (i = 0; i < 8; i++) {
            VERIFY_CHECK(d[i] <= 0x3FFFFFFFFFFFFFFULL);
        }
        /* P-521 has p = 2^521 - 1. */
        VERIFY_CHECK(d[8] <= 0x1FFFFFFFFFFFFFFULL);
        VERIFY_CHECK((d[8] != 0x1FFFFFFFFFFFFFFULL) | (all != 0x3FFFFFFFFFFFFFFULL));
    }
}
#endif

static void secp521r1_fe_impl_get_bounds(secp521r1_fe *r, int m) {
    int i;
    for (i = 0; i < 8; i++) {
        r->n[i] = SECP521R1_FE_LIMB_BOUND * (uint64_t)m;
    }
    r->n[8] = SECP521R1_FE_LIMB8_BOUND * (uint64_t)m;
}

static void secp521r1_fe_impl_normalize(secp521r1_fe *r) {
    uint64_t t[9], x, all = 0x3FFFFFFFFFFFFFFULL;
    int i;
    memcpy(t, r->n, sizeof(t));

    /* Fold bit 521 using 2^521 = 1 (mod p). At magnitude 32, x <= 32
     * and t[0..7] <= 2^63 + 2^17, so each addition below fits in uint64_t.
     * Each carry is at most 32. After this pass t[0..7] < 2^58 and
     * t[8] <= 2^57 + 31, so at most one final reduction is needed. */
    x = t[8] >> 57; t[8] &= 0x1FFFFFFFFFFFFFFULL;
    t[0] += x;
    for (i = 0; i < 8; i++) {
        t[i + 1] += t[i] >> 58;
        t[i] &= 0x3FFFFFFFFFFFFFFULL;
        all &= t[i];
    }
    SECP521R1_VERIFY_BITS(t[8], 58);
    x = (t[8] >> 57) | ((t[8] == 0x1FFFFFFFFFFFFFFULL) & (all == 0x3FFFFFFFFFFFFFFULL));

    /* Adding 1 and discarding bit 521 subtracts p. Always execute this
     * pass, including when x is zero, for constant-time behavior. */
    t[0] += x;
    for (i = 0; i < 8; i++) {
        t[i + 1] += t[i] >> 58;
        t[i] &= 0x3FFFFFFFFFFFFFFULL;
    }
    VERIFY_CHECK(t[8] >> 57 == x);
    t[8] &= 0x1FFFFFFFFFFFFFFULL;
    memcpy(r->n, t, sizeof(t));
}

static void secp521r1_fe_impl_normalize_weak(secp521r1_fe *r) {
    uint64_t t0 = r->n[0], t1 = r->n[1], t2 = r->n[2];
    uint64_t t3 = r->n[3], t4 = r->n[4], t5 = r->n[5];
    uint64_t t6 = r->n[6], t7 = r->n[7], t8 = r->n[8];

    uint64_t x = t8 >> 57; t8 &= 0x1FFFFFFFFFFFFFFULL;

    /* At magnitude <= 32, x and every carry are <= 32. Adding these to
     * limbs <= 2^63 + 2^17 cannot overflow. The carry pass leaves a value in
     * [0, 2^521 + 32*2^464 - 2], below 2p, with magnitude 1. */
    VERIFY_CHECK(x <= 32);
    t0 += x;
    t1 += t0 >> 58; t0 &= 0x3FFFFFFFFFFFFFFULL;
    t2 += t1 >> 58; t1 &= 0x3FFFFFFFFFFFFFFULL;
    t3 += t2 >> 58; t2 &= 0x3FFFFFFFFFFFFFFULL;
    t4 += t3 >> 58; t3 &= 0x3FFFFFFFFFFFFFFULL;
    t5 += t4 >> 58; t4 &= 0x3FFFFFFFFFFFFFFULL;
    t6 += t5 >> 58; t5 &= 0x3FFFFFFFFFFFFFFULL;
    t7 += t6 >> 58; t6 &= 0x3FFFFFFFFFFFFFFULL;
    t8 += t7 >> 58; t7 &= 0x3FFFFFFFFFFFFFFULL;
    VERIFY_CHECK(t8 <= 0x1FFFFFFFFFFFFFFULL + 32);

    r->n[0] = t0; r->n[1] = t1; r->n[2] = t2;
    r->n[3] = t3; r->n[4] = t4; r->n[5] = t5;
    r->n[6] = t6; r->n[7] = t7; r->n[8] = t8;
}

static void secp521r1_fe_impl_normalize_var(secp521r1_fe *r) {
    uint64_t t0 = r->n[0], t1 = r->n[1], t2 = r->n[2];
    uint64_t t3 = r->n[3], t4 = r->n[4], t5 = r->n[5];
    uint64_t t6 = r->n[6], t7 = r->n[7], t8 = r->n[8];
    uint64_t all = 0x3FFFFFFFFFFFFFFULL;
    uint64_t x = t8 >> 57; t8 &= 0x1FFFFFFFFFFFFFFULL;

    /* The carry pass leaves [0, 2^521 + 32*2^464 - 2], so subtract p at most once. */
    VERIFY_CHECK(x <= 32);
    t0 += x;
    t1 += t0 >> 58; t0 &= 0x3FFFFFFFFFFFFFFULL; all &= t0;
    t2 += t1 >> 58; t1 &= 0x3FFFFFFFFFFFFFFULL; all &= t1;
    t3 += t2 >> 58; t2 &= 0x3FFFFFFFFFFFFFFULL; all &= t2;
    t4 += t3 >> 58; t3 &= 0x3FFFFFFFFFFFFFFULL; all &= t3;
    t5 += t4 >> 58; t4 &= 0x3FFFFFFFFFFFFFFULL; all &= t4;
    t6 += t5 >> 58; t5 &= 0x3FFFFFFFFFFFFFFULL; all &= t5;
    t7 += t6 >> 58; t6 &= 0x3FFFFFFFFFFFFFFULL; all &= t6;
    t8 += t7 >> 58; t7 &= 0x3FFFFFFFFFFFFFFULL; all &= t7;
    VERIFY_CHECK(t8 <= 0x1FFFFFFFFFFFFFFULL + 32);
    x = (t8 >> 57) | ((t8 == 0x1FFFFFFFFFFFFFFULL) & (all == 0x3FFFFFFFFFFFFFFULL));

    if (x) {
        t0++;
        t1 += t0 >> 58; t0 &= 0x3FFFFFFFFFFFFFFULL;
        t2 += t1 >> 58; t1 &= 0x3FFFFFFFFFFFFFFULL;
        t3 += t2 >> 58; t2 &= 0x3FFFFFFFFFFFFFFULL;
        t4 += t3 >> 58; t3 &= 0x3FFFFFFFFFFFFFFULL;
        t5 += t4 >> 58; t4 &= 0x3FFFFFFFFFFFFFFULL;
        t6 += t5 >> 58; t5 &= 0x3FFFFFFFFFFFFFFULL;
        t7 += t6 >> 58; t6 &= 0x3FFFFFFFFFFFFFFULL;
        t8 += t7 >> 58; t7 &= 0x3FFFFFFFFFFFFFFULL;
        VERIFY_CHECK(t8 >> 57 == 1);
        t8 &= 0x1FFFFFFFFFFFFFFULL;
    }

    r->n[0] = t0; r->n[1] = t1; r->n[2] = t2;
    r->n[3] = t3; r->n[4] = t4; r->n[5] = t5;
    r->n[6] = t6; r->n[7] = t7; r->n[8] = t8;
}

static int secp521r1_fe_impl_normalizes_to_zero(const secp521r1_fe *r) {
    uint64_t t0 = r->n[0], t1 = r->n[1], t2 = r->n[2];
    uint64_t t3 = r->n[3], t4 = r->n[4], t5 = r->n[5];
    uint64_t t6 = r->n[6], t7 = r->n[7], t8 = r->n[8];
    uint64_t z0, z1;
    uint64_t x = t8 >> 57; t8 &= 0x1FFFFFFFFFFFFFFULL;

    /* The carry pass leaves [0, 2^521 + 32*2^464 - 2] < 2p: only 0 and p are zero. */
    VERIFY_CHECK(x <= 32);
    t0 += x;
    t1 += t0 >> 58; t0 &= 0x3FFFFFFFFFFFFFFULL; z0 = t0; z1 = t0;
    t2 += t1 >> 58; t1 &= 0x3FFFFFFFFFFFFFFULL; z0 |= t1; z1 &= t1;
    t3 += t2 >> 58; t2 &= 0x3FFFFFFFFFFFFFFULL; z0 |= t2; z1 &= t2;
    t4 += t3 >> 58; t3 &= 0x3FFFFFFFFFFFFFFULL; z0 |= t3; z1 &= t3;
    t5 += t4 >> 58; t4 &= 0x3FFFFFFFFFFFFFFULL; z0 |= t4; z1 &= t4;
    t6 += t5 >> 58; t5 &= 0x3FFFFFFFFFFFFFFULL; z0 |= t5; z1 &= t5;
    t7 += t6 >> 58; t6 &= 0x3FFFFFFFFFFFFFFULL; z0 |= t6; z1 &= t6;
    t8 += t7 >> 58; t7 &= 0x3FFFFFFFFFFFFFFULL; z0 |= t7; z1 &= t7;
    z0 |= t8; z1 &= t8 ^ 0x200000000000000ULL;
    VERIFY_CHECK(t8 <= 0x1FFFFFFFFFFFFFFULL + 32);

    return (z0 == 0) | (z1 == 0x3FFFFFFFFFFFFFFULL);
}

static int secp521r1_fe_impl_normalizes_to_zero_var(const secp521r1_fe *r) {
    uint64_t t0 = r->n[0], t8 = r->n[8];
    uint64_t t1, t2, t3, t4, t5, t6, t7;
    uint64_t z0, z1;
    uint64_t x = t8 >> 57;

    /* The carry pass leaves [0, 2^521 + 32*2^464 - 2] < 2p: only 0 and p are zero. */
    VERIFY_CHECK(x <= 32);
    t0 += x;
    z0 = t0 & 0x3FFFFFFFFFFFFFFULL;
    z1 = z0;

    if ((z0 != 0) & (z1 != 0x3FFFFFFFFFFFFFFULL)) {
        return 0;
    }

    t1 = r->n[1]; t2 = r->n[2]; t3 = r->n[3];
    t4 = r->n[4]; t5 = r->n[5]; t6 = r->n[6];
    t7 = r->n[7];
    t8 &= 0x1FFFFFFFFFFFFFFULL;
    t1 += t0 >> 58;
    t2 += t1 >> 58; t1 &= 0x3FFFFFFFFFFFFFFULL; z0 |= t1; z1 &= t1;
    t3 += t2 >> 58; t2 &= 0x3FFFFFFFFFFFFFFULL; z0 |= t2; z1 &= t2;
    t4 += t3 >> 58; t3 &= 0x3FFFFFFFFFFFFFFULL; z0 |= t3; z1 &= t3;
    t5 += t4 >> 58; t4 &= 0x3FFFFFFFFFFFFFFULL; z0 |= t4; z1 &= t4;
    t6 += t5 >> 58; t5 &= 0x3FFFFFFFFFFFFFFULL; z0 |= t5; z1 &= t5;
    t7 += t6 >> 58; t6 &= 0x3FFFFFFFFFFFFFFULL; z0 |= t6; z1 &= t6;
    t8 += t7 >> 58; t7 &= 0x3FFFFFFFFFFFFFFULL; z0 |= t7; z1 &= t7;
    z0 |= t8; z1 &= t8 ^ 0x200000000000000ULL;
    VERIFY_CHECK(t8 <= 0x1FFFFFFFFFFFFFFULL + 32);

    return (z0 == 0) | (z1 == 0x3FFFFFFFFFFFFFFULL);
}

SECP256K1_INLINE static void secp521r1_fe_impl_set_int_unchecked(secp521r1_fe *r, int a) {
    int i;
    r->n[0] = a;
    for (i = 1; i < 9; i++) {
        r->n[i] = 0;
    }
}

SECP256K1_INLINE static int secp521r1_fe_impl_is_zero(const secp521r1_fe *a) {
    uint64_t z = 0;
    int i;
    for (i = 0; i < 9; i++) {
        z |= a->n[i];
    }
    return z == 0;
}

SECP256K1_INLINE static int secp521r1_fe_impl_is_odd(const secp521r1_fe *a) {
    return a->n[0] & 1;
}

static int secp521r1_fe_impl_cmp_var(const secp521r1_fe *a, const secp521r1_fe *b) {
    int i;
    for (i = 8; i >= 0; i--) {
        if (a->n[i] > b->n[i]) {
            return 1;
        }
        if (a->n[i] < b->n[i]) {
            return -1;
        }
    }
    return 0;
}

static void secp521r1_fe_impl_set_b66_mod(secp521r1_fe *r, const unsigned char *a) {
    /* Limb i < 8 takes bits 58*i..58*i+57 of the 528-bit big endian input. */
    r->n[0] = (uint64_t)a[65]
            | ((uint64_t)a[64] << 8)
            | ((uint64_t)a[63] << 16)
            | ((uint64_t)a[62] << 24)
            | ((uint64_t)a[61] << 32)
            | ((uint64_t)a[60] << 40)
            | ((uint64_t)a[59] << 48)
            | (((uint64_t)a[58] & 0x3) << 56);
    r->n[1] = (((uint64_t)a[58] >> 2) & 0x3F)
            | ((uint64_t)a[57] << 6)
            | ((uint64_t)a[56] << 14)
            | ((uint64_t)a[55] << 22)
            | ((uint64_t)a[54] << 30)
            | ((uint64_t)a[53] << 38)
            | ((uint64_t)a[52] << 46)
            | (((uint64_t)a[51] & 0xF) << 54);
    r->n[2] = (((uint64_t)a[51] >> 4) & 0xF)
            | ((uint64_t)a[50] << 4)
            | ((uint64_t)a[49] << 12)
            | ((uint64_t)a[48] << 20)
            | ((uint64_t)a[47] << 28)
            | ((uint64_t)a[46] << 36)
            | ((uint64_t)a[45] << 44)
            | (((uint64_t)a[44] & 0x3F) << 52);
    r->n[3] = (((uint64_t)a[44] >> 6) & 0x3)
            | ((uint64_t)a[43] << 2)
            | ((uint64_t)a[42] << 10)
            | ((uint64_t)a[41] << 18)
            | ((uint64_t)a[40] << 26)
            | ((uint64_t)a[39] << 34)
            | ((uint64_t)a[38] << 42)
            | ((uint64_t)a[37] << 50);
    r->n[4] = (uint64_t)a[36]
            | ((uint64_t)a[35] << 8)
            | ((uint64_t)a[34] << 16)
            | ((uint64_t)a[33] << 24)
            | ((uint64_t)a[32] << 32)
            | ((uint64_t)a[31] << 40)
            | ((uint64_t)a[30] << 48)
            | (((uint64_t)a[29] & 0x3) << 56);
    r->n[5] = (((uint64_t)a[29] >> 2) & 0x3F)
            | ((uint64_t)a[28] << 6)
            | ((uint64_t)a[27] << 14)
            | ((uint64_t)a[26] << 22)
            | ((uint64_t)a[25] << 30)
            | ((uint64_t)a[24] << 38)
            | ((uint64_t)a[23] << 46)
            | (((uint64_t)a[22] & 0xF) << 54);
    r->n[6] = (((uint64_t)a[22] >> 4) & 0xF)
            | ((uint64_t)a[21] << 4)
            | ((uint64_t)a[20] << 12)
            | ((uint64_t)a[19] << 20)
            | ((uint64_t)a[18] << 28)
            | ((uint64_t)a[17] << 36)
            | ((uint64_t)a[16] << 44)
            | (((uint64_t)a[15] & 0x3F) << 52);
    r->n[7] = (((uint64_t)a[15] >> 6) & 0x3)
            | ((uint64_t)a[14] << 2)
            | ((uint64_t)a[13] << 10)
            | ((uint64_t)a[12] << 18)
            | ((uint64_t)a[11] << 26)
            | ((uint64_t)a[10] << 34)
            | ((uint64_t)a[9] << 42)
            | ((uint64_t)a[8] << 50);
    r->n[8] = (uint64_t)a[7]
            | ((uint64_t)a[6] << 8)
            | ((uint64_t)a[5] << 16)
            | ((uint64_t)a[4] << 24)
            | ((uint64_t)a[3] << 32)
            | ((uint64_t)a[2] << 40)
            | ((uint64_t)a[1] << 48)
            | ((uint64_t)a[0] << 56);
    /* The top limb contains all 64 bits, including the seven overflow bits.
     * Fold these before invoking normalization's magnitude-32 bound. */
    r->n[0] += r->n[8] >> 57;
    r->n[8] &= 0x1FFFFFFFFFFFFFFULL;
    secp521r1_fe_impl_normalize(r);
}

static int secp521r1_fe_impl_set_b66_limit(secp521r1_fe *r, const unsigned char *a) {
    unsigned int all = 0xff;
    int i, overflow;
    for (i = 1; i < 66; i++) {
        all &= a[i];
    }
    overflow = (a[0] > 1) | ((a[0] == 1) & (all == 0xff));
    secp521r1_fe_impl_set_b66_mod(r, a);
    return !overflow;
}

/** Convert a field element to a 66-byte big endian value. Requires the input to be normalized */
static void secp521r1_fe_impl_get_b66(unsigned char *r, const secp521r1_fe *a) {
    int i, limb, shift;
    uint64_t v;
    /* Output byte 65-i holds bits 8*i..8*i+7, which can span two limbs. */
    for (i = 0; i < 66; i++) {
        limb = (8 * i) / 58;
        shift = (8 * i) % 58;
        v = a->n[limb] >> shift;
        if (shift > 50 && limb < 8) {
            v |= a->n[limb + 1] << (58 - shift);
        }
        r[65 - i] = v & 0xFF;
    }
}

SECP256K1_INLINE static void secp521r1_fe_impl_negate_unchecked(secp521r1_fe *r, const secp521r1_fe *a, int m) {
    const uint64_t c = 0x3FFFFFFFFFFFFFFULL * (uint64_t)(m + 1);
    const uint64_t c8 = 0x1FFFFFFFFFFFFFFULL * (uint64_t)(m + 1);
    /* For all legal values of m (0..31), the left side in each subtraction
     * is at least the largest input limb of magnitude m, as
     * 2^58 - 1 >= m * (2^12 + 1), and fits in uint64_t. The result represents
     * (m+1)*p - a and satisfies the magnitude-(m+1) bounds. */
    VERIFY_CHECK(0x3FFFFFFFFFFFFFFULL * (uint64_t)(m + 1) >= SECP521R1_FE_LIMB_BOUND * (uint64_t)m);
    VERIFY_CHECK(0x1FFFFFFFFFFFFFFULL * (uint64_t)(m + 1) >= SECP521R1_FE_LIMB8_BOUND * (uint64_t)m);
    r->n[0] = c - a->n[0];
    r->n[1] = c - a->n[1];
    r->n[2] = c - a->n[2];
    r->n[3] = c - a->n[3];
    r->n[4] = c - a->n[4];
    r->n[5] = c - a->n[5];
    r->n[6] = c - a->n[6];
    r->n[7] = c - a->n[7];
    r->n[8] = c8 - a->n[8];
}

SECP256K1_INLINE static void secp521r1_fe_impl_mul_int_unchecked(secp521r1_fe *r, int a) {
    r->n[0] *= a;
    r->n[1] *= a;
    r->n[2] *= a;
    r->n[3] *= a;
    r->n[4] *= a;
    r->n[5] *= a;
    r->n[6] *= a;
    r->n[7] *= a;
    r->n[8] *= a;
}

SECP256K1_INLINE static void secp521r1_fe_impl_add(secp521r1_fe *r, const secp521r1_fe *a) {
    r->n[0] += a->n[0];
    r->n[1] += a->n[1];
    r->n[2] += a->n[2];
    r->n[3] += a->n[3];
    r->n[4] += a->n[4];
    r->n[5] += a->n[5];
    r->n[6] += a->n[6];
    r->n[7] += a->n[7];
    r->n[8] += a->n[8];
}

SECP256K1_INLINE static void secp521r1_fe_impl_mul(secp521r1_fe *r, const secp521r1_fe *a, const secp521r1_fe * SECP256K1_RESTRICT b) {
    secp521r1_fe_mul_inner(r->n, a->n, b->n);
}

SECP256K1_INLINE static void secp521r1_fe_impl_sqr(secp521r1_fe *r, const secp521r1_fe *a) {
    secp521r1_fe_sqr_inner(r->n, a->n);
}

SECP256K1_INLINE static void secp521r1_fe_impl_sqrn(secp521r1_fe *r, const secp521r1_fe *a, int n) {
    secp521r1_fe_sqrn_inner(r->n, a->n, n);
}

SECP256K1_INLINE static void secp521r1_fe_impl_cmov(secp521r1_fe *r, const secp521r1_fe *a, int flag) {
    uint64_t mask0, mask1;
    volatile int vflag = flag;
    VERIFY_CHECK(flag == 0 || flag == 1);
    SECP256K1_CHECKMEM_CHECK_VERIFY(r->n, sizeof(r->n));
    mask0 = vflag + ~((uint64_t)0);
    mask1 = ~mask0;
    r->n[0] = (r->n[0] & mask0) | (a->n[0] & mask1);
    r->n[1] = (r->n[1] & mask0) | (a->n[1] & mask1);
    r->n[2] = (r->n[2] & mask0) | (a->n[2] & mask1);
    r->n[3] = (r->n[3] & mask0) | (a->n[3] & mask1);
    r->n[4] = (r->n[4] & mask0) | (a->n[4] & mask1);
    r->n[5] = (r->n[5] & mask0) | (a->n[5] & mask1);
    r->n[6] = (r->n[6] & mask0) | (a->n[6] & mask1);
    r->n[7] = (r->n[7] & mask0) | (a->n[7] & mask1);
    r->n[8] = (r->n[8] & mask0) | (a->n[8] & mask1);
}

static SECP256K1_INLINE void secp521r1_fe_impl_half(secp521r1_fe *r) {
    uint64_t lo, hi;
    uint64_t one = (uint64_t)1;
    uint64_t odd = r->n[0] & one;

    /* If r is odd, (r + p)/2 = (r - 1)/2 + 2^520, so clear the lowest bit, shift all
     * limbs right by one bit, and add the lowest bit at position 520 = 58*8 + 56.
     *
     * Bounds analysis (over the rationals), with m = r->magnitude,
     * C = 2^58 + 2^12 and D = 2^57 + 2^12, the limits of the limbs for magnitude 1:
     *
     *     limbs 0..7: at most C * m / 2, plus the lowest bit of the next limb at
     *                 position 57: <= C * m / 2 + 2^57 <= C * (m/2 + 1/2)
     *     limb 8:     at most D * m / 2, plus 2^56: <= D * (m/2 + 1/2)
     *
     * so the output magnitude M has to satisfy M >= m/2 + 1/2, and the smallest
     * such integer is M = floor(m/2) + 1.
     */
    lo = r->n[0] - odd;
    hi = r->n[1]; r->n[0] = (lo >> 1) + ((hi & one) << 57); lo = hi;
    hi = r->n[2]; r->n[1] = (lo >> 1) + ((hi & one) << 57); lo = hi;
    hi = r->n[3]; r->n[2] = (lo >> 1) + ((hi & one) << 57); lo = hi;
    hi = r->n[4]; r->n[3] = (lo >> 1) + ((hi & one) << 57); lo = hi;
    hi = r->n[5]; r->n[4] = (lo >> 1) + ((hi & one) << 57); lo = hi;
    hi = r->n[6]; r->n[5] = (lo >> 1) + ((hi & one) << 57); lo = hi;
    hi = r->n[7]; r->n[6] = (lo >> 1) + ((hi & one) << 57); lo = hi;
    hi = r->n[8]; r->n[7] = (lo >> 1) + ((hi & one) << 57); lo = hi;
    r->n[8] = (lo >> 1) + (odd << 56);
}

static SECP256K1_INLINE void secp521r1_fe_storage_cmov(secp521r1_fe_storage *r, const secp521r1_fe_storage *a, int flag) {
    uint64_t mask0, mask1;
    volatile int vflag = flag;
    VERIFY_CHECK(flag == 0 || flag == 1);
    SECP256K1_CHECKMEM_CHECK_VERIFY(r->n, sizeof(r->n));
    mask0 = vflag + ~((uint64_t)0);
    mask1 = ~mask0;
    /* One statement per limb instead of a loop: a constant-time table lookup calls this
     * function for every entry of the table, with the same r. With a loop, GCC stores r
     * after every entry and loads it again for the next one, and each of these loads has to
     * wait for the store before it. With these statements it keeps r in registers for the
     * whole table. */
    r->n[0] = (r->n[0] & mask0) | (a->n[0] & mask1);
    r->n[1] = (r->n[1] & mask0) | (a->n[1] & mask1);
    r->n[2] = (r->n[2] & mask0) | (a->n[2] & mask1);
    r->n[3] = (r->n[3] & mask0) | (a->n[3] & mask1);
    r->n[4] = (r->n[4] & mask0) | (a->n[4] & mask1);
    r->n[5] = (r->n[5] & mask0) | (a->n[5] & mask1);
    r->n[6] = (r->n[6] & mask0) | (a->n[6] & mask1);
    r->n[7] = (r->n[7] & mask0) | (a->n[7] & mask1);
    r->n[8] = (r->n[8] & mask0) | (a->n[8] & mask1);
}

static void secp521r1_fe_impl_to_storage(secp521r1_fe_storage *r, const secp521r1_fe *a) {
    r->n[0] = a->n[0] | a->n[1] << 58;
    r->n[1] = a->n[1] >> 6 | a->n[2] << 52;
    r->n[2] = a->n[2] >> 12 | a->n[3] << 46;
    r->n[3] = a->n[3] >> 18 | a->n[4] << 40;
    r->n[4] = a->n[4] >> 24 | a->n[5] << 34;
    r->n[5] = a->n[5] >> 30 | a->n[6] << 28;
    r->n[6] = a->n[6] >> 36 | a->n[7] << 22;
    r->n[7] = a->n[7] >> 42 | a->n[8] << 16;
    r->n[8] = a->n[8] >> 48;
}

static SECP256K1_INLINE void secp521r1_fe_impl_from_storage(secp521r1_fe *r, const secp521r1_fe_storage *a) {
    r->n[0] = (a->n[0]) & 0x3FFFFFFFFFFFFFFULL;
    r->n[1] = (a->n[0] >> 58 | a->n[1] << 6) & 0x3FFFFFFFFFFFFFFULL;
    r->n[2] = (a->n[1] >> 52 | a->n[2] << 12) & 0x3FFFFFFFFFFFFFFULL;
    r->n[3] = (a->n[2] >> 46 | a->n[3] << 18) & 0x3FFFFFFFFFFFFFFULL;
    r->n[4] = (a->n[3] >> 40 | a->n[4] << 24) & 0x3FFFFFFFFFFFFFFULL;
    r->n[5] = (a->n[4] >> 34 | a->n[5] << 30) & 0x3FFFFFFFFFFFFFFULL;
    r->n[6] = (a->n[5] >> 28 | a->n[6] << 36) & 0x3FFFFFFFFFFFFFFULL;
    r->n[7] = (a->n[6] >> 22 | a->n[7] << 42) & 0x3FFFFFFFFFFFFFFULL;
    r->n[8] = (a->n[7] >> 16 | a->n[8] << 48) & 0x1FFFFFFFFFFFFFFULL;
}

static void secp521r1_fe_from_signed62(secp521r1_fe *r, const secp256k1_modinv64_521_signed62 *a) {
    int i;
    /* Inverse outputs are in [0,M), so limb 8 has at most 521-8*62 = 25 bits. */
    for (i = 0; i < 8; ++i) {
        VERIFY_CHECK((uint64_t)a->v[i] >> 62 == 0);
    }
    VERIFY_CHECK((uint64_t)a->v[8] >> 25 == 0);

    r->n[0] = ((uint64_t)a->v[0]) & 0x3FFFFFFFFFFFFFFULL;
    r->n[1] = ((uint64_t)a->v[0] >> 58 | (uint64_t)a->v[1] << 4) & 0x3FFFFFFFFFFFFFFULL;
    r->n[2] = ((uint64_t)a->v[1] >> 54 | (uint64_t)a->v[2] << 8) & 0x3FFFFFFFFFFFFFFULL;
    r->n[3] = ((uint64_t)a->v[2] >> 50 | (uint64_t)a->v[3] << 12) & 0x3FFFFFFFFFFFFFFULL;
    r->n[4] = ((uint64_t)a->v[3] >> 46 | (uint64_t)a->v[4] << 16) & 0x3FFFFFFFFFFFFFFULL;
    r->n[5] = ((uint64_t)a->v[4] >> 42 | (uint64_t)a->v[5] << 20) & 0x3FFFFFFFFFFFFFFULL;
    r->n[6] = ((uint64_t)a->v[5] >> 38 | (uint64_t)a->v[6] << 24) & 0x3FFFFFFFFFFFFFFULL;
    r->n[7] = ((uint64_t)a->v[6] >> 34 | (uint64_t)a->v[7] << 28) & 0x3FFFFFFFFFFFFFFULL;
    r->n[8] = ((uint64_t)a->v[7] >> 30 | (uint64_t)a->v[8] << 32) & 0x1FFFFFFFFFFFFFFULL;
}

static void secp521r1_fe_to_signed62(secp256k1_modinv64_521_signed62 *r, const secp521r1_fe *a) {
    SECP521R1_FE_VERIFY(a);
    VERIFY_CHECK(a->normalized);
    r->v[0] = ((uint64_t)a->n[0] | (uint64_t)a->n[1] << 58) & 0x3FFFFFFFFFFFFFFFULL;
    r->v[1] = ((uint64_t)a->n[1] >> 4 | (uint64_t)a->n[2] << 54) & 0x3FFFFFFFFFFFFFFFULL;
    r->v[2] = ((uint64_t)a->n[2] >> 8 | (uint64_t)a->n[3] << 50) & 0x3FFFFFFFFFFFFFFFULL;
    r->v[3] = ((uint64_t)a->n[3] >> 12 | (uint64_t)a->n[4] << 46) & 0x3FFFFFFFFFFFFFFFULL;
    r->v[4] = ((uint64_t)a->n[4] >> 16 | (uint64_t)a->n[5] << 42) & 0x3FFFFFFFFFFFFFFFULL;
    r->v[5] = ((uint64_t)a->n[5] >> 20 | (uint64_t)a->n[6] << 38) & 0x3FFFFFFFFFFFFFFFULL;
    r->v[6] = ((uint64_t)a->n[6] >> 24 | (uint64_t)a->n[7] << 34) & 0x3FFFFFFFFFFFFFFFULL;
    r->v[7] = ((uint64_t)a->n[7] >> 28 | (uint64_t)a->n[8] << 30) & 0x3FFFFFFFFFFFFFFFULL;
    r->v[8] = ((uint64_t)a->n[8] >> 32) & 0x1FFFFFFULL;
}

static const secp256k1_modinv64_521_modinfo secp521r1_const_modinfo_fe = {
    {{-1, 0, 0, 0, 0, 0, 0, 0, 0x2000000LL}},
    0x3FFFFFFFFFFFFFFFULL
};

static void secp521r1_fe_impl_inv(secp521r1_fe *r, const secp521r1_fe *x) {
    secp521r1_fe tmp;
    secp256k1_modinv64_521_signed62 s;

    secp521r1_fe_copy(&tmp, x);

    secp521r1_fe_normalize(&tmp);
    secp521r1_fe_to_signed62(&s, &tmp);
    secp256k1_modinv64_521(&s, &secp521r1_const_modinfo_fe);
    secp521r1_fe_from_signed62(r, &s);
}

static void secp521r1_fe_impl_inv_var(secp521r1_fe *r, const secp521r1_fe *x) {
    secp521r1_fe tmp;
    secp256k1_modinv64_521_signed62 s;

    secp521r1_fe_copy(&tmp, x);

    secp521r1_fe_normalize_var(&tmp);
    secp521r1_fe_to_signed62(&s, &tmp);
    secp256k1_modinv64_521_var(&s, &secp521r1_const_modinfo_fe);
    secp521r1_fe_from_signed62(r, &s);
}

#endif /* SECP521R1_FIELD_REPR_IMPL_H */
