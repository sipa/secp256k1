/***********************************************************************
 * Copyright (c) 2026 Pieter Wuille                                    *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP521R1_SCALAR_REPR_IMPL_H
#define SECP521R1_SCALAR_REPR_IMPL_H

#include "../checkmem.h"
#include "../int128.h"
#include "../util.h"

/* Limbs of the P-521 group order n. */
static const uint64_t secp521r1_scalar_order[9] = {
    0xBB6FB71E91386409ULL, 0x3BB5C9B8899C47AEULL, 0x7FCC0148F709A5D0ULL,
    0x51868783BF2F966BULL, 0xFFFFFFFFFFFFFFFAULL, 0xFFFFFFFFFFFFFFFFULL,
    0xFFFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFFULL, 0x00000000000001FFULL
};

/* Limbs of c = 2^521 - n < 2^260. */
static const uint64_t secp521r1_scalar_order_c[5] = {
    0x449048E16EC79BF7ULL, 0xC44A36477663B851ULL, 0x8033FEB708F65A2FULL,
    0xAE79787C40D06994ULL, 0x0000000000000005ULL
};

/* Limbs of floor(n/2). */
static const uint64_t secp521r1_scalar_order_half[9] = {
    0x5DB7DB8F489C3204ULL, 0x1DDAE4DC44CE23D7ULL, 0xBFE600A47B84D2E8ULL,
    0x28C343C1DF97CB35ULL, 0xFFFFFFFFFFFFFFFDULL, 0xFFFFFFFFFFFFFFFFULL,
    0xFFFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFFULL, 0x00000000000000FFULL
};

SECP256K1_INLINE static void secp521r1_scalar_copy(secp521r1_scalar *r, const secp521r1_scalar *a) {
    r->d[0] = a->d[0];
    r->d[1] = a->d[1];
    r->d[2] = a->d[2];
    r->d[3] = a->d[3];
    r->d[4] = a->d[4];
    r->d[5] = a->d[5];
    r->d[6] = a->d[6];
    r->d[7] = a->d[7];
    r->d[8] = a->d[8];
}

SECP256K1_INLINE static void secp521r1_scalar_set_int(secp521r1_scalar *r, unsigned int v) {
    int i;
    r->d[0] = v;
    for (i = 1; i < 9; ++i) {
        r->d[i] = 0;
    }

    SECP521R1_SCALAR_VERIFY(r);
}

SECP256K1_INLINE static uint32_t secp521r1_scalar_get_bits_limb32(const secp521r1_scalar *a, unsigned int offset, unsigned int count) {
    SECP521R1_SCALAR_VERIFY(a);
    VERIFY_CHECK(count > 0 && count <= 32);
    VERIFY_CHECK(offset <= 576 - count);
    VERIFY_CHECK((offset + count - 1) >> 5 == offset >> 5);

    return (a->d[offset >> 6] >> (offset & 0x3F)) & (0xFFFFFFFF >> (32 - count));
}

SECP256K1_INLINE static uint32_t secp521r1_scalar_get_bits_var(const secp521r1_scalar *a, unsigned int offset, unsigned int count) {
    SECP521R1_SCALAR_VERIFY(a);
    VERIFY_CHECK(count > 0 && count <= 32);
    VERIFY_CHECK(offset <= 576 - count);

    if ((offset + count - 1) >> 6 == offset >> 6) {
        return (a->d[offset >> 6] >> (offset & 0x3F)) & (0xFFFFFFFF >> (32 - count));
    } else {
        VERIFY_CHECK((offset >> 6) + 1 < 9);
        VERIFY_CHECK((offset & 0x3F) > 0);
        return ((a->d[offset >> 6] >> (offset & 0x3F)) | (a->d[(offset >> 6) + 1] << (64 - (offset & 0x3F)))) & (0xFFFFFFFF >> (32 - count));
    }
}

SECP256K1_INLINE static int secp521r1_scalar_check_overflow(const secp521r1_scalar *a) {
    int i, yes = 0, no = 0;
    /* Compare with n limb by limb, most significant first: the first
     * differing limb decides. Returns a >= n. */
    for (i = 8; i >= 0; --i) {
        yes |= (a->d[i] > secp521r1_scalar_order[i]) & ~no;
        no |= (a->d[i] < secp521r1_scalar_order[i]) & ~yes;
    }
    return !no;
}

/* Subtract n if overflow is set. The input must be less than 2n. */
SECP256K1_INLINE static int secp521r1_scalar_reduce(secp521r1_scalar *r, unsigned int overflow) {
    uint64_t mask = -(uint64_t)overflow;
    secp256k1_uint128 t;
    int i;
    VERIFY_CHECK(overflow <= 1);

    /* r + ~n + 1 modulo 2^576, or r + ~0 + 1 if no subtraction.
     * Each limb sum is at most 2*(2^64-1)+1, so the carry is at most 1. */
    secp256k1_u128_from_u64(&t, 1);
    for (i = 0; i < 9; ++i) {
        secp256k1_u128_accum_u64(&t, r->d[i]);
        secp256k1_u128_accum_u64(&t, ~(secp521r1_scalar_order[i] & mask));
        r->d[i] = secp256k1_u128_to_u64(&t);
        secp256k1_u128_rshift(&t, 64);
    }

    SECP521R1_SCALAR_VERIFY(r);
    return overflow;
}

static int secp521r1_scalar_add(secp521r1_scalar *r, const secp521r1_scalar *a, const secp521r1_scalar *b) {
    int i, overflow;
    secp256k1_uint128 t;
    SECP521R1_SCALAR_VERIFY(a);
    SECP521R1_SCALAR_VERIFY(b);

    /* a+b < 2n < 2^522, so the ninth limb cannot overflow. */
    secp256k1_u128_from_u64(&t, 0);
    for (i = 0; i < 9; ++i) {
        secp256k1_u128_accum_u64(&t, a->d[i]);
        secp256k1_u128_accum_u64(&t, b->d[i]);
        r->d[i] = secp256k1_u128_to_u64(&t);
        secp256k1_u128_rshift(&t, 64);
    }
    VERIFY_CHECK(secp256k1_u128_to_u64(&t) == 0);
    overflow = secp521r1_scalar_check_overflow(r);
    secp521r1_scalar_reduce(r, overflow);

    SECP521R1_SCALAR_VERIFY(r);
    return overflow;
}

static void secp521r1_scalar_set_b66(secp521r1_scalar *r, const unsigned char *b66, int *overflow) {
    int i, over;
    uint64_t high;
    secp256k1_uint128 t;
    for (i = 0; i < 8; ++i) {
        r->d[i] = secp256k1_read_be64(&b66[58 - 8*i]);
    }
    r->d[8] = ((uint64_t)b66[0] << 8) | b66[1];
    over = secp521r1_scalar_check_overflow(r);
    high = r->d[8] >> 9;
    r->d[8] &= 0x1FF;

    /* Fold once: low + high*c < 2^521 + 127*2^260 < 2n.
     * Each product is at most 127*(2^64-1); the carry is at most 127. */
    secp256k1_u128_from_u64(&t, 0);
    for (i = 0; i < 9; ++i) {
        secp256k1_u128_accum_u64(&t, r->d[i]);
        if (i < 5) {
            secp256k1_u128_accum_mul(&t, high, secp521r1_scalar_order_c[i]);
        }
        r->d[i] = secp256k1_u128_to_u64(&t);
        secp256k1_u128_rshift(&t, 64);
    }
    VERIFY_CHECK(secp256k1_u128_to_u64(&t) == 0);
    secp521r1_scalar_reduce(r, secp521r1_scalar_check_overflow(r));
    if (overflow) {
        *overflow = over;
    }

    SECP521R1_SCALAR_VERIFY(r);
}

static void secp521r1_scalar_get_b66(unsigned char *bin, const secp521r1_scalar* a) {
    int i;
    SECP521R1_SCALAR_VERIFY(a);

    bin[0] = (a->d[8] >> 8) & 0xFF;
    bin[1] = a->d[8] & 0xFF;
    for (i = 0; i < 8; ++i) {
        secp256k1_write_be64(&bin[58 - 8*i], a->d[i]);
    }
}

SECP256K1_INLINE static int secp521r1_scalar_is_zero(const secp521r1_scalar *a) {
    uint64_t bits = 0;
    int i;
    SECP521R1_SCALAR_VERIFY(a);

    for (i = 0; i < 9; ++i) {
        bits |= a->d[i];
    }
    return bits == 0;
}

static void secp521r1_scalar_negate(secp521r1_scalar *r, const secp521r1_scalar *a) {
    uint64_t nonzero = 0xFFFFFFFFFFFFFFFFULL * (secp521r1_scalar_is_zero(a) == 0);
    secp256k1_uint128 t;
    int i;
    SECP521R1_SCALAR_VERIFY(a);

    secp256k1_u128_from_u64(&t, 1);
    for (i = 0; i < 9; ++i) {
        secp256k1_u128_accum_u64(&t, ~a->d[i]);
        secp256k1_u128_accum_u64(&t, secp521r1_scalar_order[i]);
        r->d[i] = secp256k1_u128_to_u64(&t) & nonzero;
        secp256k1_u128_rshift(&t, 64);
    }

    SECP521R1_SCALAR_VERIFY(r);
}

static void secp521r1_scalar_half(secp521r1_scalar *r, const secp521r1_scalar *a) {
    /* Writing `/` for field division and `//` for integer division, we compute
     *
     *   a/2 = (a - (a&1))/2 + (a&1)/2
     *       = (a >> 1) + (a&1 ?    1/2 : 0)
     *       = (a >> 1) + (a&1 ? n//2+1 : 0),
     *
     * where n is the group order and in the last equality we have used 1/2 = n//2+1 (mod n).
     * For n//2, we have the limbs in secp521r1_scalar_order_half
     *
     * This sum does not overflow. The most extreme case is a = -2, the largest odd scalar. Here:
     * - the left summand is:  a >> 1 = (a - a&1)/2 = (n-2-1)//2           = (n-3)//2
     * - the right summand is: a&1 ? n//2+1 : 0 = n//2+1 = (n-1)//2 + 2//2 = (n+1)//2
     * Together they sum to (n-3)//2 + (n+1)//2 = (2n-2)//2 = n - 1, which is less than n.
     */
    uint64_t mask = -(uint64_t)(a->d[0] & 1U);
    secp256k1_uint128 t;
    int i;
    SECP521R1_SCALAR_VERIFY(a);

    secp256k1_u128_from_u64(&t, 0);
    for (i = 0; i < 9; ++i) {
        uint64_t shifted = a->d[i] >> 1;
        if (i < 8) {
            shifted |= a->d[i + 1] << 63;
        }
        secp256k1_u128_accum_u64(&t, shifted);
        secp256k1_u128_accum_u64(&t, (secp521r1_scalar_order_half[i] + (i == 0)) & mask);
        r->d[i] = secp256k1_u128_to_u64(&t);
        secp256k1_u128_rshift(&t, 64);
    }
    VERIFY_CHECK(secp256k1_u128_to_u64(&t) == 0);

    SECP521R1_SCALAR_VERIFY(r);
}

/* Set r = (l mod 2^521) + floor(l/2^521)*c. r must not alias l.
 * floor(l/2^521) has high_limbs limbs (l has high_limbs+9), r has out_limbs
 * limbs; both lengths are public.
 * With B=2^64, each multiply-add is at most (B-1)^2 + 2*(B-1) = B^2-1, so
 * it fits in 128 bits and its carry is at most B-1. The callers' bounds
 * below ensure that no carry leaves r. */
static void secp521r1_scalar_fold(uint64_t *r, const uint64_t *l, int high_limbs, int out_limbs) {
    int i, j;
    secp256k1_uint128 t;
    for (i = 0; i < out_limbs; ++i) {
        r[i] = i < 8 ? l[i] : 0;
    }
    r[8] = l[8] & 0x1FF;
    for (i = 0; i < high_limbs; ++i) {
        uint64_t high = (l[i + 8] >> 9) | (l[i + 9] << 55);
        uint64_t carry = 0;
        for (j = 0; j < 5; ++j) {
            secp256k1_u128_mul(&t, high, secp521r1_scalar_order_c[j]);
            secp256k1_u128_accum_u64(&t, r[i + j]);
            secp256k1_u128_accum_u64(&t, carry);
            r[i + j] = secp256k1_u128_to_u64(&t);
            carry = secp256k1_u128_hi_u64(&t);
        }
        for (j = i + 5; j < out_limbs; ++j) {
            secp256k1_u128_from_u64(&t, r[j]);
            secp256k1_u128_accum_u64(&t, carry);
            r[j] = secp256k1_u128_to_u64(&t);
            carry = secp256k1_u128_hi_u64(&t);
        }
        VERIFY_CHECK(carry == 0);
    }
}

static void secp521r1_scalar_reduce_512(secp521r1_scalar *r, const uint64_t *l) {
    uint64_t t[14], u[10];
    /* Initially l=a*b < 2^1042. With c < 2^260, three folds suffice:
     * t < 2^521 + 2^521*2^260 < 2^782 (high part < 2^261);
     * u < 2^521 + 2^261*2^260 = 2^522 (high part <= 1);
     * r < 2^521 + c < 2n, because 3c < 2^521.
     * The respective high parts fit in 9, 5, 1 limbs, and the outputs
     * fit in 14, 10, 9 limbs. One final conditional subtraction suffices. */
    secp521r1_scalar_fold(t, l, 9, 14);
    secp521r1_scalar_fold(u, t, 5, 10);
    secp521r1_scalar_fold(r->d, u, 1, 9);
    secp521r1_scalar_reduce(r, secp521r1_scalar_check_overflow(r));
}

static void secp521r1_scalar_mul_512(uint64_t *l, const secp521r1_scalar *a, const secp521r1_scalar *b) {
    int i, j;
    secp256k1_uint128 t;
    for (i = 0; i < 18; ++i) {
        l[i] = 0;
    }
    for (i = 0; i < 9; ++i) {
        uint64_t carry = 0;
        for (j = 0; j < 9; ++j) {
            /* For B=2^64: a[i]*b[j]+l[i+j]+carry <= B^2-1.
             * Thus the 128-bit accumulator fits and carry <= B-1. */
            secp256k1_u128_mul(&t, a->d[i], b->d[j]);
            secp256k1_u128_accum_u64(&t, l[i + j]);
            secp256k1_u128_accum_u64(&t, carry);
            l[i + j] = secp256k1_u128_to_u64(&t);
            carry = secp256k1_u128_hi_u64(&t);
        }
        /* Previous rows only wrote through i+8. */
        l[i + 9] = carry;
    }
}

static void secp521r1_scalar_mul(secp521r1_scalar *r, const secp521r1_scalar *a, const secp521r1_scalar *b) {
    uint64_t l[18];
    SECP521R1_SCALAR_VERIFY(a);
    SECP521R1_SCALAR_VERIFY(b);

    secp521r1_scalar_mul_512(l, a, b);
    secp521r1_scalar_reduce_512(r, l);

    SECP521R1_SCALAR_VERIFY(r);
}

static void secp521r1_scalar_split_261(secp521r1_scalar *r1, secp521r1_scalar *r2, const secp521r1_scalar *k) {
    /* Read all of k before writing, as r1 or r2 may alias k. */
    const uint64_t k0 = k->d[0], k1 = k->d[1], k2 = k->d[2], k3 = k->d[3], k4 = k->d[4];
    const uint64_t k5 = k->d[5], k6 = k->d[6], k7 = k->d[7], k8 = k->d[8];
    SECP521R1_SCALAR_VERIFY(k);

    /* Bits 0..260: four limbs and the low 5 bits of the fifth one. */
    r1->d[0] = k0;
    r1->d[1] = k1;
    r1->d[2] = k2;
    r1->d[3] = k3;
    r1->d[4] = k4 & 0x1F;
    r1->d[5] = 0;
    r1->d[6] = 0;
    r1->d[7] = 0;
    r1->d[8] = 0;
    /* Bits 261..520. */
    r2->d[0] = (k4 >> 5) | (k5 << 59);
    r2->d[1] = (k5 >> 5) | (k6 << 59);
    r2->d[2] = (k6 >> 5) | (k7 << 59);
    r2->d[3] = (k7 >> 5) | (k8 << 59);
    r2->d[4] = k8 >> 5;
    r2->d[5] = 0;
    r2->d[6] = 0;
    r2->d[7] = 0;
    r2->d[8] = 0;

    SECP521R1_SCALAR_VERIFY(r1);
    SECP521R1_SCALAR_VERIFY(r2);
}

SECP256K1_INLINE static int secp521r1_scalar_eq(const secp521r1_scalar *a, const secp521r1_scalar *b) {
    uint64_t bits = 0;
    int i;
    SECP521R1_SCALAR_VERIFY(a);
    SECP521R1_SCALAR_VERIFY(b);

    for (i = 0; i < 9; ++i) {
        bits |= a->d[i] ^ b->d[i];
    }
    return bits == 0;
}

static SECP256K1_INLINE void secp521r1_scalar_cmov(secp521r1_scalar *r, const secp521r1_scalar *a, int flag) {
    uint64_t mask0, mask1;
    volatile int vflag = flag;
    int i;
    VERIFY_CHECK(flag == 0 || flag == 1);
    SECP521R1_SCALAR_VERIFY(a);
    SECP256K1_CHECKMEM_CHECK_VERIFY(r->d, sizeof(r->d));

    mask0 = vflag + ~((uint64_t)0);
    mask1 = ~mask0;
    for (i = 0; i < 9; ++i) {
        r->d[i] = (r->d[i] & mask0) | (a->d[i] & mask1);
    }

    SECP521R1_SCALAR_VERIFY(r);
}

#endif /* SECP521R1_SCALAR_REPR_IMPL_H */
