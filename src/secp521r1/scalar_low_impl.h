/***********************************************************************
 * Copyright (c) 2026 Andrew Poelstra                                  *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP521R1_SCALAR_REPR_IMPL_H
#define SECP521R1_SCALAR_REPR_IMPL_H

#include "../checkmem.h"
#include "scalar.h"
#include "../util.h"

#include <string.h>

SECP256K1_INLINE static void secp521r1_scalar_copy(secp521r1_scalar *r, const secp521r1_scalar *a) {
    *r = *a;
}

SECP256K1_INLINE static void secp521r1_scalar_set_int(secp521r1_scalar *r, unsigned int v) {
    *r = v % EXHAUSTIVE_TEST_ORDER;

    SECP521R1_SCALAR_VERIFY(r);
}

SECP256K1_INLINE static uint32_t secp521r1_scalar_get_bits_limb32(const secp521r1_scalar *a, unsigned int offset, unsigned int count) {
    SECP521R1_SCALAR_VERIFY(a);
    VERIFY_CHECK(count > 0 && count <= 32);
    VERIFY_CHECK(offset <= 576 - count);
    VERIFY_CHECK((offset + count - 1) >> 5 == offset >> 5);

    if (offset < 32) {
        return (*a >> offset) & (0xFFFFFFFF >> (32 - count));
    } else {
        return 0;
    }
}

SECP256K1_INLINE static uint32_t secp521r1_scalar_get_bits_var(const secp521r1_scalar *a, unsigned int offset, unsigned int count) {
    SECP521R1_SCALAR_VERIFY(a);
    VERIFY_CHECK(count > 0 && count <= 32);
    VERIFY_CHECK(offset <= 576 - count);

    if (offset < 32) {
        return (*a >> offset) & (0xFFFFFFFF >> (32 - count));
    } else {
        return 0;
    }
}

SECP256K1_INLINE static int secp521r1_scalar_check_overflow(const secp521r1_scalar *a) { return *a >= EXHAUSTIVE_TEST_ORDER; }

static int secp521r1_scalar_add(secp521r1_scalar *r, const secp521r1_scalar *a, const secp521r1_scalar *b) {
    SECP521R1_SCALAR_VERIFY(a);
    SECP521R1_SCALAR_VERIFY(b);

    *r = (*a + *b) % EXHAUSTIVE_TEST_ORDER;

    SECP521R1_SCALAR_VERIFY(r);
    return *r < *b;
}

static void secp521r1_scalar_set_b66(secp521r1_scalar *r, const unsigned char *b66, int *overflow) {
    int i;
    int over = 0;
    *r = 0;
    for (i = 0; i < 66; i++) {
        *r = (*r * 0x100) + b66[i];
        if (*r >= EXHAUSTIVE_TEST_ORDER) {
            over = 1;
            *r %= EXHAUSTIVE_TEST_ORDER;
        }
    }
    if (overflow) *overflow = over;

    SECP521R1_SCALAR_VERIFY(r);
}

static void secp521r1_scalar_get_b66(unsigned char *bin, const secp521r1_scalar* a) {
    SECP521R1_SCALAR_VERIFY(a);

    memset(bin, 0, 66);
    bin[62] = *a >> 24; bin[63] = *a >> 16; bin[64] = *a >> 8; bin[65] = *a;
}

SECP256K1_INLINE static int secp521r1_scalar_is_zero(const secp521r1_scalar *a) {
    SECP521R1_SCALAR_VERIFY(a);

    return *a == 0;
}

static void secp521r1_scalar_negate(secp521r1_scalar *r, const secp521r1_scalar *a) {
    SECP521R1_SCALAR_VERIFY(a);

    if (*a == 0) {
        *r = 0;
    } else {
        *r = EXHAUSTIVE_TEST_ORDER - *a;
    }

    SECP521R1_SCALAR_VERIFY(r);
}

static void secp521r1_scalar_mul(secp521r1_scalar *r, const secp521r1_scalar *a, const secp521r1_scalar *b) {
    SECP521R1_SCALAR_VERIFY(a);
    SECP521R1_SCALAR_VERIFY(b);

    *r = (*a * *b) % EXHAUSTIVE_TEST_ORDER;

    SECP521R1_SCALAR_VERIFY(r);
}

static void secp521r1_scalar_split_261(secp521r1_scalar *r1, secp521r1_scalar *r2, const secp521r1_scalar *a) {
    SECP521R1_SCALAR_VERIFY(a);

    *r1 = *a;
    *r2 = 0;

    SECP521R1_SCALAR_VERIFY(r1);
    SECP521R1_SCALAR_VERIFY(r2);
}

SECP256K1_INLINE static int secp521r1_scalar_eq(const secp521r1_scalar *a, const secp521r1_scalar *b) {
    SECP521R1_SCALAR_VERIFY(a);
    SECP521R1_SCALAR_VERIFY(b);

    return *a == *b;
}

static SECP256K1_INLINE void secp521r1_scalar_cmov(secp521r1_scalar *r, const secp521r1_scalar *a, int flag) {
    uint32_t mask0, mask1;
    volatile int vflag = flag;
    VERIFY_CHECK(flag == 0 || flag == 1);
    SECP521R1_SCALAR_VERIFY(a);
    SECP256K1_CHECKMEM_CHECK_VERIFY(r, sizeof(*r));

    mask0 = vflag + ~((uint32_t)0);
    mask1 = ~mask0;
    *r = (*r & mask0) | (*a & mask1);

    SECP521R1_SCALAR_VERIFY(r);
}

static void secp521r1_scalar_half(secp521r1_scalar *r, const secp521r1_scalar *a) {
    SECP521R1_SCALAR_VERIFY(a);

    *r = (*a + ((-(uint32_t)(*a & 1)) & EXHAUSTIVE_TEST_ORDER)) >> 1;

    SECP521R1_SCALAR_VERIFY(r);
}

#endif /* SECP521R1_SCALAR_REPR_IMPL_H */
