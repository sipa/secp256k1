/***********************************************************************
 * Copyright (c) 2026 Pieter Wuille                                    *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP521R1_SCALAR_IMPL_H
#define SECP521R1_SCALAR_IMPL_H

#include "scalar.h"
#include "../util.h"

#if defined(EXHAUSTIVE_TEST_ORDER)
#include "scalar_low_impl.h"
#else
#include "scalar_9x64_impl.h"
#endif

static const secp521r1_scalar secp521r1_scalar_one = SECP521R1_SCALAR_CONST(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1);
static const secp521r1_scalar secp521r1_scalar_zero = SECP521R1_SCALAR_CONST(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0);

SECP256K1_INLINE static void secp521r1_scalar_clear(secp521r1_scalar *r) {
    secp256k1_memclear_explicit(r, sizeof(secp521r1_scalar));
}

static int secp521r1_scalar_set_b66_seckey(secp521r1_scalar *r, const unsigned char *bin) {
    int overflow;
    secp521r1_scalar_set_b66(r, bin, &overflow);

    SECP521R1_SCALAR_VERIFY(r);
    return (!overflow) & (!secp521r1_scalar_is_zero(r));
}

static void secp521r1_scalar_verify(const secp521r1_scalar *r) {
    VERIFY_CHECK(secp521r1_scalar_check_overflow(r) == 0);

    (void)r;
}

#endif /* SECP521R1_SCALAR_IMPL_H */
