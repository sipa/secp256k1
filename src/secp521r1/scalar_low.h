/***********************************************************************
 * Copyright (c) 2026 Andrew Poelstra, Pieter Wuille                   *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP521R1_SCALAR_REPR_H
#define SECP521R1_SCALAR_REPR_H

#include <stdint.h>

/** A scalar modulo the group order of the exhaustive test curve. */
typedef uint32_t secp521r1_scalar;

/* A compile-time constant equal to 2^32 (modulo order). */
#define SECP521R1_SCALAR_2P32 ((0xffffffffUL % EXHAUSTIVE_TEST_ORDER) + 1U)

/* Compute a*2^32 + b (modulo order). */
#define SECP521R1_SCALAR_HORNER(a, b) (((uint64_t)(a) * SECP521R1_SCALAR_2P32 + (b)) % EXHAUSTIVE_TEST_ORDER)

/* Evaluates to the provided 521-bit constant reduced modulo order. */
#define SECP521R1_SCALAR_CONST(d16, d15, d14, d13, d12, d11, d10, d9, d8, d7, d6, d5, d4, d3, d2, d1, d0) SECP521R1_SCALAR_HORNER(SECP521R1_SCALAR_HORNER(SECP521R1_SCALAR_HORNER(SECP521R1_SCALAR_HORNER(SECP521R1_SCALAR_HORNER(SECP521R1_SCALAR_HORNER(SECP521R1_SCALAR_HORNER(SECP521R1_SCALAR_HORNER(SECP521R1_SCALAR_HORNER(SECP521R1_SCALAR_HORNER(SECP521R1_SCALAR_HORNER(SECP521R1_SCALAR_HORNER(SECP521R1_SCALAR_HORNER(SECP521R1_SCALAR_HORNER(SECP521R1_SCALAR_HORNER(SECP521R1_SCALAR_HORNER((d16), (d15)), (d14)), (d13)), (d12)), (d11)), (d10)), (d9)), (d8)), (d7)), (d6)), (d5)), (d4)), (d3)), (d2)), (d1)), (d0))

#endif /* SECP521R1_SCALAR_REPR_H */
