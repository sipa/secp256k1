/***********************************************************************
 * Copyright (c) 2026 Pieter Wuille                                    *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP521R1_SCALAR_REPR_H
#define SECP521R1_SCALAR_REPR_H

#include <stdint.h>

/** A scalar modulo the group order of the P-521 curve. */
typedef struct secp521r1_scalar {
    uint64_t d[9];
} secp521r1_scalar;

#define SECP521R1_SCALAR_CONST(d16, d15, d14, d13, d12, d11, d10, d9, d8, d7, d6, d5, d4, d3, d2, d1, d0) {{((uint64_t)(d1)) << 32 | (d0), ((uint64_t)(d3)) << 32 | (d2), ((uint64_t)(d5)) << 32 | (d4), ((uint64_t)(d7)) << 32 | (d6), ((uint64_t)(d9)) << 32 | (d8), ((uint64_t)(d11)) << 32 | (d10), ((uint64_t)(d13)) << 32 | (d12), ((uint64_t)(d15)) << 32 | (d14), (d16)}}

#endif /* SECP521R1_SCALAR_REPR_H */
