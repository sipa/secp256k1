/***********************************************************************
 * Copyright (c) 2026 Pieter Wuille                                    *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP521R1_FIELD_REPR_H
#define SECP521R1_FIELD_REPR_H

#include <stdint.h>

/** This field implementation represents the value as 9 uint64_t limbs in base
 *  2^58. */
typedef struct secp521r1_fe {
   /* A field element f represents the sum(i=0..8, f.n[i] << (i*58)) mod p,
    * where p is the field modulus, 2^521 - 1.
    *
    * The individual limbs f.n[i] can exceed 2^58; the field's magnitude roughly
    * corresponds to how much excess is allowed. The value
    * sum(i=0..8, f.n[i] << (i*58)) may exceed p, unless the field element is
    * normalized. */
    uint64_t n[9];
    /*
     * Magnitude m requires:
     *     n[i] <= m * (2^58 + 2^12) for i=0..7
     *     n[8] <= m * (2^57 + 2^12)
     *
     * Normalized requires:
     *     n[i] <= (2^58 - 1) for i=0..7
     *     sum(i=0..8, n[i] << (i*58)) < p
     *     (together these imply n[8] <= 2^57 - 1)
     *
     * The terms 2^12 leave room for the carry that the multiplication and the
     * squaring add to the lowest limb of their result without propagating it
     * (see field_9x58_int128_impl.h). The largest magnitude is 32, for which
     * the limbs are below 2^64.
     */
    SECP521R1_FE_VERIFY_FIELDS
} secp521r1_fe;

/* Unpacks a constant into a overlapping multi-limbed FE element. */
#define SECP521R1_FE_CONST_INNER(d16, d15, d14, d13, d12, d11, d10, d9, d8, d7, d6, d5, d4, d3, d2, d1, d0) { \
    ((uint64_t)(d0)) | ((((uint64_t)(d1)) & 0x3FFFFFFUL) << 32), \
    (((uint64_t)(d1) >> 26) & 0x3FUL) | (((uint64_t)(d2)) << 6) | ((((uint64_t)(d3)) & 0xFFFFFUL) << 38), \
    (((uint64_t)(d3) >> 20) & 0xFFFUL) | (((uint64_t)(d4)) << 12) | ((((uint64_t)(d5)) & 0x3FFFUL) << 44), \
    (((uint64_t)(d5) >> 14) & 0x3FFFFUL) | (((uint64_t)(d6)) << 18) | ((((uint64_t)(d7)) & 0xFFUL) << 50), \
    (((uint64_t)(d7) >> 8) & 0xFFFFFFUL) | (((uint64_t)(d8)) << 24) | ((((uint64_t)(d9)) & 0x3UL) << 56), \
    (((uint64_t)(d9) >> 2) & 0x3FFFFFFFUL) | ((((uint64_t)(d10)) & 0xFFFFFFFUL) << 30), \
    (((uint64_t)(d10) >> 28) & 0xFUL) | (((uint64_t)(d11)) << 4) | ((((uint64_t)(d12)) & 0x3FFFFFUL) << 36), \
    (((uint64_t)(d12) >> 22) & 0x3FFUL) | (((uint64_t)(d13)) << 10) | ((((uint64_t)(d14)) & 0xFFFFUL) << 42), \
    (((uint64_t)(d14) >> 16) & 0xFFFFUL) | (((uint64_t)(d15)) << 16) | ((((uint64_t)(d16)) & 0x1FFUL) << 48) \
}

typedef struct secp521r1_fe_storage {
    uint64_t n[9];
} secp521r1_fe_storage;

#define SECP521R1_FE_STORAGE_CONST(d16, d15, d14, d13, d12, d11, d10, d9, d8, d7, d6, d5, d4, d3, d2, d1, d0) {{ \
    (d0) | (((uint64_t)(d1)) << 32), \
    (d2) | (((uint64_t)(d3)) << 32), \
    (d4) | (((uint64_t)(d5)) << 32), \
    (d6) | (((uint64_t)(d7)) << 32), \
    (d8) | (((uint64_t)(d9)) << 32), \
    (d10) | (((uint64_t)(d11)) << 32), \
    (d12) | (((uint64_t)(d13)) << 32), \
    (d14) | (((uint64_t)(d15)) << 32), \
    (d16) \
}}

#define SECP521R1_FE_STORAGE_CONST_GET(d) \
    (uint32_t)(d.n[8]), \
    (uint32_t)(d.n[7] >> 32), (uint32_t)d.n[7], \
    (uint32_t)(d.n[6] >> 32), (uint32_t)d.n[6], \
    (uint32_t)(d.n[5] >> 32), (uint32_t)d.n[5], \
    (uint32_t)(d.n[4] >> 32), (uint32_t)d.n[4], \
    (uint32_t)(d.n[3] >> 32), (uint32_t)d.n[3], \
    (uint32_t)(d.n[2] >> 32), (uint32_t)d.n[2], \
    (uint32_t)(d.n[1] >> 32), (uint32_t)d.n[1], \
    (uint32_t)(d.n[0] >> 32), (uint32_t)d.n[0]

#endif /* SECP521R1_FIELD_REPR_H */
