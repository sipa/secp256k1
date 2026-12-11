/******************************************************************************
 * Copyright (c) 2026 Pieter Wuille, Andrew Poelstra, Jonas Nick              *
 * Distributed under the MIT software license, see the accompanying           *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.       *
 ******************************************************************************/

#ifndef SECP521R1_ECMULT_IMPL_H
#define SECP521R1_ECMULT_IMPL_H

#include <string.h>
#include <stdint.h>

#include "../util.h"
#include "group.h"
#include "scalar.h"
#include "ecmult.h"
#include "precomputed_ecmult.h"

#if defined(EXHAUSTIVE_TEST_ORDER)
/* Keep the tables small for exhaustive-test groups. */
#  if EXHAUSTIVE_TEST_ORDER > 128
#    define SECP521R1_WINDOW_A 5
#  elif EXHAUSTIVE_TEST_ORDER > 8
#    define SECP521R1_WINDOW_A 4
#  else
#    define SECP521R1_WINDOW_A 2
#  endif
#else
/* Window size for full-size scalars. */
#  define SECP521R1_WINDOW_A 5
#endif

/* Compute [a, 3*a, ..., (2*n-1)*a] on the original curve. */
static void secp521r1_ecmult_odd_multiples_table_gej(size_t n, secp521r1_gej *prej, const secp521r1_gej *a) {
    secp521r1_gej d;
    size_t i;

    VERIFY_CHECK(n > 0);
    secp521r1_gej_double_var(&d, a, NULL);
    secp521r1_gej_copy(&prej[0], a);
    for (i = 1; i < n; ++i) {
        secp521r1_gej_add_var(&prej[i], &prej[i - 1], &d, NULL);
    }
}

SECP256K1_INLINE static void secp521r1_ecmult_table_verify(int n, int w) {
    (void)n;
    (void)w;
    VERIFY_CHECK(((n) & 1) == 1);
    VERIFY_CHECK((n) >= -((1 << ((w)-1)) - 1));
    VERIFY_CHECK((n) <=  ((1 << ((w)-1)) - 1));
}

SECP256K1_INLINE static void secp521r1_ecmult_table_get_ge(secp521r1_ge *r, const secp521r1_ge *pre, int n, int w) {
    secp521r1_ecmult_table_verify(n,w);
    if (n > 0) {
        secp521r1_ge_copy(r, &pre[(n-1)/2]);
    } else {
        secp521r1_ge_copy(r, &pre[(-n-1)/2]);
        secp521r1_fe_negate(&(r->y), &(r->y), 1);
    }
}

SECP256K1_INLINE static void secp521r1_ecmult_table_get_ge_storage(secp521r1_ge *r, const secp521r1_ge_storage *pre, int n, int w) {
    secp521r1_ecmult_table_verify(n,w);
    if (n > 0) {
        secp521r1_ge_from_storage(r, &pre[(n-1)/2]);
    } else {
        secp521r1_ge_from_storage(r, &pre[(-n-1)/2]);
        secp521r1_fe_negate(&(r->y), &(r->y), 1);
    }
}

/** Convert a number to WNAF notation. The number becomes represented by sum(2^i * wnaf[i], i=0..bits),
 *  with the following guarantees:
 *  - each wnaf[i] is either 0, or an odd integer between -(1<<(w-1) - 1) and (1<<(w-1) - 1)
 *  - two non-zero entries in wnaf are separated by at least w-1 zeroes.
 *  - the number of set values in wnaf is returned. This number is at most SECP521R1_ECMULT_SCALAR_BITS, and at most one more
 *    than the number of bits in the (absolute value) of the input.
 */
static int secp521r1_ecmult_wnaf(int *wnaf, int len, const secp521r1_scalar *a, int w) {
    secp521r1_scalar s;
    int last_set_bit = -1;
    int bit = 0;
    int sign = 1;
    int carry = 0;

    VERIFY_CHECK(wnaf != NULL);
    VERIFY_CHECK(0 <= len && len <= SECP521R1_ECMULT_SCALAR_BITS);
    VERIFY_CHECK(a != NULL);
    VERIFY_CHECK(2 <= w && w <= 31);

    for (bit = 0; bit < len; bit++) {
        wnaf[bit] = 0;
    }

    secp521r1_scalar_copy(&s, a);
    if (secp521r1_scalar_get_bits_limb32(&s, SECP521R1_ECMULT_SCALAR_BITS - 1, 1)) {
        secp521r1_scalar_negate(&s, &s);
        sign = -1;
    }

    bit = 0;
    while (bit < len) {
        int now;
        int word;
        if (secp521r1_scalar_get_bits_limb32(&s, bit, 1) == (unsigned int)carry) {
            bit++;
            continue;
        }

        now = w;
        if (now > len - bit) {
            now = len - bit;
        }

        word = secp521r1_scalar_get_bits_var(&s, bit, now) + carry;

        carry = (word >> (w-1)) & 1;
        word -= carry << w;

        wnaf[bit] = sign * word;
        last_set_bit = bit;

        bit += now;
    }
#ifdef VERIFY
    {
        int verify_bit = bit;

        VERIFY_CHECK(carry == 0);

        while (verify_bit < SECP521R1_ECMULT_SCALAR_BITS) {
            VERIFY_CHECK(secp521r1_scalar_get_bits_limb32(&s, verify_bit, 1) == 0);
            verify_bit++;
        }
    }
#endif
    return last_set_bit + 1;
}

/* Same as secp521r1_ecmult_wnaf, but stores to int8_t array. Requires w <= 8. */
static int secp521r1_ecmult_wnaf_small(int8_t *wnaf, int len, const secp521r1_scalar *a, int w) {
    int wnaf_tmp[SECP521R1_ECMULT_SCALAR_BITS];
    int ret, i;

    VERIFY_CHECK(2 <= w && w <= 8);
    ret = secp521r1_ecmult_wnaf(wnaf_tmp, len, a, w);

    for (i = 0; i < len; i++) {
        wnaf[i] = (int8_t)wnaf_tmp[i];
    }

    return ret;
}

struct secp521r1_strauss_point_state {
    int8_t wnaf_na[SECP521R1_ECMULT_SCALAR_BITS];
    int bits_na;
};

struct secp521r1_strauss_state {
    secp521r1_gej* prej;
    secp521r1_ge* pre_a;
    struct secp521r1_strauss_point_state* ps;
};

static void secp521r1_ecmult_strauss_wnaf(const struct secp521r1_strauss_state *state, secp521r1_gej *r, size_t num, const secp521r1_gej *a, const secp521r1_scalar *na, const secp521r1_scalar *ng) {
    secp521r1_ge tmpa;
    /* Split G factors. */
    int wnaf_ng_1[262];
    int bits_ng_1 = 0;
    int wnaf_ng_261[262];
    int bits_ng_261 = 0;
    int i;
    int bits = 0;
    size_t np;
    size_t no = 0;

    for (np = 0; np < num; ++np) {
        if (secp521r1_scalar_is_zero(&na[np]) || secp521r1_gej_is_infinity(&a[np])) {
            continue;
        }
        state->ps[no].bits_na = secp521r1_ecmult_wnaf_small(state->ps[no].wnaf_na, SECP521R1_ECMULT_SCALAR_BITS, &na[np], SECP521R1_WINDOW_A);
        VERIFY_CHECK(state->ps[no].bits_na <= SECP521R1_ECMULT_SCALAR_BITS);
        if (state->ps[no].bits_na > bits) {
            bits = state->ps[no].bits_na;
        }

        secp521r1_ecmult_odd_multiples_table_gej(ECMULT_TABLE_SIZE(SECP521R1_WINDOW_A), state->prej + no * ECMULT_TABLE_SIZE(SECP521R1_WINDOW_A), &a[np]);
        ++no;
    }

    /* Convert all tables to affine with one inversion. */
    secp521r1_ge_set_all_gej_var(state->pre_a, state->prej, ECMULT_TABLE_SIZE(SECP521R1_WINDOW_A) * no);

    if (ng) {
        secp521r1_scalar ng_1, ng_261;

        /* Split ng into ng_1 and ng_261 (where ng = ng_1 + ng_261*2^261, and ng_1 and ng_261 are
         * at most 261 bits). Their doublings are shared, so that ng only needs half as many. */
        secp521r1_scalar_split_261(&ng_1, &ng_261, ng);

        /* Build wnaf representation for ng_1 and ng_261. */
        bits_ng_1   = secp521r1_ecmult_wnaf(wnaf_ng_1,   262, &ng_1,   SECP521R1_WINDOW_G);
        bits_ng_261 = secp521r1_ecmult_wnaf(wnaf_ng_261, 262, &ng_261, SECP521R1_WINDOW_G);
        if (bits_ng_1 > bits) {
            bits = bits_ng_1;
        }
        if (bits_ng_261 > bits) {
            bits = bits_ng_261;
        }
    }

    secp521r1_gej_set_infinity(r);

    for (i = bits - 1; i >= 0; i--) {
        int n;
        secp521r1_gej_double_var(r, r, NULL);
        for (np = 0; np < no; ++np) {
            if (i < state->ps[np].bits_na && (n = state->ps[np].wnaf_na[i])) {
                secp521r1_ecmult_table_get_ge(&tmpa, state->pre_a + np * ECMULT_TABLE_SIZE(SECP521R1_WINDOW_A), n, SECP521R1_WINDOW_A);
                secp521r1_gej_add_ge_var(r, r, &tmpa, NULL);
            }
        }
        if (i < bits_ng_1 && (n = wnaf_ng_1[i])) {
            secp521r1_ecmult_table_get_ge_storage(&tmpa, secp521r1_pre_g, n, SECP521R1_WINDOW_G);
            secp521r1_gej_add_ge_var(r, r, &tmpa, NULL);
        }
        if (i < bits_ng_261 && (n = wnaf_ng_261[i])) {
            secp521r1_ecmult_table_get_ge_storage(&tmpa, secp521r1_pre_g_261, n, SECP521R1_WINDOW_G);
            secp521r1_gej_add_ge_var(r, r, &tmpa, NULL);
        }
    }
}

static void secp521r1_ecmult(secp521r1_gej *r, const secp521r1_gej *a, const secp521r1_scalar *na, const secp521r1_scalar *ng) {
    secp521r1_gej prej[ECMULT_TABLE_SIZE(SECP521R1_WINDOW_A)];
    secp521r1_ge pre_a[ECMULT_TABLE_SIZE(SECP521R1_WINDOW_A)];
    struct secp521r1_strauss_point_state ps[1];
    struct secp521r1_strauss_state state;

    state.prej = prej;
    state.pre_a = pre_a;
    state.ps = ps;
    secp521r1_ecmult_strauss_wnaf(&state, r, 1, a, na, ng);
}

#endif /* SECP521R1_ECMULT_IMPL_H */
