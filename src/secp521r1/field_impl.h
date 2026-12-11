/***********************************************************************
 * Copyright (c) 2026 Pieter Wuille                                    *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP521R1_FIELD_IMPL_H
#define SECP521R1_FIELD_IMPL_H

#include "field.h"
#include "../util.h"

#include "field_9x58_impl.h"

SECP256K1_INLINE static void secp521r1_fe_clear(secp521r1_fe *a) {
    secp256k1_memclear_explicit(a, sizeof(secp521r1_fe));
}

SECP256K1_INLINE static int secp521r1_fe_equal(const secp521r1_fe *a, const secp521r1_fe *b) {
    secp521r1_fe na;
    SECP521R1_FE_VERIFY(a);
    SECP521R1_FE_VERIFY(b);
    SECP521R1_FE_VERIFY_MAGNITUDE(a, 1);
    SECP521R1_FE_VERIFY_MAGNITUDE(b, 30);

    secp521r1_fe_negate(&na, a, 1);
    secp521r1_fe_add(&na, b);
    return secp521r1_fe_normalizes_to_zero(&na);
}

static int secp521r1_fe_sqrt(secp521r1_fe * SECP256K1_RESTRICT r, const secp521r1_fe * SECP256K1_RESTRICT a) {
    /** Given that p is congruent to 3 mod 4, we can compute the square root of
     *  a mod p as the (p+1)/4'th power of a.
     *
     *  As (p+1)/4 is an even number, it will have the same result for a and for
     *  (-a). Only one of these two numbers actually has a square root however,
     *  so we test at the end by squaring and comparing to the input.
     *  Also because (p+1)/4 is an even number, the computed square root is
     *  itself always a square (a ** ((p+1)/4) is the square of a ** ((p+1)/8)).
     */
    secp521r1_fe t1;
    int ret;

    VERIFY_CHECK(r != a);
    SECP521R1_FE_VERIFY(a);
    SECP521R1_FE_VERIFY_MAGNITUDE(a, 8);

    /* (p + 1)/4 = 2^519. */
    secp521r1_fe_sqrn(r, a, 519);

    /* Check that a square root was actually calculated */

    secp521r1_fe_sqr(&t1, r);
    ret = secp521r1_fe_equal(&t1, a);

#ifdef VERIFY
    if (!ret) {
        secp521r1_fe_negate(&t1, &t1, 1);
        secp521r1_fe_normalize_var(&t1);
        VERIFY_CHECK(secp521r1_fe_equal(&t1, a));
    }
#endif
    return ret;
}

#ifndef VERIFY
static void secp521r1_fe_verify(const secp521r1_fe *a) { (void)a; }
static void secp521r1_fe_verify_magnitude(const secp521r1_fe *a, int m) { (void)a; (void)m; }
#else
static void secp521r1_fe_impl_verify(const secp521r1_fe *a);
static void secp521r1_fe_verify(const secp521r1_fe *a) {
    /* Magnitude between 0 and 32. */
    SECP521R1_FE_VERIFY_MAGNITUDE(a, 32);
    /* Normalized is 0 or 1. */
    VERIFY_CHECK((a->normalized == 0) || (a->normalized == 1));
    /* If normalized, magnitude must be 0 or 1. */
    if (a->normalized) SECP521R1_FE_VERIFY_MAGNITUDE(a, 1);
    /* Invoke implementation-specific checks. */
    secp521r1_fe_impl_verify(a);
}

static void secp521r1_fe_verify_magnitude(const secp521r1_fe *a, int m) {
    VERIFY_CHECK(m >= 0);
    VERIFY_CHECK(m <= 32);
    VERIFY_CHECK(a->magnitude <= m);
}

static void secp521r1_fe_impl_normalize(secp521r1_fe *r);
SECP256K1_INLINE static void secp521r1_fe_normalize(secp521r1_fe *r) {
    SECP521R1_FE_VERIFY(r);

    secp521r1_fe_impl_normalize(r);
    r->magnitude = 1;
    r->normalized = 1;

    SECP521R1_FE_VERIFY(r);
}

static void secp521r1_fe_impl_normalize_weak(secp521r1_fe *r);
SECP256K1_INLINE static void secp521r1_fe_normalize_weak(secp521r1_fe *r) {
    SECP521R1_FE_VERIFY(r);

    secp521r1_fe_impl_normalize_weak(r);
    r->magnitude = 1;

    SECP521R1_FE_VERIFY(r);
}

static void secp521r1_fe_impl_normalize_var(secp521r1_fe *r);
SECP256K1_INLINE static void secp521r1_fe_normalize_var(secp521r1_fe *r) {
    SECP521R1_FE_VERIFY(r);

    secp521r1_fe_impl_normalize_var(r);
    r->magnitude = 1;
    r->normalized = 1;

    SECP521R1_FE_VERIFY(r);
}

static int secp521r1_fe_impl_normalizes_to_zero(const secp521r1_fe *r);
SECP256K1_INLINE static int secp521r1_fe_normalizes_to_zero(const secp521r1_fe *r) {
    SECP521R1_FE_VERIFY(r);

    return secp521r1_fe_impl_normalizes_to_zero(r);
}

static int secp521r1_fe_impl_normalizes_to_zero_var(const secp521r1_fe *r);
SECP256K1_INLINE static int secp521r1_fe_normalizes_to_zero_var(const secp521r1_fe *r) {
    SECP521R1_FE_VERIFY(r);

    return secp521r1_fe_impl_normalizes_to_zero_var(r);
}

static void secp521r1_fe_impl_set_int_unchecked(secp521r1_fe *r, int a);
SECP256K1_INLINE static void secp521r1_fe_set_int_unchecked(secp521r1_fe *r, int a) {
    VERIFY_CHECK(0 <= a && a <= 0x7FFF);

    secp521r1_fe_impl_set_int_unchecked(r, a);
    r->magnitude = (a != 0);
    r->normalized = 1;

    SECP521R1_FE_VERIFY(r);
}

static int secp521r1_fe_impl_is_zero(const secp521r1_fe *a);
SECP256K1_INLINE static int secp521r1_fe_is_zero(const secp521r1_fe *a) {
    SECP521R1_FE_VERIFY(a);
    VERIFY_CHECK(a->normalized);

    return secp521r1_fe_impl_is_zero(a);
}

static int secp521r1_fe_impl_is_odd(const secp521r1_fe *a);
SECP256K1_INLINE static int secp521r1_fe_is_odd(const secp521r1_fe *a) {
    SECP521R1_FE_VERIFY(a);
    VERIFY_CHECK(a->normalized);

    return secp521r1_fe_impl_is_odd(a);
}

static int secp521r1_fe_impl_cmp_var(const secp521r1_fe *a, const secp521r1_fe *b);
SECP256K1_INLINE static int secp521r1_fe_cmp_var(const secp521r1_fe *a, const secp521r1_fe *b) {
    SECP521R1_FE_VERIFY(a);
    SECP521R1_FE_VERIFY(b);
    VERIFY_CHECK(a->normalized);
    VERIFY_CHECK(b->normalized);

    return secp521r1_fe_impl_cmp_var(a, b);
}

static void secp521r1_fe_impl_set_b66_mod(secp521r1_fe *r, const unsigned char *a);
SECP256K1_INLINE static void secp521r1_fe_set_b66_mod(secp521r1_fe *r, const unsigned char *a) {
    secp521r1_fe_impl_set_b66_mod(r, a);
    r->magnitude = 1;
    r->normalized = 0;

    SECP521R1_FE_VERIFY(r);
}

static int secp521r1_fe_impl_set_b66_limit(secp521r1_fe *r, const unsigned char *a);
SECP256K1_INLINE static int secp521r1_fe_set_b66_limit(secp521r1_fe *r, const unsigned char *a) {
    if (secp521r1_fe_impl_set_b66_limit(r, a)) {
        r->magnitude = 1;
        r->normalized = 1;
        SECP521R1_FE_VERIFY(r);
        return 1;
    } else {
        /* Mark the output field element as invalid. */
        r->magnitude = -1;
        return 0;
    }
}

static void secp521r1_fe_impl_get_b66(unsigned char *r, const secp521r1_fe *a);
SECP256K1_INLINE static void secp521r1_fe_get_b66(unsigned char *r, const secp521r1_fe *a) {
    SECP521R1_FE_VERIFY(a);
    VERIFY_CHECK(a->normalized);

    secp521r1_fe_impl_get_b66(r, a);
}

static void secp521r1_fe_impl_negate_unchecked(secp521r1_fe *r, const secp521r1_fe *a, int m);
SECP256K1_INLINE static void secp521r1_fe_negate_unchecked(secp521r1_fe *r, const secp521r1_fe *a, int m) {
    SECP521R1_FE_VERIFY(a);
    VERIFY_CHECK(m >= 0 && m <= 31);
    SECP521R1_FE_VERIFY_MAGNITUDE(a, m);

    secp521r1_fe_impl_negate_unchecked(r, a, m);
    r->magnitude = m + 1;
    r->normalized = 0;

    SECP521R1_FE_VERIFY(r);
}

static void secp521r1_fe_impl_mul_int_unchecked(secp521r1_fe *r, int a);
SECP256K1_INLINE static void secp521r1_fe_mul_int_unchecked(secp521r1_fe *r, int a) {
    SECP521R1_FE_VERIFY(r);

    VERIFY_CHECK(a >= 0 && a <= 32);
    VERIFY_CHECK(a*r->magnitude <= 32);
    secp521r1_fe_impl_mul_int_unchecked(r, a);
    r->magnitude *= a;
    r->normalized = 0;

    SECP521R1_FE_VERIFY(r);
}

static void secp521r1_fe_impl_add(secp521r1_fe *r, const secp521r1_fe *a);
SECP256K1_INLINE static void secp521r1_fe_add(secp521r1_fe *r, const secp521r1_fe *a) {
    SECP521R1_FE_VERIFY(r);
    SECP521R1_FE_VERIFY(a);
    VERIFY_CHECK(r->magnitude + a->magnitude <= 32);

    secp521r1_fe_impl_add(r, a);
    r->magnitude += a->magnitude;
    r->normalized = 0;

    SECP521R1_FE_VERIFY(r);
}

static void secp521r1_fe_impl_mul(secp521r1_fe *r, const secp521r1_fe *a, const secp521r1_fe * SECP256K1_RESTRICT b);
SECP256K1_INLINE static void secp521r1_fe_mul(secp521r1_fe *r, const secp521r1_fe *a, const secp521r1_fe * SECP256K1_RESTRICT b) {
    SECP521R1_FE_VERIFY(a);
    SECP521R1_FE_VERIFY(b);
    SECP521R1_FE_VERIFY_MAGNITUDE(a, 8);
    SECP521R1_FE_VERIFY_MAGNITUDE(b, 8);
    VERIFY_CHECK(r != b);
    VERIFY_CHECK(a != b);

    secp521r1_fe_impl_mul(r, a, b);
    r->magnitude = 1;
    r->normalized = 0;

    SECP521R1_FE_VERIFY(r);
}

static void secp521r1_fe_impl_sqr(secp521r1_fe *r, const secp521r1_fe *a);
SECP256K1_INLINE static void secp521r1_fe_sqr(secp521r1_fe *r, const secp521r1_fe *a) {
    SECP521R1_FE_VERIFY(a);
    SECP521R1_FE_VERIFY_MAGNITUDE(a, 8);

    secp521r1_fe_impl_sqr(r, a);
    r->magnitude = 1;
    r->normalized = 0;

    SECP521R1_FE_VERIFY(r);
}

static void secp521r1_fe_impl_sqrn(secp521r1_fe *r, const secp521r1_fe *a, int n);
SECP256K1_INLINE static void secp521r1_fe_sqrn(secp521r1_fe *r, const secp521r1_fe *a, int n) {
    SECP521R1_FE_VERIFY(a);
    SECP521R1_FE_VERIFY_MAGNITUDE(a, 8);
    VERIFY_CHECK(n > 0);

    secp521r1_fe_impl_sqrn(r, a, n);
    r->magnitude = 1;
    r->normalized = 0;

    SECP521R1_FE_VERIFY(r);
}

static void secp521r1_fe_impl_cmov(secp521r1_fe *r, const secp521r1_fe *a, int flag);
SECP256K1_INLINE static void secp521r1_fe_cmov(secp521r1_fe *r, const secp521r1_fe *a, int flag) {
    VERIFY_CHECK(flag == 0 || flag == 1);
    SECP521R1_FE_VERIFY(a);
    SECP521R1_FE_VERIFY(r);

    secp521r1_fe_impl_cmov(r, a, flag);
    if (a->magnitude > r->magnitude) r->magnitude = a->magnitude;
    if (!a->normalized) r->normalized = 0;

    SECP521R1_FE_VERIFY(r);
}

static void secp521r1_fe_impl_to_storage(secp521r1_fe_storage *r, const secp521r1_fe *a);
SECP256K1_INLINE static void secp521r1_fe_to_storage(secp521r1_fe_storage *r, const secp521r1_fe *a) {
    SECP521R1_FE_VERIFY(a);
    VERIFY_CHECK(a->normalized);

    secp521r1_fe_impl_to_storage(r, a);
}

static void secp521r1_fe_impl_from_storage(secp521r1_fe *r, const secp521r1_fe_storage *a);
SECP256K1_INLINE static void secp521r1_fe_from_storage(secp521r1_fe *r, const secp521r1_fe_storage *a) {
    secp521r1_fe_impl_from_storage(r, a);
    r->magnitude = 1;
    r->normalized = 1;

    SECP521R1_FE_VERIFY(r);
}

static void secp521r1_fe_impl_inv(secp521r1_fe *r, const secp521r1_fe *x);
SECP256K1_INLINE static void secp521r1_fe_inv(secp521r1_fe *r, const secp521r1_fe *x) {
    int input_is_zero = secp521r1_fe_normalizes_to_zero(x);
    SECP521R1_FE_VERIFY(x);

    secp521r1_fe_impl_inv(r, x);
    r->magnitude = x->magnitude > 0;
    r->normalized = 1;

    VERIFY_CHECK(secp521r1_fe_normalizes_to_zero(r) == input_is_zero);
    SECP521R1_FE_VERIFY(r);
}

static void secp521r1_fe_impl_inv_var(secp521r1_fe *r, const secp521r1_fe *x);
SECP256K1_INLINE static void secp521r1_fe_inv_var(secp521r1_fe *r, const secp521r1_fe *x) {
    int input_is_zero = secp521r1_fe_normalizes_to_zero(x);
    SECP521R1_FE_VERIFY(x);

    secp521r1_fe_impl_inv_var(r, x);
    r->magnitude = x->magnitude > 0;
    r->normalized = 1;

    VERIFY_CHECK(secp521r1_fe_normalizes_to_zero(r) == input_is_zero);
    SECP521R1_FE_VERIFY(r);
}

static void secp521r1_fe_impl_get_bounds(secp521r1_fe* r, int m);
SECP256K1_INLINE static void secp521r1_fe_get_bounds(secp521r1_fe* r, int m) {
    VERIFY_CHECK(m >= 0);
    VERIFY_CHECK(m <= 32);

    secp521r1_fe_impl_get_bounds(r, m);
    r->magnitude = m;
    r->normalized = (m == 0);

    SECP521R1_FE_VERIFY(r);
}

static void secp521r1_fe_impl_half(secp521r1_fe *r);
SECP256K1_INLINE static void secp521r1_fe_half(secp521r1_fe *r) {
    SECP521R1_FE_VERIFY(r);
    SECP521R1_FE_VERIFY_MAGNITUDE(r, 31);

    secp521r1_fe_impl_half(r);
    r->magnitude = (r->magnitude >> 1) + 1;
    r->normalized = 0;

    SECP521R1_FE_VERIFY(r);
}

#endif /* defined(VERIFY) */

#endif /* SECP521R1_FIELD_IMPL_H */
