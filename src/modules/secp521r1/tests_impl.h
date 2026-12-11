/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_MODULE_SECP521R1_TESTS_H
#define SECP256K1_MODULE_SECP521R1_TESTS_H

#include "../../secp521r1/testutil.h"
#include "../../unit_test.h"

/***** FIELD TESTS *****/

static void secp521r1_test_random_fe_non_square(secp521r1_fe *ns) {
    secp521r1_fe r;
    secp521r1_testutil_random_fe_non_zero(ns);
    if (secp521r1_fe_sqrt(&r, ns)) {
        secp521r1_fe_negate(ns, ns, 1);
    }
}

static int secp521r1_test_fe_equal(const secp521r1_fe *a, const secp521r1_fe *b) {
    secp521r1_fe an = *a;
    secp521r1_fe bn = *b;
    secp521r1_fe_normalize_weak(&an);
    return secp521r1_fe_equal(&an, &bn);
}

static void run_secp521r1_fe_equal_magnitude_boundaries(void) {
    int i;
    secp521r1_fe a, b;
    for (i = 0; i < 100 * COUNT; ++i) {
        secp521r1_testutil_random_fe(&a);
        b = a;
        secp521r1_testutil_random_fe_magnitude(&a, 1);
        secp521r1_testutil_random_fe_magnitude(&b, 30);
        CHECK(secp521r1_fe_equal(&a, &b));
    }
}

static void run_secp521r1_field_convert(void) {
    static const unsigned char b66[66] = {
        0x01, 0x01, 0x02, 0x03, 0x04, 0x05, 0x06, 0x07,
        0x08, 0x09, 0x0A, 0x0B, 0x0C, 0x0D, 0x0E, 0x0F,
        0x10, 0x11, 0x12, 0x13, 0x14, 0x15, 0x16, 0x17,
        0x18, 0x19, 0x1A, 0x1B, 0x1C, 0x1D, 0x1E, 0x1F,
        0x20, 0x21, 0x22, 0x23, 0x24, 0x25, 0x26, 0x27,
        0x28, 0x29, 0x2A, 0x2B, 0x2C, 0x2D, 0x2E, 0x2F,
        0x30, 0x31, 0x32, 0x33, 0x34, 0x35, 0x36, 0x37,
        0x38, 0x39, 0x3A, 0x3B, 0x3C, 0x3D, 0x3E, 0x3F,
        0x40, 0x41,
    };
    static const secp521r1_fe_storage fes = SECP521R1_FE_STORAGE_CONST(
        0x00000101, 0x02030405, 0x06070809, 0x0a0b0c0d,
        0x0e0f1011, 0x12131415, 0x16171819, 0x1a1b1c1d,
        0x1e1f2021, 0x22232425, 0x26272829, 0x2a2b2c2d,
        0x2e2f3031, 0x32333435, 0x36373839, 0x3a3b3c3d,
        0x3e3f4041
    );
    static const secp521r1_fe fe = SECP521R1_FE_CONST(
        0x00000101, 0x02030405, 0x06070809, 0x0a0b0c0d,
        0x0e0f1011, 0x12131415, 0x16171819, 0x1a1b1c1d,
        0x1e1f2021, 0x22232425, 0x26272829, 0x2a2b2c2d,
        0x2e2f3031, 0x32333435, 0x36373839, 0x3a3b3c3d,
        0x3e3f4041
    );
    secp521r1_fe fe2;
    unsigned char b662[66];
    secp521r1_fe_storage fes2;
    /* Check conversions to fe. */
    CHECK(secp521r1_fe_set_b66_limit(&fe2, b66));
    CHECK(secp521r1_fe_equal(&fe, &fe2));
    secp521r1_fe_from_storage(&fe2, &fes);
    CHECK(secp521r1_fe_equal(&fe, &fe2));
    /* Check conversion from fe. */
    secp521r1_fe_get_b66(b662, &fe);
    CHECK(memcmp(b662, b66, 66) == 0);
    secp521r1_fe_to_storage(&fes2, &fe);
    CHECK(memcmp(&fes2, &fes, sizeof(fes)) == 0);
}

static void run_secp521r1_field_b66_overflow(void) {
    {
        static const unsigned char limit[66] = {
            0x01, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
            0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
            0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
            0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
            0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
            0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
            0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
            0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
            0xFF, 0xFE,
        };
        unsigned char out[66];
        secp521r1_fe fe;
        /* p-1 is the largest accepted encoding. */
        CHECK(secp521r1_fe_set_b66_limit(&fe, limit) == 1);
        secp521r1_fe_get_b66(out, &fe);
        CHECK(memcmp(out, limit, sizeof(out)) == 0);
    }
    {
        static const unsigned char zero_overflow[66] = {
            0x01, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
            0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
            0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
            0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
            0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
            0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
            0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
            0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
            0xFF, 0xFF,
        };
        static const unsigned char zero[66] = { 0x00 };
        unsigned char out[66];
        secp521r1_fe fe;
        CHECK(secp521r1_fe_set_b66_limit(&fe, zero_overflow) == 0);
        secp521r1_fe_set_b66_mod(&fe, zero_overflow);
        CHECK(secp521r1_fe_normalizes_to_zero(&fe) == 1);
        secp521r1_fe_normalize(&fe);
        CHECK(secp521r1_fe_is_zero(&fe) == 1);
        secp521r1_fe_get_b66(out, &fe);
        CHECK(memcmp(out, zero, 66) == 0);
    }
    {
        static const unsigned char one_overflow[66] = {
            0x02, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00,
        };
        static const unsigned char one[66] = {
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x01,
        };
        unsigned char out[66];
        secp521r1_fe fe;
        CHECK(secp521r1_fe_set_b66_limit(&fe, one_overflow) == 0);
        secp521r1_fe_set_b66_mod(&fe, one_overflow);
        secp521r1_fe_normalize(&fe);
        CHECK(secp521r1_fe_cmp_var(&fe, &secp521r1_fe_one) == 0);
        secp521r1_fe_get_b66(out, &fe);
        CHECK(memcmp(out, one, 66) == 0);
    }
    {
        static const unsigned char ff_overflow[66] = {
            0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
            0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
            0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
            0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
            0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
            0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
            0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
            0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
            0xFF, 0xFF,
        };
        static const unsigned char ff[66] = {
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x7F,
        };
        unsigned char out[66];
        secp521r1_fe fe;
        const secp521r1_fe fe_ff = SECP521R1_FE_CONST(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 127);
        CHECK(secp521r1_fe_set_b66_limit(&fe, ff_overflow) == 0);
        secp521r1_fe_set_b66_mod(&fe, ff_overflow);
        secp521r1_fe_normalize(&fe);
        CHECK(secp521r1_fe_cmp_var(&fe, &fe_ff) == 0);
        secp521r1_fe_get_b66(out, &fe);
        CHECK(memcmp(out, ff, 66) == 0);
    }
}

/* Returns true if two field elements have the same representation. */
static int secp521r1_test_fe_identical(const secp521r1_fe *a, const secp521r1_fe *b) {
    int ret = 1;
    /* Compare the struct member that holds the limbs. */
    ret &= (memcmp(a->n, b->n, sizeof(a->n)) == 0);
    return ret;
}

static void run_secp521r1_fe_half(void) {
    secp521r1_fe t, u;
    int m;

    /* Check magnitude 0 input */
    secp521r1_fe_get_bounds(&t, 0);
    secp521r1_fe_half(&t);
#ifdef VERIFY
    CHECK(t.magnitude == 1);
    CHECK(t.normalized == 0);
#endif
    CHECK(secp521r1_fe_normalizes_to_zero(&t));

    /* Check non-zero magnitudes in the supported range */
    for (m = 1; m < 32; m++) {
        /* Check max-value input */
        secp521r1_fe_get_bounds(&t, m);

        u = t;
        secp521r1_fe_half(&u);
#ifdef VERIFY
        CHECK(u.magnitude == (m >> 1) + 1);
        CHECK(u.normalized == 0);
#endif
        secp521r1_fe_normalize_weak(&u);
        secp521r1_fe_add(&u, &u);
        CHECK(secp521r1_test_fe_equal(&t, &u));

        /* Check an input whose lowest limb is odd. */
        secp521r1_fe_get_bounds(&t, m);
        CHECK(t.n[0] > 0);
        CHECK((t.n[0] & 1) == 0);
        --t.n[0];

        u = t;
        secp521r1_fe_half(&u);
#ifdef VERIFY
        CHECK(u.magnitude == (m >> 1) + 1);
        CHECK(u.normalized == 0);
#endif
        secp521r1_fe_normalize_weak(&u);
        secp521r1_fe_add(&u, &u);
        CHECK(secp521r1_test_fe_equal(&t, &u));
    }
}

static void secp521r1_test_fe_normalization(const secp521r1_fe *a) {
    secp521r1_fe full = *a, weak = *a, var = *a;
    int zero;

    secp521r1_fe_normalize(&full);
    zero = secp521r1_fe_is_zero(&full);
    CHECK(secp521r1_fe_normalizes_to_zero(a) == zero);
    CHECK(secp521r1_fe_normalizes_to_zero_var(a) == zero);
    secp521r1_fe_normalize_var(&var);
    CHECK(secp521r1_test_fe_identical(&full, &var));
    secp521r1_fe_normalize_weak(&weak);
#ifdef VERIFY
    CHECK(weak.magnitude == 1);
    CHECK(weak.normalized == a->normalized);
#endif
    secp521r1_fe_normalize(&weak);
    CHECK(secp521r1_test_fe_identical(&full, &weak));
}

static void secp521r1_test_fe_normalization_boundaries(void) {
    const secp521r1_fe p = SECP521R1_FE_CONST(
        0x1ff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff,
        0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff,
        0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff,
        0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff);
    secp521r1_fe special[4], a, b, sum, neg, zero;
    int i, j, m;

    secp521r1_fe_set_int(&special[0], 1);
    special[1] = p;
    special[2] = p; --special[2].n[0];
    special[3] = p; ++special[3].n[0];
    secp521r1_fe_set_int(&zero, 0);
    secp521r1_test_fe_normalization(&zero);
    for (m = 1; m <= 32; ++m) {
        /* p, 2p, ... and the maximum permitted limbs. */
        secp521r1_fe_add(&zero, &p);
        secp521r1_test_fe_normalization(&zero);
        secp521r1_fe_get_bounds(&a, m);
        secp521r1_test_fe_normalization(&a);
        for (j = 0; j < 9; ++j) {
            b = a;
            --b.n[j];
            secp521r1_test_fe_normalization(&b);
        }
        /* 1, p, p-1 and p+1, each at every magnitude. */
        for (j = 0; j < 4; ++j) {
            secp521r1_fe_get_bounds(&a, m - 1);
            secp521r1_fe_add(&a, &special[j]);
            secp521r1_test_fe_normalization(&a);
        }
    }
    /* Attain the largest top limb that the weak normalization returns: the
     * other limbs are at their limit for magnitude 32, 32 * 2^58 + 2^17, and
     * each of them passes on a carry of 32. */
    secp521r1_fe_get_bounds(&a, 32);
    a.n[8] = 32 * 0x200000000000000ULL - 1;
    secp521r1_test_fe_normalization(&a);
    secp521r1_fe_normalize_weak(&a);
    CHECK(a.n[8] == 0x200000000000000ULL + 31);
    CHECK(a.n[0] == ((uint64_t)1 << 17) + 31);
    for (j = 1; j < 8; ++j) {
        CHECK(a.n[j] == ((uint64_t)1 << 17) + 32);
    }
    /* Exercise the variable predicate's slow path with low limb zero. */
    for (j = 1; j < 9; ++j) {
        secp521r1_fe_get_bounds(&a, 1);
        memset(a.n, 0, sizeof(a.n));
        a.n[j] = 1;
        secp521r1_test_fe_normalization(&a);
    }
    for (i = 0; i < 10 * COUNT; ++i) {
        secp521r1_testutil_random_fe(&a);
        sum = a;
        neg = a;
        for (m = 1; m <= 32; ++m) {
            b = a;
            secp521r1_fe_mul_int_unchecked(&b, m);
            secp521r1_test_fe_normalization(&b);
            secp521r1_test_fe_normalization(&sum);
            secp521r1_test_fe_normalization(&neg);
            if (m < 32) {
                secp521r1_testutil_random_fe_test(&b);
                secp521r1_fe_add(&sum, &b);
                secp521r1_fe_negate_unchecked(&neg, &neg, m);
            }
        }
    }
}

static void run_secp521r1_field_misc(void) {
    secp521r1_fe x;
    secp521r1_fe y;
    secp521r1_fe z;
    secp521r1_fe q;
    secp521r1_fe fe5 = SECP521R1_FE_CONST(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 5);
    int i, j;
    secp521r1_test_fe_normalization_boundaries();
    for (i = 0; i < 1000 * COUNT; i++) {
        secp521r1_fe_storage xs, ys, zs;
        if (i & 1) {
            secp521r1_testutil_random_fe(&x);
        } else {
            secp521r1_testutil_random_fe_test(&x);
        }
        secp521r1_testutil_random_fe_non_zero(&y);
        /* Test the fe equality and comparison operations. */
        CHECK(secp521r1_fe_cmp_var(&x, &x) == 0);
        CHECK(secp521r1_fe_equal(&x, &x));
        z = x;
        secp521r1_fe_add(&z,&y);
        /* Test fe conditional move; z is not normalized here. */
        q = x;
        secp521r1_fe_cmov(&x, &z, 0);
#ifdef VERIFY
        CHECK(!x.normalized);
        CHECK((x.magnitude == q.magnitude) || (x.magnitude == z.magnitude));
        CHECK((x.magnitude >= q.magnitude) && (x.magnitude >= z.magnitude));
#endif
        x = q;
        secp521r1_fe_cmov(&x, &x, 1);
        CHECK(!secp521r1_test_fe_identical(&x, &z));
        CHECK(secp521r1_test_fe_identical(&x, &q));
        secp521r1_fe_cmov(&q, &z, 1);
#ifdef VERIFY
        CHECK(!q.normalized);
        CHECK((q.magnitude == x.magnitude) || (q.magnitude == z.magnitude));
        CHECK((q.magnitude >= x.magnitude) && (q.magnitude >= z.magnitude));
#endif
        CHECK(secp521r1_test_fe_identical(&q, &z));
        q = z;
        secp521r1_fe_normalize_var(&x);
        secp521r1_fe_normalize_var(&z);
        CHECK(!secp521r1_fe_equal(&x, &z));
        secp521r1_fe_normalize_var(&q);
        secp521r1_fe_cmov(&q, &z, (i&1));
#ifdef VERIFY
        CHECK(q.normalized && q.magnitude == 1);
#endif
        for (j = 0; j < 6; j++) {
            secp521r1_fe_negate_unchecked(&z, &z, j+1);
            secp521r1_fe_normalize_var(&q);
            secp521r1_fe_cmov(&q, &z, (j&1));
#ifdef VERIFY
            CHECK(!q.normalized && q.magnitude == z.magnitude);
#endif
        }
        secp521r1_fe_normalize_var(&z);
        /* Test storage conversion and conditional moves. */
        secp521r1_fe_to_storage(&xs, &x);
        secp521r1_fe_to_storage(&ys, &y);
        secp521r1_fe_to_storage(&zs, &z);
        secp521r1_fe_storage_cmov(&zs, &xs, 0);
        secp521r1_fe_storage_cmov(&zs, &zs, 1);
        CHECK(memcmp(&xs, &zs, sizeof(xs)) != 0);
        secp521r1_fe_storage_cmov(&ys, &xs, 1);
        CHECK(memcmp(&xs, &ys, sizeof(xs)) == 0);
        secp521r1_fe_from_storage(&x, &xs);
        secp521r1_fe_from_storage(&y, &ys);
        secp521r1_fe_from_storage(&z, &zs);
        /* Test that mul_int, mul, and add agree. */
        secp521r1_fe_add(&y, &x);
        secp521r1_fe_add(&y, &x);
        z = x;
        secp521r1_fe_mul_int(&z, 3);
        CHECK(secp521r1_test_fe_equal(&y, &z));
        secp521r1_fe_add(&y, &x);
        secp521r1_fe_add(&z, &x);
        CHECK(secp521r1_test_fe_equal(&z, &y));
        z = x;
        secp521r1_fe_mul_int(&z, 5);
        secp521r1_fe_mul(&q, &x, &fe5);
        CHECK(secp521r1_test_fe_equal(&z, &q));
        secp521r1_fe_negate(&x, &x, 1);
        secp521r1_fe_add(&z, &x);
        secp521r1_fe_add(&q, &x);
        CHECK(secp521r1_test_fe_equal(&y, &z));
        CHECK(secp521r1_test_fe_equal(&q, &y));
        /* Check secp521r1_fe_half. */
        z = x;
        secp521r1_fe_half(&z);
        secp521r1_fe_add(&z, &z);
        CHECK(secp521r1_test_fe_equal(&x, &z));
        secp521r1_fe_add(&z, &z);
        secp521r1_fe_half(&z);
        CHECK(secp521r1_test_fe_equal(&x, &z));
    }
}

static void secp521r1_test_fe_mul(const secp521r1_fe* a, const secp521r1_fe* b, int use_sqr)
{
    secp521r1_fe c, an, bn;
    /* Variables in BE 66-byte format. */
    unsigned char a66[66], b66[66], c66[66];
    /* Variables in LE 33x uint16_t format. */
    uint16_t a16[33], b16[33], c16[33];
    /* Field modulus in LE 33x uint16_t format. */
    static const uint16_t m16[33] = {
        0xffff, 0xffff, 0xffff, 0xffff, 0xffff, 0xffff, 0xffff, 0xffff,
        0xffff, 0xffff, 0xffff, 0xffff, 0xffff, 0xffff, 0xffff, 0xffff,
        0xffff, 0xffff, 0xffff, 0xffff, 0xffff, 0xffff, 0xffff, 0xffff,
        0xffff, 0xffff, 0xffff, 0xffff, 0xffff, 0xffff, 0xffff, 0xffff,
        0x01ff,
    };
    uint16_t t16[66], r16[33] = {0}, sub16[33];
    uint64_t carry = 0;
    int i, j;

    /* Compute C = A * B in fe format. */
    c = *a;
    if (use_sqr) {
        secp521r1_fe_sqr(&c, &c);
    } else {
        secp521r1_fe_mul(&c, &c, b);
    }

    /* Convert A, B, C into LE 33x uint16_t format. */
    an = *a;
    bn = *b;
    secp521r1_fe_normalize_var(&c);
    secp521r1_fe_normalize_var(&an);
    secp521r1_fe_normalize_var(&bn);
    secp521r1_fe_get_b66(a66, &an);
    secp521r1_fe_get_b66(b66, &bn);
    secp521r1_fe_get_b66(c66, &c);
    for (i = 0; i < 33; ++i) {
        a16[i] = a66[65 - 2*i] + ((uint16_t)a66[64 - 2*i] << 8);
        b16[i] = b66[65 - 2*i] + ((uint16_t)b66[64 - 2*i] << 8);
        c16[i] = c66[65 - 2*i] + ((uint16_t)c66[64 - 2*i] << 8);
    }
    /* Compute T = A * B in LE 66x uint16_t format. */
    for (i = 0; i < 66; ++i) {
        for (j = i < 33 ? 0 : i - 32; j <= i && j < 33; ++j) {
            carry += (uint64_t)a16[j] * b16[i - j];
        }
        t16[i] = carry & 0xFFFF;
        carry >>= 16;
    }
    CHECK(carry == 0);
    /* Binary long division, independent of the field's Mersenne reduction. */
    for (i = 1055; i >= 0; --i) {
        int32_t borrow = 0;
        carry = (t16[i / 16] >> (i % 16)) & 1;
        for (j = 0; j < 33; ++j) {
            carry += (uint32_t)r16[j] << 1;
            r16[j] = carry & 0xFFFF;
            carry >>= 16;
            borrow += (int32_t)r16[j] - m16[j];
            sub16[j] = borrow & 0xFFFF;
            borrow >>= 16;
        }
        CHECK(carry == 0);
        if (borrow == 0) {
            memcpy(r16, sub16, sizeof(r16));
        }
    }
    /* Compare */
    CHECK(memcmp(r16, c16, sizeof(c16)) == 0);
}

static void run_secp521r1_fe_mul(void) {
    int i;
    {
        secp521r1_fe a, b, c, expected;
        /* Both operands at every magnitude-8 limb bound. */
        secp521r1_fe_get_bounds(&a, 8);
        b = a;
        secp521r1_test_fe_mul(&a, &b, 0);
        secp521r1_test_fe_mul(&a, &a, 1);

        /* The inner routines, called directly with all limbs at the limits of
         * magnitude 8, the largest ones that they accept, and with a result
         * that aliases the first operand. */
        b = a;
        secp521r1_fe_normalize_var(&b);
        secp521r1_test_fe_mul(&b, &b, 1);
        secp521r1_fe_sqr(&expected, &b);
        b = a;
        c = a;
        secp521r1_fe_mul_inner(c.n, c.n, b.n);
        secp521r1_fe_normalize_var(&c);
        CHECK(secp521r1_fe_equal(&c, &expected));
        c = a;
        secp521r1_fe_sqr_inner(c.n, c.n);
        secp521r1_fe_normalize_var(&c);
        CHECK(secp521r1_fe_equal(&c, &expected));
    }
    for (i = 0; i < 100 * COUNT; ++i) {
        secp521r1_fe a, b, c, d;
        secp521r1_testutil_random_fe(&a);
        secp521r1_testutil_random_fe_magnitude(&a, 8);
        secp521r1_testutil_random_fe(&b);
        secp521r1_testutil_random_fe_magnitude(&b, 8);
        secp521r1_testutil_random_fe_test(&c);
        secp521r1_testutil_random_fe_magnitude(&c, 8);
        secp521r1_testutil_random_fe_test(&d);
        secp521r1_testutil_random_fe_magnitude(&d, 8);
        secp521r1_test_fe_mul(&a, &a, 1);
        secp521r1_test_fe_mul(&c, &c, 1);
        secp521r1_test_fe_mul(&a, &b, 0);
        secp521r1_test_fe_mul(&a, &c, 0);
        secp521r1_test_fe_mul(&c, &b, 0);
        secp521r1_test_fe_mul(&c, &d, 0);
    }
}

static void run_secp521r1_fe_sqr(void) {
    int i;
    secp521r1_fe x, y, lhs, rhs, tmp;

    secp521r1_fe_set_int(&x, 1);
    secp521r1_fe_negate(&x, &x, 1);

    for (i = 1; i <= 1042; ++i) {
        secp521r1_fe_mul_int(&x, 2);
        secp521r1_fe_normalize(&x);

        /* Check that (x+y)*(x-y) = x^2 - y*2 for some random values y */
        secp521r1_testutil_random_fe_test(&y);

        lhs = x;
        secp521r1_fe_add(&lhs, &y);         /* lhs = x+y */
        secp521r1_fe_negate(&tmp, &y, 1);   /* tmp = -y */
        secp521r1_fe_add(&tmp, &x);         /* tmp = x-y */
        secp521r1_fe_mul(&lhs, &lhs, &tmp); /* lhs = (x+y)*(x-y) */

        secp521r1_fe_sqr(&rhs, &x);         /* rhs = x^2 */
        secp521r1_fe_sqr(&tmp, &y);         /* tmp = y^2 */
        secp521r1_fe_negate(&tmp, &tmp, 1); /* tmp = -y^2 */
        secp521r1_fe_add(&rhs, &tmp);       /* rhs = x^2 - y^2 */

        CHECK(secp521r1_test_fe_equal(&lhs, &rhs));
    }
}

static void secp521r1_test_sqrt(const secp521r1_fe *a, const secp521r1_fe *k) {
    secp521r1_fe r1, r2;
    int v = secp521r1_fe_sqrt(&r1, a);
    CHECK((v == 0) == (k == NULL));

    if (k != NULL) {
        /* Check that the returned root is +/- the given known answer */
        secp521r1_fe_negate(&r2, &r1, 1);
        secp521r1_fe_add(&r1, k); secp521r1_fe_add(&r2, k);
        secp521r1_fe_normalize(&r1); secp521r1_fe_normalize(&r2);
        CHECK(secp521r1_fe_is_zero(&r1) || secp521r1_fe_is_zero(&r2));
    }
}

/* Repeated squaring gives the same result as repeated calls of the squaring, for inputs of
 * every magnitude that the squaring accepts, also if the result aliases the input. */
static void run_secp521r1_fe_sqrn(void) {
    int i, j;

    for (i = 0; i < 16 * COUNT; i++) {
        secp521r1_fe x, r, expected;
        /* Mostly few squarings, and sometimes about as many as the square root uses. */
        const int n = 1 + testrand_int(i % 16 == 0 ? 600 : 16);

        secp521r1_testutil_random_fe_test(&x);
        secp521r1_testutil_random_fe_magnitude(&x, 8);
        secp521r1_fe_sqr(&expected, &x);
        for (j = 1; j < n; j++) {
            secp521r1_fe_sqr(&expected, &expected);
        }
        secp521r1_fe_sqrn(&r, &x, n);
        CHECK(secp521r1_test_fe_equal(&r, &expected));
        r = x;
        secp521r1_fe_sqrn(&r, &r, n);
        CHECK(secp521r1_test_fe_equal(&r, &expected));
    }
}

static void run_secp521r1_fe_sqrt(void) {
    secp521r1_fe ns, x, s, t;
    int i;

    /* Check sqrt(0) is 0 */
    secp521r1_fe_set_int(&x, 0);
    secp521r1_fe_sqr(&s, &x);
    secp521r1_test_sqrt(&s, &x);

    /* Check sqrt of small squares (and their negatives) */
    for (i = 1; i <= 100; i++) {
        secp521r1_fe_set_int_unchecked(&x, i);
        secp521r1_fe_sqr(&s, &x);
        secp521r1_test_sqrt(&s, &x);
        secp521r1_fe_negate(&t, &s, 1);
        secp521r1_test_sqrt(&t, NULL);
    }

    /* Consistency checks for large random values */
    for (i = 0; i < 10; i++) {
        int j;
        secp521r1_test_random_fe_non_square(&ns);
        for (j = 0; j < COUNT; j++) {
            secp521r1_testutil_random_fe(&x);
            secp521r1_fe_sqr(&s, &x);
            secp521r1_test_sqrt(&s, &x);
            secp521r1_fe_negate(&t, &s, 1);
            secp521r1_test_sqrt(&t, NULL);
            secp521r1_fe_mul(&t, &s, &ns);
            secp521r1_test_sqrt(&t, NULL);
        }
    }
}

static void run_secp521r1_fe_cmov(void) {
    static const secp521r1_fe zero = SECP521R1_FE_CONST(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0);
    static const secp521r1_fe one = SECP521R1_FE_CONST(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1);
    static const secp521r1_fe max = SECP521R1_FE_CONST(
        0x000001ff, 0xffffffff, 0xffffffff, 0xffffffff,
        0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff,
        0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff,
        0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff,
        0xffffffff
    );
    secp521r1_fe r = max;
    secp521r1_fe a = zero;

    secp521r1_fe_cmov(&r, &a, 0);
    CHECK(secp521r1_test_fe_identical(&r, &max));

    r = zero; a = max;
    secp521r1_fe_cmov(&r, &a, 1);
    CHECK(secp521r1_test_fe_identical(&r, &max));

    a = zero;
    secp521r1_fe_cmov(&r, &a, 1);
    CHECK(secp521r1_test_fe_identical(&r, &zero));

    a = one;
    secp521r1_fe_cmov(&r, &a, 1);
    CHECK(secp521r1_test_fe_identical(&r, &one));

    r = one; a = zero;
    secp521r1_fe_cmov(&r, &a, 0);
    CHECK(secp521r1_test_fe_identical(&r, &one));
}

static void run_secp521r1_fe_storage_cmov(void) {
    static const secp521r1_fe_storage zero = SECP521R1_FE_STORAGE_CONST(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0);
    static const secp521r1_fe_storage one = SECP521R1_FE_STORAGE_CONST(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1);
    static const secp521r1_fe_storage max = SECP521R1_FE_STORAGE_CONST(
        0x000001ff, 0xffffffff, 0xffffffff, 0xffffffff,
        0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff,
        0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff,
        0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff,
        0xffffffff
    );
    secp521r1_fe_storage r = max;
    secp521r1_fe_storage a = zero;

    secp521r1_fe_storage_cmov(&r, &a, 0);
    CHECK(memcmp(&r, &max, sizeof(r)) == 0);

    r = zero; a = max;
    secp521r1_fe_storage_cmov(&r, &a, 1);
    CHECK(memcmp(&r, &max, sizeof(r)) == 0);

    a = zero;
    secp521r1_fe_storage_cmov(&r, &a, 1);
    CHECK(memcmp(&r, &zero, sizeof(r)) == 0);

    a = one;
    secp521r1_fe_storage_cmov(&r, &a, 1);
    CHECK(memcmp(&r, &one, sizeof(r)) == 0);

    r = one; a = zero;
    secp521r1_fe_storage_cmov(&r, &a, 0);
    CHECK(memcmp(&r, &one, sizeof(r)) == 0);
}

/***** FIELD INVERSE TESTS *****/

static const secp521r1_fe secp521r1_test_fe_minus_one = SECP521R1_FE_CONST(
        0x000001ff, 0xffffffff, 0xffffffff, 0xffffffff,
        0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff,
        0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff,
        0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff,
        0xfffffffe
    );

static void secp521r1_test_fe_inverse(secp521r1_fe* out, const secp521r1_fe* x, int var)
{
    secp521r1_fe l, r, t;

    (var ? secp521r1_fe_inv_var : secp521r1_fe_inv)(&l, x) ;   /* l = 1/x */
    if (out) *out = l;
    t = *x;                                                    /* t = x */
    if (secp521r1_fe_normalizes_to_zero_var(&t)) {
        CHECK(secp521r1_fe_normalizes_to_zero(&l));
        return;
    }
    secp521r1_fe_mul(&t, x, &l);                               /* t = x*(1/x) */
    secp521r1_fe_add(&t, &secp521r1_test_fe_minus_one);                       /* t = x*(1/x)-1 */
    CHECK(secp521r1_fe_normalizes_to_zero(&t));                /* x*(1/x)-1 == 0 */
    r = *x;                                                    /* r = x */
    secp521r1_fe_add(&r, &secp521r1_test_fe_minus_one);                       /* r = x-1 */
    if (secp521r1_fe_normalizes_to_zero_var(&r)) return;
    (var ? secp521r1_fe_inv_var : secp521r1_fe_inv)(&r, &r);   /* r = 1/(x-1) */
    secp521r1_fe_add(&l, &secp521r1_test_fe_minus_one);                       /* l = 1/x-1 */
    (var ? secp521r1_fe_inv_var : secp521r1_fe_inv)(&l, &l);   /* l = 1/(1/x-1) */
    secp521r1_fe_add(&l, &secp521r1_fe_one);                   /* l = 1/(1/x-1)+1 */
    secp521r1_fe_add(&l, &r);                                  /* l = 1/(1/x-1)+1 + 1/(x-1) */
    CHECK(secp521r1_fe_normalizes_to_zero_var(&l));            /* l == 0 */
}

/* Independent reference for field inverses, using Fermat's little theorem. */
static void secp521r1_test_fermat_fe(secp521r1_fe *r, const secp521r1_fe *x) {
    secp521r1_fe t = *x, x1, x7, save;
    int i, j;
    /* Compute x^(p-2) = x^(2^521-3) with 526 squarings and 15
     * multiplications, the same sequence for every x (including 0). */
    secp521r1_fe_normalize(&t);
    x1 = t;
    secp521r1_fe_sqr(&x7, &t);
    secp521r1_fe_mul(&x7, &x7, &x1);     /* x^(2^2-1) */
    save = x7;
    secp521r1_fe_sqr(&x7, &x7);
    secp521r1_fe_mul(&x7, &x7, &x1);     /* x^(2^3-1) */
    for (i = 0; i < 2; i++) {
        secp521r1_fe_sqr(&x7, &x7);
    }
    secp521r1_fe_mul(&x7, &x7, &save);   /* x^(2^5-1) */
    for (i = 0; i < 2; i++) {
        secp521r1_fe_sqr(&x7, &x7);
    }
    secp521r1_fe_mul(&x7, &x7, &save);   /* x^(2^7-1) */
    /* t = x^(2^i-1) becomes x^(2^(2i)-1), ending at x^(2^512-1). */
    for (i = 1; i <= 256; i *= 2) {
        save = t;
        for (j = 0; j < i; j++) {
            secp521r1_fe_sqr(&t, &t);
        }
        secp521r1_fe_mul(&t, &t, &save);
    }
    for (i = 0; i < 7; i++) {
        secp521r1_fe_sqr(&t, &t);
    }
    secp521r1_fe_mul(&t, &t, &x7);       /* x^(2^519-1) */
    secp521r1_fe_sqr(&t, &t);
    secp521r1_fe_sqr(&t, &t);
    secp521r1_fe_mul(r, &t, &x1);        /* x^(2^521-3) */
    secp521r1_fe_normalize(r);
}

/* Decrement the 66-byte big endian number a by b. */
static void secp521r1_test_b66_sub(unsigned char *a, const unsigned char *b) {
    unsigned int borrow = 0;
    int i;
    for (i = 65; i >= 0; --i) {
        unsigned int diff = a[i] - b[i] - borrow;
        a[i] = diff & 255;
        borrow = (diff >> 8) & 1;
    }
    CHECK(borrow == 0);
}

/* Invoke test_case on a range of edge cases and random values below 2^521, given
 * the modulus that is being tested (in 66-byte big endian form). */
static void secp521r1_test_modinv_cases(const unsigned char *modulus, void (*test_case)(const unsigned char *bin66)) {
    unsigned char bin[66], power[66], one[66] = {0};
    int k, i, j;
    one[65] = 1;
    /* 0, 1, 2, M-1, M-2, (M+1)/2. */
    memset(bin, 0, sizeof(bin));
    for (i = 0; i <= 2; ++i) {
        bin[65] = i;
        test_case(bin);
    }
    memcpy(bin, modulus, sizeof(bin));
    for (i = 0; i < 2; ++i) {
        secp521r1_test_b66_sub(bin, one);
        test_case(bin);
    }
    for (i = 65; i >= 0; --i) {
        bin[i] = (modulus[i] >> 1) | (i > 0 ? (modulus[i - 1] & 1) << 7 : 0);
    }
    for (i = 65; i >= 0; --i) {
        if (++bin[i] != 0) {
            break;
        }
    }
    test_case(bin);
    /* 2^k, 2^k-1, M-2^k. */
    for (k = 0; k <= 520; ++k) {
        memset(power, 0, sizeof(power));
        power[65 - k / 8] = 1 << (k & 7);
        test_case(power);
        memcpy(bin, power, sizeof(bin));
        secp521r1_test_b66_sub(bin, one);
        test_case(bin);
        memcpy(bin, modulus, sizeof(bin));
        secp521r1_test_b66_sub(bin, power);
        test_case(bin);
    }
    /* Runs of zero/one 62-bit limbs in either direction, and alternating limbs. */
    for (i = 0; i < 9; ++i) {
        for (j = 0; j < 3; ++j) {
            memset(bin, 0, sizeof(bin));
            for (k = 0; k <= 520; ++k) {
                if ((j == 0 && k / 62 <= i) || (j == 1 && k / 62 >= i) ||
                    (j == 2 && (k / 62 + i) % 2 == 0)) {
                    bin[65 - k / 8] |= 1 << (k & 7);
                }
            }
            test_case(bin);
        }
    }
    for (i = 0; i < 64 * COUNT; ++i) {
        testrand_bytes_test(bin, sizeof(bin));
        bin[0] &= 1;
        test_case(bin);
        testrand256(bin + 2);
        testrand256(bin + 34);
        bin[0] = testrand_bits(1);
        bin[1] = testrand_bits(8);
        test_case(bin);
    }
}

/* Test the modular inversion functions directly on the field element whose (possibly
 * unreduced) 66-byte big endian encoding is given. */
static void secp521r1_test_fe_modinv_case(const unsigned char *bin) {
    secp256k1_modinv64_521_signed62 x, inv, inv_var, twice;
    const secp256k1_modinv64_521_modinfo *modinfo = &secp521r1_const_modinfo_fe;
    secp521r1_fe v, vi, vr, vp;
    int zero, i;

    secp521r1_fe_set_b66_mod(&v, bin);
    secp521r1_fe_normalize(&v);
    secp521r1_fe_to_signed62(&x, &v);
    zero = secp521r1_fe_is_zero(&v);
    inv = x;
    inv_var = x;
    secp256k1_modinv64_521(&inv, modinfo);
    secp256k1_modinv64_521_var(&inv_var, modinfo);
    CHECK(memcmp(&inv, &inv_var, sizeof(inv)) == 0);
    /* A negative lower limb and compensating carry represent the same integer. */
    for (i = 0; i < 8; ++i) {
        if (x.v[i] > 0 && (uint64_t)x.v[i + 1] < (UINT64_MAX >> 2)) {
            secp256k1_modinv64_521_signed62 alternate = x, alternate_var;
            alternate.v[i] -= (int64_t)1 << 62;
            ++alternate.v[i + 1];
            alternate_var = alternate;
            secp256k1_modinv64_521(&alternate, modinfo);
            secp256k1_modinv64_521_var(&alternate_var, modinfo);
            CHECK(memcmp(&alternate, &inv, sizeof(inv)) == 0);
            CHECK(memcmp(&alternate_var, &inv, sizeof(inv)) == 0);
            break;
        }
    }
    twice = inv;
    secp256k1_modinv64_521(&twice, modinfo);
    CHECK(memcmp(&twice, &x, sizeof(x)) == 0);
    twice = inv_var;
    secp256k1_modinv64_521_var(&twice, modinfo);
    CHECK(memcmp(&twice, &x, sizeof(x)) == 0);
    /* from_signed62 writes only the representation, not VERIFY metadata. */
    secp521r1_fe_set_int(&vi, 1);
    secp521r1_fe_from_signed62(&vi, &inv);
    secp521r1_fe_mul(&vp, &v, &vi);
    secp521r1_fe_normalize(&vp);
    secp521r1_fe_set_int(&vr, 1);
    CHECK(zero ? secp521r1_fe_is_zero(&vi) : secp521r1_fe_equal(&vp, &vr));
    secp521r1_test_fermat_fe(&vr, &v);
    CHECK(secp521r1_fe_equal(&vi, &vr));
}

static void run_secp521r1_fe_modinv(void) {
    unsigned char modulus[66];
    memset(modulus, 255, sizeof(modulus));
    modulus[0] = 1;
    secp521r1_test_modinv_cases(modulus, secp521r1_test_fe_modinv_case);
}

static void run_secp521r1_fe_inverse(void) {
    /* Fixed test cases for field inverses: pairs of (x, 1/x) mod p. */
    static const secp521r1_fe fe_cases[][2] = {
        /* 0 */
        {SECP521R1_FE_CONST(0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000),
         SECP521R1_FE_CONST(0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000)},
        /* 1 */
        {SECP521R1_FE_CONST(0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000001),
         SECP521R1_FE_CONST(0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000001)},
        /* -1 */
        {SECP521R1_FE_CONST(0x000001ff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xfffffffe),
         SECP521R1_FE_CONST(0x000001ff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xfffffffe)},
        /* 2 */
        {SECP521R1_FE_CONST(0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000002),
         SECP521R1_FE_CONST(0x00000100, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000)},
        /* 2**260 */
        {SECP521R1_FE_CONST(0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000010, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000),
         SECP521R1_FE_CONST(0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000020, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000)},
        /* p-2 */
        {SECP521R1_FE_CONST(0x000001ff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xfffffffd),
         SECP521R1_FE_CONST(0x000000ff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff)},
        /* 2**520 */
        {SECP521R1_FE_CONST(0x00000100, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000),
         SECP521R1_FE_CONST(0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000002)},
        /* p-2**260 */
        {SECP521R1_FE_CONST(0x000001ff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffef, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff),
         SECP521R1_FE_CONST(0x000001ff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffdf, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff)},
        /* 2**58-1 */
        {SECP521R1_FE_CONST(0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x03ffffff, 0xffffffff),
         SECP521R1_FE_CONST(0x00000000, 0x00000000, 0x00010000, 0x00000000, 0x00400000, 0x00000000, 0x10000000, 0x00000004, 0x00000000, 0x00000100, 0x00000000, 0x00004000, 0x00000000, 0x00100000, 0x00000000, 0x04000000, 0x00000001)},
        /* 2**58 */
        {SECP521R1_FE_CONST(0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x04000000, 0x00000000),
         SECP521R1_FE_CONST(0x00000000, 0x00000000, 0x00008000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000)},
        /* 2**58+1 */
        {SECP521R1_FE_CONST(0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x04000000, 0x00000001),
         SECP521R1_FE_CONST(0x00000155, 0x55555555, 0x5555aaaa, 0xaaaaaaaa, 0xaa955555, 0x55555555, 0x5aaaaaaa, 0xaaaaaaa9, 0x55555555, 0x555555aa, 0xaaaaaaaa, 0xaaaa9555, 0x55555555, 0x555aaaaa, 0xaaaaaaaa, 0xa9555555, 0x55555555)},
        /* 2**464+1 */
        {SECP521R1_FE_CONST(0x00000000, 0x00000000, 0x00010000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000001),
         SECP521R1_FE_CONST(0x000001fe, 0x01fe01fe, 0x01fe00ff, 0x00ff00ff, 0x00ff807f, 0x807f807f, 0x803fc03f, 0xc03fc03f, 0xe01fe01f, 0xe01fe00f, 0xf00ff00f, 0xf00ff807, 0xf807f807, 0xf803fc03, 0xfc03fc03, 0xfe01fe01, 0xfe01fe01)},
        /* p-(2**58-1) */
        {SECP521R1_FE_CONST(0x000001ff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xfc000000, 0x00000000),
         SECP521R1_FE_CONST(0x000001ff, 0xffffffff, 0xfffeffff, 0xffffffff, 0xffbfffff, 0xffffffff, 0xefffffff, 0xfffffffb, 0xffffffff, 0xfffffeff, 0xffffffff, 0xffffbfff, 0xffffffff, 0xffefffff, 0xffffffff, 0xfbffffff, 0xfffffffe)},
        /* Alternating bits (even positions) */
        {SECP521R1_FE_CONST(0x00000155, 0x55555555, 0x55555555, 0x55555555, 0x55555555, 0x55555555, 0x55555555, 0x55555555, 0x55555555, 0x55555555, 0x55555555, 0x55555555, 0x55555555, 0x55555555, 0x55555555, 0x55555555, 0x55555555),
         SECP521R1_FE_CONST(0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x00000003)},
        /* Alternating bits (odd positions) */
        {SECP521R1_FE_CONST(0x000000aa, 0xaaaaaaaa, 0xaaaaaaaa, 0xaaaaaaaa, 0xaaaaaaaa, 0xaaaaaaaa, 0xaaaaaaaa, 0xaaaaaaaa, 0xaaaaaaaa, 0xaaaaaaaa, 0xaaaaaaaa, 0xaaaaaaaa, 0xaaaaaaaa, 0xaaaaaaaa, 0xaaaaaaaa, 0xaaaaaaaa, 0xaaaaaaaa),
         SECP521R1_FE_CONST(0x000001ff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xfffffffc)},
        /* 2**512-1 */
        {SECP521R1_FE_CONST(0x00000000, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff),
         SECP521R1_FE_CONST(0x000001fd, 0xfeff7fbf, 0xdfeff7fb, 0xfdfeff7f, 0xbfdfeff7, 0xfbfdfeff, 0x7fbfdfef, 0xf7fbfdfe, 0xff7fbfdf, 0xeff7fbfd, 0xfeff7fbf, 0xdfeff7fb, 0xfdfeff7f, 0xbfdfeff7, 0xfbfdfeff, 0x7fbfdfef, 0xf7fbfdfd)},
        /* Deterministic SHAKE-256-derived full-width inputs. */
        {SECP521R1_FE_CONST(0x00000193, 0xbc89e8a5, 0x8debd522, 0x985215ed, 0x1033b333, 0x4947f570, 0xe8230fd6, 0x178510fa, 0x5fa8094c, 0xd574a12c, 0xfad9c7c4, 0xab3ff76f, 0x901b073e, 0xd5c7b145, 0x8113c079, 0x5c3035fb, 0x849e78d7),
         SECP521R1_FE_CONST(0x00000138, 0x3bd9dc9c, 0x391e286b, 0xc7bdc870, 0x3186b6a3, 0xeebd2c8e, 0xa24fbfe7, 0x7484831e, 0x9787879b, 0x42ef40d5, 0xe30a1954, 0x8edfde9d, 0x5f7d731a, 0x20dcf16d, 0x16efdb1e, 0x39766457, 0xa0e0174f)},
        {SECP521R1_FE_CONST(0x00000131, 0xf1aada89, 0x3ba28d6a, 0x9444bc55, 0xa4c0fbf3, 0xadef0df1, 0xeebac2d6, 0x0e519acb, 0x177984e6, 0x2e3f4604, 0x6f7d16a6, 0x55be6fdd, 0x7ccb8ab6, 0xa65deecd, 0xbf506001, 0x6cf8e0ee, 0x2a17d72c),
         SECP521R1_FE_CONST(0x00000009, 0x8540e302, 0x947e13b2, 0x536fa948, 0x0294fce8, 0xf38bdbf2, 0xdbb07c6c, 0xec3845b1, 0xdbe981e0, 0xc80682d5, 0x653e5a34, 0xd5a8d19c, 0x10e3bf0e, 0xdccaf0ba, 0x09e1dc8b, 0xb4c35202, 0x0a606b07)},
        {SECP521R1_FE_CONST(0x0000019d, 0x18560ddf, 0xfae30e6a, 0xbb684ce0, 0xf5d34999, 0x461cd7c9, 0x3e5e36a9, 0x78be2006, 0x3c876a6d, 0x7c62b82f, 0x26aecc4d, 0xae9d198a, 0x3cbb88cb, 0x79f5be88, 0x8b4e023c, 0xd04585e2, 0xbd0d8af4),
         SECP521R1_FE_CONST(0x00000027, 0x61be4a87, 0xd0e2e719, 0x309b095a, 0xaed1c00b, 0x7d704399, 0xb3173009, 0x82654a24, 0x0c76b393, 0x370da400, 0x9691474e, 0x629c9bb5, 0x347ee5a7, 0xc7c5e359, 0x9334c496, 0x58512a4f, 0xc9bb0e87)},
        {SECP521R1_FE_CONST(0x0000005f, 0xbc6d72dd, 0xc8866de7, 0xdbb8ebf7, 0xd406aa37, 0x4a6ad0eb, 0x6e6772f1, 0xa2eb2f72, 0x54d28aa7, 0xbe23d330, 0xad99a199, 0xcb8beb60, 0xad11032d, 0x25e3cd5c, 0x16221fff, 0xe94b10cb, 0xafbf40ed),
         SECP521R1_FE_CONST(0x00000183, 0xf25703cd, 0x4f1e9d6e, 0x7c64476b, 0x6e7cc80f, 0x439587ba, 0x250b8c66, 0xff748382, 0x9dbd55a7, 0xfa8a50a7, 0xd2df34bb, 0xe907c8a2, 0x77bd8693, 0x69cc06e1, 0x3aec0367, 0xcd816329, 0x9dbfbf86)},
        {SECP521R1_FE_CONST(0x000000d6, 0xa3f828fc, 0xed653af5, 0xa1708c54, 0x60b4de46, 0x03b9a2d5, 0x76e52e24, 0xe01fa2e3, 0x9b1b5561, 0x127d84d8, 0x6d2c299c, 0xdf05688a, 0x6824bcc5, 0xed00e4b7, 0x7ba5da50, 0xde6a3b00, 0x9062d19b),
         SECP521R1_FE_CONST(0x00000078, 0xe730fbb5, 0x63a9ac4f, 0x92b3a03a, 0x05b4a4dc, 0xc8166dfc, 0xde85030f, 0xe0715303, 0x794bd047, 0xe46ed4c8, 0x41bc88c0, 0xae61668a, 0xa3de7243, 0x34d8b42a, 0x50bca9c0, 0xc590a90f, 0x26f5286d)},
        {SECP521R1_FE_CONST(0x000001e5, 0x92be40c2, 0x9ee8dc4d, 0x6b84903b, 0x471cd9e4, 0xa1dc8403, 0xe2fed270, 0x6d3f1700, 0x48a9f6e9, 0x5c85a88c, 0x77e57e50, 0x1ae8aadb, 0xd9f03b7b, 0xdb99320d, 0x690438c4, 0x7bfec0b6, 0xc337179b),
         SECP521R1_FE_CONST(0x00000013, 0x1c07ad45, 0x2a863127, 0x3d3e05d6, 0x95e9ec1f, 0x5ec2e088, 0x76fa9364, 0x33e9350b, 0x5804bd73, 0xaae3b899, 0xda0abfe5, 0x3bf01022, 0x304adce1, 0xed0d8475, 0x9a81210f, 0x670d7780, 0x23fa0892)},
        {SECP521R1_FE_CONST(0x000001b5, 0xae02a7f9, 0x457634df, 0x2a7b8c06, 0xf672268a, 0xe82e39d2, 0xd33685a7, 0xaa4a8e2a, 0x34f0bd66, 0x68af36ca, 0x00839154, 0xe0d5e4bd, 0xb12c768a, 0x87a946e6, 0xe7ecfcf9, 0xb94accb1, 0x41038d0d),
         SECP521R1_FE_CONST(0x00000191, 0xd8bf9333, 0x48160b4e, 0x856633cd, 0x96d33a4f, 0x53440975, 0x3dc6d3a7, 0x14ed0d74, 0xd45bb5b7, 0x177d7eba, 0xe87d0057, 0x2c4c32ff, 0xf7fac2f6, 0x678654aa, 0x1eb00dcf, 0xc13f7123, 0xd8528509)},
        {SECP521R1_FE_CONST(0x00000105, 0xaf06dbbd, 0x9056be05, 0x487c5956, 0x87f3c1a9, 0xb113b848, 0x2e6abbad, 0x14a2b659, 0x6cdfc90d, 0xfb3599c1, 0xa92a9369, 0xaf15efc9, 0xef7e0bb7, 0xb78349aa, 0xe669cba3, 0x16887bd1, 0x0bedc3ce),
         SECP521R1_FE_CONST(0x00000178, 0x75e7d163, 0xb9926731, 0x481d089c, 0x3c62b4fe, 0xb90a6349, 0xfaee998f, 0x7f43b375, 0xd8728145, 0xb6a80fec, 0xd0b14c1b, 0xfaa3c90c, 0x9eadbbb9, 0xa0fb518c, 0x98029b62, 0x8d7ee4f5, 0xcb240670)},
        {SECP521R1_FE_CONST(0x000000bd, 0xe011acf9, 0x7bf0f99a, 0x7c89387d, 0x27eb40e7, 0x9dc9520e, 0xaa1b3693, 0x00f82f27, 0xceec363e, 0xb2d96974, 0xed8df6dd, 0x9b434f79, 0x39502462, 0x6200f4f6, 0x61feed9b, 0x458a3239, 0x6e24ef11),
         SECP521R1_FE_CONST(0x00000039, 0x1068f93e, 0x37f29bfb, 0x45c01853, 0xfeeab720, 0x9eb27b0e, 0x3dfd7315, 0xa36cf3ea, 0x532e61c0, 0xaa609784, 0xa383563b, 0x42db5d24, 0xb1389f79, 0xc4a6bc3b, 0x7d6a3df1, 0x55866288, 0xac5afab0)},
        {SECP521R1_FE_CONST(0x0000011c, 0x8ffd191e, 0x2bf0235f, 0x5024c719, 0x3990ae46, 0x8782237e, 0x59fa1c02, 0x5abc100e, 0xa8bde3da, 0x70f40c3f, 0x6880de93, 0xa3ca3a07, 0x2d860570, 0x5676b90b, 0xf8313c7a, 0x5ad7950f, 0x17534bac),
         SECP521R1_FE_CONST(0x0000005c, 0x9ad79bf8, 0xcf344d7e, 0x9e1631b4, 0x71cc19ad, 0xdc1fbb2c, 0x0b96e0cf, 0x71cc9ce2, 0x92534513, 0x8de5731a, 0xc9ba1d54, 0x5fe7a14e, 0xfce66f50, 0x0f182078, 0xdc29de03, 0x658d5633, 0xada873c9)},
        {SECP521R1_FE_CONST(0x0000008c, 0x2f36415c, 0x2c75265c, 0x9aad3378, 0xc64d4760, 0x70d8933b, 0x927b1d8a, 0x50b9eeb6, 0x9b46dd09, 0x17fa9099, 0xf8b5427c, 0x123a4440, 0x9449e444, 0xd00e1811, 0x8278e8ec, 0x697b2078, 0x4f89d8d9),
         SECP521R1_FE_CONST(0x00000193, 0x9a7892c8, 0x3234dd4b, 0x2404ccf3, 0xc626c433, 0x7b6e77f4, 0x8c33a06c, 0x9d12f348, 0xd55821af, 0x72e8ac61, 0xe9f579c8, 0xc7402eda, 0x8e1b54ca, 0x8c2f18ff, 0xc9b97115, 0x4297a2d1, 0xa6e6f8ef)},
        {SECP521R1_FE_CONST(0x00000052, 0x06b10d2e, 0x20b930a7, 0x615a70b9, 0xb33e3ce0, 0x6e019497, 0x0a4c10e9, 0x3230608e, 0xd1c8baaf, 0x21c15b71, 0x6801fe0c, 0xae8ef4bb, 0xac42d36d, 0x7fe18eb7, 0xee657da3, 0xf054f557, 0x6b3d3b68),
         SECP521R1_FE_CONST(0x00000199, 0x850645cc, 0xd0cbd25c, 0x85269a5c, 0xf03cab95, 0xf55a3120, 0x6587e6f3, 0xf20ed940, 0xfa6a8236, 0x911143ab, 0x97567a75, 0xf9999f5c, 0x6b90d9b9, 0x837ae7df, 0xd6b7cb94, 0x76ad3824, 0xb08d8b9d)},
        {SECP521R1_FE_CONST(0x00000100, 0x66f90286, 0xc75cb39a, 0xedb2a5f8, 0xf0d72086, 0xf1b0950c, 0xe4d5ec18, 0xbc027083, 0x0e427b80, 0x1c30823c, 0xad243138, 0xeda72124, 0x5df5a75e, 0x445584d8, 0x0eb5674c, 0xbfbe6671, 0x68133e35),
         SECP521R1_FE_CONST(0x00000017, 0x486c1c14, 0x4ad1621e, 0x0abf72f4, 0x4e9bb0ef, 0xcfe39e02, 0x0b4b3725, 0x346de4f8, 0xf61d6778, 0x526e1e1e, 0x56c5fa41, 0x0f639f74, 0x13d9eb90, 0x1ffea070, 0xd082295b, 0xa2eb7f81, 0x19737cfc)},
        {SECP521R1_FE_CONST(0x00000125, 0x48fa0175, 0x1ecf1fe7, 0xdac6cec3, 0xc1203786, 0x9c349a38, 0x5da3e79c, 0x6aa374cf, 0x05ce7a68, 0xbba76419, 0xdfaa2116, 0x78011184, 0x0fb8494e, 0x5e221f64, 0xef76f041, 0xb058f0a4, 0x0dcc2624),
         SECP521R1_FE_CONST(0x000001b1, 0x8e0f8a4a, 0x75fb4e7e, 0x054c47b9, 0x1d9640bd, 0xfe25de08, 0xb03787b0, 0xc7387621, 0x9318014f, 0xea15b4cc, 0xa3b93d85, 0xfff6ba29, 0x38c7ba9d, 0x82b30062, 0xbb94efe7, 0xe7982413, 0xd5efdf28)},
        {SECP521R1_FE_CONST(0x0000007c, 0x4a46934c, 0x26917821, 0x8095c35f, 0xd274a766, 0x0b7ed2d1, 0xb4059c05, 0xd7b6dfdf, 0x8a495752, 0x7552b075, 0x3ed0d278, 0x8627ecaf, 0x8028c54d, 0x94e0aca4, 0x9969fd61, 0xc2401815, 0x4a607b5c),
         SECP521R1_FE_CONST(0x00000126, 0x73b7f77d, 0xdbd9fefa, 0xbab605d9, 0x27d14550, 0x6020549b, 0x71696bb5, 0xbcd9f022, 0x7f337fa1, 0x6aa543f1, 0xb52f6449, 0x5fcb156e, 0x3585dd9c, 0xc98c0b3a, 0xfb758718, 0x515a5ee2, 0x1d96c3d8)},
        {SECP521R1_FE_CONST(0x000000e0, 0x1c68d971, 0x50ff7c70, 0x342ad4d2, 0xa155c347, 0xba03a6f0, 0x4e88b0e7, 0xb814d113, 0x15914ac1, 0x6f32bfa9, 0x5503bd35, 0x093034f6, 0x1d41aca4, 0x3f1f6734, 0x70de5092, 0x40fb2f6b, 0x8e3c7d2a),
         SECP521R1_FE_CONST(0x00000026, 0x6d11c192, 0x6673b4f5, 0xae8409dc, 0x03fe1582, 0xad0e997f, 0xaeef5e53, 0x580b5568, 0xef52c355, 0xde6901b7, 0x5d7840c5, 0x2e6cbc23, 0xf2e6214e, 0xb7e673cc, 0x08b2d57e, 0x62d9809d, 0xdfc5403a)},
        {SECP521R1_FE_CONST(0x00000182, 0x81e720b5, 0x154abb64, 0x234fd4e4, 0x1acfadea, 0x513597c8, 0x1bbbd5ac, 0xbfbeabad, 0x79c2abfc, 0xf5cb0599, 0x728700a8, 0x4a11d3d5, 0x675c1a11, 0x6b9fb764, 0x5db5e74f, 0x45775b61, 0xaea44098),
         SECP521R1_FE_CONST(0x000001d4, 0xaf5b8474, 0x64d4306c, 0x1911f491, 0xd8f78eca, 0xff47876d, 0xba4324ca, 0xcb1178ac, 0x4186c67b, 0x5d74c5c1, 0x03af965b, 0xcc153e7b, 0xb3eec3c9, 0x4ab2ef8b, 0xdeabb43c, 0x7af3d54a, 0x50dad70f)},
        {SECP521R1_FE_CONST(0x000000de, 0x1d642775, 0x7f6b159c, 0x4b841599, 0x4a34b9be, 0x145a9df4, 0xd6b69f00, 0x69d0f420, 0x3c29c30a, 0x65d3792a, 0xc16f4cbf, 0x8f13a67f, 0xc3f36cc7, 0x7ab8951e, 0xc4996c83, 0x140b5bf2, 0xc9619ab2),
         SECP521R1_FE_CONST(0x000000da, 0xde11622f, 0x1d4fc573, 0xc0d95ad3, 0x56f120b9, 0x3ac445f7, 0x57757cc9, 0x47647913, 0x5acea624, 0x117996a6, 0xa1bb7069, 0xa47af917, 0x8195056a, 0x2fe4ef7e, 0xeb9f71fa, 0x8b4f3c46, 0x955d8de5)},
        {SECP521R1_FE_CONST(0x000001ac, 0x6a2019ad, 0xa5257ba7, 0xdfab2ffb, 0xedaab437, 0x3eb5e33f, 0x2ab297b7, 0x7d915cbd, 0xc7e08ca6, 0x66d4672a, 0x9865be5f, 0x57978c1d, 0x3ab343b9, 0x221fd19e, 0x78d8b6eb, 0x1d9637fd, 0x351a6ded),
         SECP521R1_FE_CONST(0x000000fb, 0x0bb3d3eb, 0x6b71a4c7, 0xca3480a1, 0xf50a7903, 0x1ade60f1, 0x3e89fd8b, 0xfe67e79e, 0x714f545a, 0x4077c61f, 0x8c4ac517, 0x87699747, 0x8aec82cd, 0x8a3b2a1a, 0x5d96e993, 0xb529a81f, 0x47bb4d53)},
        {SECP521R1_FE_CONST(0x000000c7, 0x6471427a, 0x5d3d1b4a, 0xcd863f84, 0xebee50c4, 0x009a1f7f, 0x8b4e0ee6, 0xa3a1e345, 0x5cba91f8, 0xe844a927, 0x0cbcf1d1, 0xfe5fbcb9, 0x9074eedd, 0xc4a18eb9, 0x79511046, 0x8497f894, 0xa2d196ef),
         SECP521R1_FE_CONST(0x000001e6, 0x9ec38a3f, 0xe5681f6a, 0x96cd30fc, 0x9d31c7ca, 0x01fb1d17, 0xe2e6cce1, 0xfb6b1402, 0xc66c313b, 0x046d379a, 0x53c3bf7c, 0xe181603a, 0x441f79b2, 0x5b7838bc, 0xf82a0365, 0x39822f29, 0xe4b34f0a)}
    };
    int i, j, var, testrand;
    unsigned char b66[66];
    secp521r1_fe x;
    memset(b66, 0, sizeof(b66));
    /* Test fixed test cases, both ways. */
    for (i = 0; (size_t)i < ARRAY_SIZE(fe_cases); ++i) {
        for (var = 0; var <= 1; ++var) {
            secp521r1_test_fe_inverse(&x, &fe_cases[i][0], var);
            CHECK(secp521r1_test_fe_equal(&x, &fe_cases[i][1]));
            secp521r1_test_fe_inverse(&x, &fe_cases[i][1], var);
            CHECK(secp521r1_test_fe_equal(&x, &fe_cases[i][0]));
        }
    }
    /* Test inputs 0..999 and their respective negations. */
    for (i = 0; i < 1000; ++i) {
        b66[65] = i & 0xff;
        b66[64] = (i >> 8) & 0xff;
        secp521r1_fe_set_b66_mod(&x, b66);
        for (var = 0; var <= 1; ++var) {
            secp521r1_test_fe_inverse(NULL, &x, var);
        }
        secp521r1_fe_negate(&x, &x, 1);
        for (var = 0; var <= 1; ++var) {
            secp521r1_test_fe_inverse(NULL, &x, var);
        }
    }
    /* Test 128*count full-width random inputs; half with sparse/dense bit patterns. */
    for (testrand = 0; testrand <= 1; ++testrand) {
        for (i = 0; i < 64 * COUNT; ++i) {
            if (testrand) {
                testrand_bytes_test(b66, sizeof(b66));
            } else {
                for (j = 0; j < (int)sizeof(b66); ++j) {
                    b66[j] = testrand_bits(8);
                }
            }
            secp521r1_fe_set_b66_mod(&x, b66);
            for (var = 0; var <= 1; ++var) {
                secp521r1_test_fe_inverse(NULL, &x, var);
            }
        }
    }
}

/* --- Test registry --- */
static const struct tf_test_entry tests_secp521r1[] = {
    /* Field tests */
    CASE(secp521r1_fe_half),
    CASE(secp521r1_field_misc),
    CASE(secp521r1_fe_equal_magnitude_boundaries),
    CASE(secp521r1_field_convert),
    CASE(secp521r1_field_b66_overflow),
    CASE(secp521r1_fe_mul),
    CASE(secp521r1_fe_sqr),
    CASE(secp521r1_fe_sqrn),
    CASE(secp521r1_fe_sqrt),
    CASE(secp521r1_fe_cmov),
    CASE(secp521r1_fe_storage_cmov),
    CASE(secp521r1_fe_modinv),
    CASE(secp521r1_fe_inverse),
};

#endif /* SECP256K1_MODULE_SECP521R1_TESTS_H */
