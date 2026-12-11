/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP521R1_TESTUTIL_H
#define SECP521R1_TESTUTIL_H

#include "field.h"
#include "group.h"
#include "scalar.h"
#include "../testrand.h"
#include "../util.h"

static void secp521r1_testutil_random_fe(secp521r1_fe *x) {
    unsigned char bin[66];
    do {
        bin[0] = testrand_bits(1);
        bin[1] = testrand_bits(8);
        testrand256(bin + 2);
        testrand256(bin + 34);
        if (secp521r1_fe_set_b66_limit(x, bin)) {
            return;
        }
    } while(1);
}

static void secp521r1_testutil_random_fe_non_zero(secp521r1_fe *nz) {
    do {
        secp521r1_testutil_random_fe(nz);
    } while (secp521r1_fe_is_zero(nz));
}

static void secp521r1_testutil_random_fe_magnitude(secp521r1_fe *fe, int m) {
    secp521r1_fe zero;
    int n = testrand_int(m + 1);
    secp521r1_fe_normalize(fe);
    if (n == 0) {
        return;
    }
    secp521r1_fe_set_int(&zero, 0);
    secp521r1_fe_negate(&zero, &zero, 0);
    secp521r1_fe_mul_int_unchecked(&zero, n - 1);
    secp521r1_fe_add(fe, &zero);
#ifdef VERIFY
    CHECK(fe->magnitude == n);
#endif
}

static void secp521r1_testutil_random_fe_test(secp521r1_fe *x) {
    unsigned char bin[66];
    do {
        testrand_bytes_test(bin, sizeof(bin));
        bin[0] &= 1;
        if (secp521r1_fe_set_b66_limit(x, bin)) {
            return;
        }
    } while(1);
}

static void secp521r1_testutil_random_fe_non_zero_test(secp521r1_fe *fe) {
    do {
        secp521r1_testutil_random_fe_test(fe);
    } while(secp521r1_fe_is_zero(fe));
}

static void secp521r1_testutil_random_ge_x_magnitude(secp521r1_ge *ge) {
    secp521r1_testutil_random_fe_magnitude(&ge->x, SECP521R1_GE_X_MAGNITUDE_MAX);
}

static void secp521r1_testutil_random_ge_y_magnitude(secp521r1_ge *ge) {
    secp521r1_testutil_random_fe_magnitude(&ge->y, SECP521R1_GE_Y_MAGNITUDE_MAX);
}

static void secp521r1_testutil_random_gej_x_magnitude(secp521r1_gej *gej) {
    secp521r1_testutil_random_fe_magnitude(&gej->x, SECP521R1_GEJ_X_MAGNITUDE_MAX);
}

static void secp521r1_testutil_random_gej_y_magnitude(secp521r1_gej *gej) {
    secp521r1_testutil_random_fe_magnitude(&gej->y, SECP521R1_GEJ_Y_MAGNITUDE_MAX);
}

static void secp521r1_testutil_random_gej_z_magnitude(secp521r1_gej *gej) {
    secp521r1_testutil_random_fe_magnitude(&gej->z, SECP521R1_GEJ_Z_MAGNITUDE_MAX);
}

static void secp521r1_testutil_random_ge_test(secp521r1_ge *ge) {
    secp521r1_fe fe;
    do {
        secp521r1_testutil_random_fe_test(&fe);
        if (secp521r1_ge_set_xo_var(ge, &fe, testrand_bits(1))) {
            secp521r1_fe_normalize(&ge->y);
            break;
        }
    } while(1);
}

static void secp521r1_testutil_random_ge_jacobian_test(secp521r1_gej *gej, const secp521r1_ge *ge) {
    secp521r1_fe z;
    secp521r1_testutil_random_fe_non_zero_test(&z);
    secp521r1_gej_set_ge(gej, ge);
    secp521r1_gej_rescale(gej, &z);
}

static void secp521r1_testutil_random_gej_test(secp521r1_gej *gej) {
    secp521r1_ge ge;
    secp521r1_testutil_random_ge_test(&ge);
    secp521r1_testutil_random_ge_jacobian_test(gej, &ge);
}

/* group order of the P-521 curve in 66-byte big endian representation */
static const unsigned char secp521r1_group_order_bytes[66] = {
    0x01, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xfa, 0x51, 0x86, 0x87, 0x83, 0xbf, 0x2f,
    0x96, 0x6b, 0x7f, 0xcc, 0x01, 0x48, 0xf7, 0x09,
    0xa5, 0xd0, 0x3b, 0xb5, 0xc9, 0xb8, 0x89, 0x9c,
    0x47, 0xae, 0xbb, 0x6f, 0xb7, 0x1e, 0x91, 0x38,
    0x64, 0x09
};

static void secp521r1_testutil_random_scalar_order_test(secp521r1_scalar *num) {
    do {
        unsigned char b66[66];
        int overflow = 0;
        testrand_bytes_test(b66, sizeof(b66));
        b66[0] &= 1;
        secp521r1_scalar_set_b66(num, b66, &overflow);
        if (overflow || secp521r1_scalar_is_zero(num)) {
            continue;
        }
        break;
    } while(1);
}

static void secp521r1_testutil_random_scalar_order(secp521r1_scalar *num) {
    do {
        unsigned char b66[66];
        int overflow = 0;
        b66[0] = testrand_bits(1);
        b66[1] = testrand_bits(8);
        testrand256(b66 + 2);
        testrand256(b66 + 34);
        secp521r1_scalar_set_b66(num, b66, &overflow);
        if (overflow || secp521r1_scalar_is_zero(num)) {
            continue;
        }
        break;
    } while(1);
}

static void secp521r1_testutil_random_scalar_order_b66(unsigned char *b66) {
    secp521r1_scalar num;
    secp521r1_testutil_random_scalar_order(&num);
    secp521r1_scalar_get_b66(b66, &num);
}

#endif /* SECP521R1_TESTUTIL_H */
