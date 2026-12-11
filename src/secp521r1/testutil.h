/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP521R1_TESTUTIL_H
#define SECP521R1_TESTUTIL_H

#include "field.h"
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

#endif /* SECP521R1_TESTUTIL_H */
