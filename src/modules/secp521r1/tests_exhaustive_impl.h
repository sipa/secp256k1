/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_MODULE_SECP521R1_TESTS_EXHAUSTIVE_H
#define SECP256K1_MODULE_SECP521R1_TESTS_EXHAUSTIVE_H

#include "../../../include/secp256k1_secp521r1.h"
#include "main_impl.h"
#include "../../secp521r1/ecmult_compute_table_impl.h"
#include "../../secp521r1/ecmult_gen_compute_table_impl.h"

/* Recreate the secp521r1 ecmult{,_gen} tables using the right generator (as selected via
 * EXHAUSTIVE_TEST_ORDER). This needs to happen before a context is created. */
static void secp521r1_test_exhaustive_compute_tables(void) {
    secp521r1_ecmult_gen_compute_table(&secp521r1_ecmult_gen_prec_table[0][0], &secp521r1_ge_const_g, SECP521R1_COMB_BLOCKS, SECP521R1_COMB_TEETH, SECP521R1_COMB_SPACING);
    secp521r1_ecmult_compute_two_tables(secp521r1_pre_g, secp521r1_pre_g_261, SECP521R1_WINDOW_G, &secp521r1_ge_const_g);
}

static void secp521r1_test_exhaustive_addition(const secp521r1_ge *group, const secp521r1_gej *groupj) {
    int i, j;
    uint64_t iter = 0;

    /* Sanity-check (and check infinity functions) */
    CHECK(secp521r1_ge_is_infinity(&group[0]));
    CHECK(secp521r1_gej_is_infinity(&groupj[0]));
    for (i = 1; i < EXHAUSTIVE_TEST_ORDER; i++) {
        CHECK(!secp521r1_ge_is_infinity(&group[i]));
        CHECK(!secp521r1_gej_is_infinity(&groupj[i]));
    }

    /* Check all addition formulae */
    for (j = 0; j < EXHAUSTIVE_TEST_ORDER; j++) {
        if (skip_section(&iter)) continue;
        for (i = 0; i < EXHAUSTIVE_TEST_ORDER; i++) {
            secp521r1_gej tmp;
            /* add_var */
            secp521r1_gej_add_var(&tmp, &groupj[i], &groupj[j], NULL);
            CHECK(secp521r1_gej_eq_ge_var(&tmp, &group[(i + j) % EXHAUSTIVE_TEST_ORDER]));
            /* add_ge */
            if (j > 0) {
                secp521r1_gej_add_ge(&tmp, &groupj[i], &group[j]);
                CHECK(secp521r1_gej_eq_ge_var(&tmp, &group[(i + j) % EXHAUSTIVE_TEST_ORDER]));
            }
            /* add_ge_var */
            secp521r1_gej_add_ge_var(&tmp, &groupj[i], &group[j], NULL);
            CHECK(secp521r1_gej_eq_ge_var(&tmp, &group[(i + j) % EXHAUSTIVE_TEST_ORDER]));
        }
    }

    /* Check doubling */
    for (i = 0; i < EXHAUSTIVE_TEST_ORDER; i++) {
        secp521r1_gej tmp;
        secp521r1_gej_double(&tmp, &groupj[i]);
        CHECK(secp521r1_gej_eq_ge_var(&tmp, &group[(2 * i) % EXHAUSTIVE_TEST_ORDER]));
        secp521r1_gej_double_var(&tmp, &groupj[i], NULL);
        CHECK(secp521r1_gej_eq_ge_var(&tmp, &group[(2 * i) % EXHAUSTIVE_TEST_ORDER]));
    }

    /* Check negation */
    for (i = 1; i < EXHAUSTIVE_TEST_ORDER; i++) {
        secp521r1_ge tmp;
        secp521r1_gej tmpj;
        secp521r1_ge_neg(&tmp, &group[i]);
        CHECK(secp521r1_ge_eq_var(&tmp, &group[EXHAUSTIVE_TEST_ORDER - i]));
        secp521r1_gej_neg(&tmpj, &groupj[i]);
        CHECK(secp521r1_gej_eq_ge_var(&tmpj, &group[EXHAUSTIVE_TEST_ORDER - i]));
    }
}

/* Tables longer than the group order exercise infinities and additions of equal points. */
static void secp521r1_test_exhaustive_odd_multiples(const secp521r1_ge *group, const secp521r1_gej *groupj) {
    secp521r1_gej prej[2 * EXHAUSTIVE_TEST_ORDER];
    secp521r1_ge pre[2 * EXHAUSTIVE_TEST_ORDER];
    int i, j;

    for (i = 0; i < EXHAUSTIVE_TEST_ORDER; ++i) {
        secp521r1_ecmult_odd_multiples_table_gej(2 * EXHAUSTIVE_TEST_ORDER, prej, &groupj[i]);
        secp521r1_ge_set_all_gej_var(pre, prej, 2 * EXHAUSTIVE_TEST_ORDER);
        for (j = 0; j < 2 * EXHAUSTIVE_TEST_ORDER; ++j) {
            CHECK(secp521r1_ge_eq_var(&pre[j], &group[((2 * j + 1) * i) % EXHAUSTIVE_TEST_ORDER]));
        }
    }
}

static void secp521r1_test_exhaustive_ecmult(const secp521r1_ge *group, const secp521r1_gej *groupj) {
    int i, j, r_log;
    uint64_t iter = 0;
    for (r_log = 1; r_log < EXHAUSTIVE_TEST_ORDER; r_log++) {
        for (j = 0; j < EXHAUSTIVE_TEST_ORDER; j++) {
            if (skip_section(&iter)) continue;
            for (i = 0; i < EXHAUSTIVE_TEST_ORDER; i++) {
                secp521r1_gej tmp;
                secp521r1_scalar na, ng;
                secp521r1_scalar_set_int(&na, i);
                secp521r1_scalar_set_int(&ng, j);

                secp521r1_ecmult(&tmp, &groupj[r_log], &na, &ng);
                CHECK(secp521r1_gej_eq_ge_var(&tmp, &group[(i * r_log + j) % EXHAUSTIVE_TEST_ORDER]));
            }
        }
    }
}

static void secp521r1_test_exhaustive_keys(const secp256k1_context *ctx, const secp521r1_ge *group) {
    int i;

    for (i = 0; i <= EXHAUSTIVE_TEST_ORDER; i++) {
        /* The header byte of a secret key is 16 (its top bit, bit 520, is not set here). */
        unsigned char seckey[66] = {16};
        secp521r1_keypair keypair;

        secp256k1_write_be32(seckey + 62, i);
        /* Zero and the order are not valid secret keys. */
        if (i == 0 || i == EXHAUSTIVE_TEST_ORDER) {
            CHECK(!secp521r1_ec_seckey_verify(ctx, seckey));
            CHECK(!secp521r1_keypair_create(ctx, &keypair, seckey));
            continue;
        }
        CHECK(secp521r1_ec_seckey_verify(ctx, seckey));
        CHECK(secp521r1_keypair_create(ctx, &keypair, seckey));
    }

    /* The curve has many more points than the group has elements. Points outside of the
     * group are not valid public keys. Try the first points with a small X coordinate that
     * are outside of the group. */
    {
        int not_in_group = 0;
        for (i = 0; i < 256 && not_in_group < 4; i++) {
            unsigned char buf[66] = {0};
            secp521r1_pubkey pubkey;
            secp521r1_fe x;
            secp521r1_ge ge;
            int j, in_group = 0;

            buf[65] = i;
            CHECK(secp521r1_fe_set_b66_limit(&x, buf));
            for (j = 1; j < EXHAUSTIVE_TEST_ORDER; j++) {
                in_group |= secp521r1_fe_equal(&x, &group[j].x);
            }
            if (in_group || !secp521r1_ge_set_xo_var(&ge, &x, 0)) {
                continue;
            }
            not_in_group++;
            /* Neither of the two points with this X coordinate is a public key. */
            buf[0] = 8;
            CHECK(secp521r1_ec_pubkey_parse(ctx, &pubkey, buf) == 0);
            buf[0] = 10;
            CHECK(secp521r1_ec_pubkey_parse(ctx, &pubkey, buf) == 0);
        }
        CHECK(not_in_group > 0);
    }
}

static void secp521r1_test_exhaustive_keypairs(const secp256k1_context *ctx, const secp521r1_ge *group) {
    secp521r1_keypair keypair[EXHAUSTIVE_TEST_ORDER - 1];
    secp521r1_pubkey pubkey[EXHAUSTIVE_TEST_ORDER - 1];
    unsigned char pubkey_bytes[EXHAUSTIVE_TEST_ORDER - 1][66];
    int i;

    for (i = 1; i < EXHAUSTIVE_TEST_ORDER; i++) {
        secp521r1_fe fe;
        secp521r1_scalar scalar_i;
        unsigned char buf[66], buf2[66];

        /* The serialization of the secret key i: the header byte 16, and i in 65 bytes. */
        secp521r1_scalar_set_int(&scalar_i, i);
        secp521r1_scalar_get_b66(buf, &scalar_i);
        CHECK(buf[0] == 0);
        buf[0] = 16;

        /* Construct the keypair. */
        CHECK(secp521r1_keypair_create(ctx, &keypair[i - 1], buf));

        /* The keypair holds the secret key. */
        CHECK(secp521r1_keypair_sec(ctx, buf2, &keypair[i - 1]));
        CHECK(memcmp(buf, buf2, 66) == 0);

        /* Construct serialized pubkey from keypair. */
        CHECK(secp521r1_keypair_pub(ctx, &pubkey[i - 1], &keypair[i - 1]));
        CHECK(secp521r1_ec_pubkey_serialize(ctx, pubkey_bytes[i - 1], &pubkey[i - 1]));

        /* Parse the pubkey back and verify it matches the previously serialized value. */
        CHECK(secp521r1_ec_pubkey_parse(ctx, &pubkey[i - 1], pubkey_bytes[i - 1]));
        CHECK(secp521r1_ec_pubkey_serialize(ctx, buf, &pubkey[i - 1]));
        CHECK(memcmp(pubkey_bytes[i - 1], buf, 66) == 0);

        /* Compare the X coordinate in the pubkey bytes against the precomputed group. */
        CHECK((buf[0] & 0xfc) == 8);
        buf[0] &= 1;
        secp521r1_fe_set_b66_mod(&fe, buf);
        CHECK(secp521r1_fe_equal(&fe, &group[i].x));

        /* A header byte that is not in the range [8, 11] is not the one of a public key. */
        {
            int h;
            for (h = 0; h < 256; h++) {
                if ((h & 0xfc) != 8) {
                    secp521r1_pubkey pk;
                    memcpy(buf2, pubkey_bytes[i - 1], 66);
                    buf2[0] = h;
                    CHECK(!secp521r1_ec_pubkey_parse(ctx, &pk, buf2));
                }
            }
        }

        /* Check the parity bit against the precomputed group. */
        fe = group[i].y;
        secp521r1_fe_normalize_var(&fe);
        CHECK(secp521r1_fe_is_odd(&fe) == ((pubkey_bytes[i - 1][0] >> 1) & 1));

        /* Verify that the higher half is identical to the lower half mirrored, except for
         * the parity bit. */
        if (i > EXHAUSTIVE_TEST_ORDER / 2) {
            memcpy(buf, pubkey_bytes[EXHAUSTIVE_TEST_ORDER - i - 1], 66);
            buf[0] ^= 2;
            CHECK(memcmp(pubkey_bytes[i - 1], buf, 66) == 0);
        }
    }
}

/* Values that are not the encoding of a group element: X coordinates that no group element
 * has, with or without the bit for an odd Y coordinate, and values that are not the encoding
 * of a point at all. */
static const unsigned char secp521r1_test_invalid_point_bytes[][66] = {
    /* X coordinate 0 */
    {
        8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0
    },
    /* X coordinate 2 */
    {
        8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 2
    },
    /* X coordinate order */
    {
        8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        ((EXHAUSTIVE_TEST_ORDER + 0UL) >> 24) & 0xFF,
        ((EXHAUSTIVE_TEST_ORDER + 0UL) >> 16) & 0xFF,
        ((EXHAUSTIVE_TEST_ORDER + 0UL) >> 8) & 0xFF,
        (EXHAUSTIVE_TEST_ORDER + 0UL) & 0xFF
    },
    /* X coordinate order + 1 */
    {
        8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        ((EXHAUSTIVE_TEST_ORDER + 1UL) >> 24) & 0xFF,
        ((EXHAUSTIVE_TEST_ORDER + 1UL) >> 16) & 0xFF,
        ((EXHAUSTIVE_TEST_ORDER + 1UL) >> 8) & 0xFF,
        (EXHAUSTIVE_TEST_ORDER + 1UL) & 0xFF
    },
    /* X coordinate field size */
    {
        0x09, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
        0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
        0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
        0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
        0xFF, 0xFF
    },
    /* X coordinate field size, odd Y */
    {
        0x0B, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
        0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
        0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
        0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
        0xFF, 0xFF
    },
    /* X coordinate 0, odd Y */
    {
        10, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0
    },
    /* X coordinate 2, odd Y */
    {
        10, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 2
    },
    /* X coordinate 0 with bit 2 of the header byte, which is the top bit of a scalar */
    {
        12, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0
    },
    /* X coordinate 0 with bit 5 of the header byte */
    {
        40, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0
    },
    /* 66 zero bytes: bit 3 of the header byte, which says that this is a point, is not set */
    {
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0
    },
    /* 66 bytes 0xFF */
    {
        0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
        0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
        0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
        0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
        0xFF, 0xFF
    }
};


#define SECP521R1_TEST_NUM_INVALID_POINTS (ARRAY_SIZE(secp521r1_test_invalid_point_bytes))

static void secp521r1_test_exhaustive_schnorrsig_verify(const secp256k1_context *ctx, const secp521r1_pubkey* pubkeys, unsigned char (*pubkey_bytes)[66]) {
    int d;
    uint64_t iter = 0;
    /* Iterate over the possible public keys to verify against (through their corresponding DL d). */
    for (d = 1; d < EXHAUSTIVE_TEST_ORDER; ++d) {
        unsigned k;
        unsigned char pk66[66];
        memcpy(pk66, pubkey_bytes[d - 1], 66);
        /* Iterate over the possible valid first 66 bytes in the signature, through their corresponding DL k.
           Values from EXHAUSTIVE_TEST_ORDER on refer to the entries in secp521r1_test_invalid_point_bytes.
           Those are not the encoding of a group element, so no signature that starts with them is valid. */
        for (k = 1; k < EXHAUSTIVE_TEST_ORDER + SECP521R1_TEST_NUM_INVALID_POINTS; ++k) {
            unsigned char sig[131];
            unsigned char r66[66];
            int actual_k = -1;
            int e_done[EXHAUSTIVE_TEST_ORDER] = {0};
            int e_count_done = 0;
            if (skip_section(&iter)) continue;
            if (k < EXHAUSTIVE_TEST_ORDER) {
                memcpy(r66, pubkey_bytes[k - 1], 66);
                actual_k = k;
            } else {
                memcpy(r66, secp521r1_test_invalid_point_bytes[k - EXHAUSTIVE_TEST_ORDER], 66);
            }
            /* Randomly generate messages until all challenges have been hit. */
            while (e_count_done < EXHAUSTIVE_TEST_ORDER) {
                secp521r1_scalar e;
                unsigned char msg32[32];
                testrand256(msg32);
                secp521r1_schnorrsig_challenge(&ctx->hash_ctx, &e, r66, msg32, sizeof(msg32), pk66);
                /* Only do work if we hit a challenge we haven't tried before. */
                if (!e_done[e]) {
                    /* Iterate over the possible valid s values in the signature.
                       0..order=that s value; order+1=random bytes */
                    int count_valid = 0;
                    unsigned int s;
                    for (s = 0; s <= EXHAUSTIVE_TEST_ORDER + 1; ++s) {
                        int expect_valid, valid;
                        /* The header byte of a signature is the one of its point, with bit 4
                         * set, and with the top bit of s in bit 2. */
                        memcpy(sig, r66, 66);
                        sig[0] |= 16;
                        if (s <= EXHAUSTIVE_TEST_ORDER) {
                            memset(sig + 66, 0, 65);
                            secp256k1_write_be32(sig + 127, s);
                            expect_valid = actual_k != -1 && s != EXHAUSTIVE_TEST_ORDER &&
                                           (s == (actual_k + d * e) % EXHAUSTIVE_TEST_ORDER);
                        } else {
                            /* A random s, including its top bit, which is stored in the header byte. */
                            testrand_bytes_test(sig + 66, 65);
                            sig[0] ^= testrand_bits(1) << 2;
                            expect_valid = 0;
                        }
                        valid = secp521r1_schnorrsig_verify(ctx, sig, msg32, sizeof(msg32), &pubkeys[d - 1]);
                        CHECK(valid == expect_valid);
                        count_valid += valid;
                        if (valid) {
                            /* A valid signature is not valid with another header byte: without
                             * the bits that say that there is a point and a scalar, or with any
                             * of the three unused bits. */
                            static const unsigned char flip[5] = {8, 16, 32, 64, 128};
                            int j;
                            for (j = 0; j < 5; j++) {
                                sig[0] ^= flip[j];
                                CHECK(!secp521r1_schnorrsig_verify(ctx, sig, msg32, sizeof(msg32), &pubkeys[d - 1]));
                                sig[0] ^= flip[j];
                            }
                        }
                    }
                    /* Exactly one s value must verify, unless R is illegal. */
                    CHECK(count_valid == (actual_k != -1));
                    /* Don't retry other messages that result in the same challenge. */
                    e_done[e] = 1;
                    ++e_count_done;
                }
            }
        }
    }
}

static void secp521r1_test_exhaustive_schnorrsig_sign(const secp256k1_context *ctx, unsigned char (*pubkey_bytes)[66], const secp521r1_pubkey* pubkeys, const secp521r1_keypair* keypairs) {
    int d, k;
    uint64_t iter = 0;

    /* Loop over keys. */
    for (d = 1; d < EXHAUSTIVE_TEST_ORDER; ++d) {
        secp521r1_scalar d_s;
        unsigned char msg32[32];
        unsigned char sig[131];

        secp521r1_scalar_set_int(&d_s, d);
        /* Loop over nonces. */
        for (k = 1; k < EXHAUSTIVE_TEST_ORDER; ++k) {
            int e_done[EXHAUSTIVE_TEST_ORDER] = {0};
            int e_count_done = 0;
            secp521r1_scalar k_s;
            if (skip_section(&iter)) continue;
            secp521r1_scalar_set_int(&k_s, k);
            /* Generate random messages until all challenges have been tried. */
            while (e_count_done < EXHAUSTIVE_TEST_ORDER) {
                secp521r1_scalar e;
                testrand256(msg32);
                secp521r1_schnorrsig_challenge(&ctx->hash_ctx, &e, pubkey_bytes[k - 1], msg32, sizeof(msg32), pubkey_bytes[d - 1]);
                /* Only do work if we hit a challenge we haven't tried before. */
                if (!e_done[e]) {
                    secp521r1_scalar expected_s = (k + e * d) % EXHAUSTIVE_TEST_ORDER;
                    unsigned char expected_s_bytes[66];
                    secp521r1_scalar_get_b66(expected_s_bytes, &expected_s);
                    /* Construct a signature with the specified nonce. */
                    secp521r1_schnorrsig_sign_inner(ctx, sig, msg32, sizeof(msg32), &d_s, pubkey_bytes[d - 1], &k_s);
                    /* The first 66 bytes must match the encoding of the group element for the
                     * specified k, with bit 4 of the header byte set (as s is less than 2^520,
                     * its top bit does not affect them). */
                    CHECK(sig[0] == pubkey_bytes[k - 1][0] + 16);
                    CHECK(memcmp(sig + 1, pubkey_bytes[k - 1] + 1, 65) == 0);
                    /* The last 65 bytes must match the expected s value. */
                    CHECK(memcmp(sig + 66, expected_s_bytes + 1, 65) == 0);
                    CHECK(secp521r1_schnorrsig_verify(ctx, sig, msg32, sizeof(msg32), &pubkeys[d - 1]));
                    /* Don't retry other messages that result in the same challenge. */
                    e_done[e] = 1;
                    ++e_count_done;
                }
            }
        }
        /* Signing with a derived nonce fails unless that nonce, a 521-bit number, is not zero
         * and below the order. Unlike for the real group, where it practically always is, here
         * it practically never is: this tests that a failure leaves an all-zero signature. */
        testrand256(msg32);
        if (secp521r1_schnorrsig_sign(ctx, sig, msg32, sizeof(msg32), &keypairs[d - 1], NULL)) {
            CHECK(secp521r1_schnorrsig_verify(ctx, sig, msg32, sizeof(msg32), &pubkeys[d - 1]));
        } else {
            CHECK(secp256k1_is_zero_array(sig, sizeof(sig)));
        }
    }
}

static void secp521r1_test_exhaustive_schnorrsig(const secp256k1_context *ctx) {
    secp521r1_keypair keypair[EXHAUSTIVE_TEST_ORDER - 1];
    secp521r1_pubkey pubkey[EXHAUSTIVE_TEST_ORDER - 1];
    unsigned char pubkey_bytes[EXHAUSTIVE_TEST_ORDER - 1][66];
    unsigned i;

    /* Verify that all secp521r1_test_invalid_point_bytes are actually invalid. */
    for (i = 0; i < SECP521R1_TEST_NUM_INVALID_POINTS; ++i) {
        secp521r1_pubkey pk;
        CHECK(!secp521r1_ec_pubkey_parse(ctx, &pk, secp521r1_test_invalid_point_bytes[i]));
    }

    /* Construct keypairs and pubkeys for the entire group. */
    for (i = 1; i < EXHAUSTIVE_TEST_ORDER; ++i) {
        secp521r1_scalar scalar_i;
        unsigned char buf[66];
        secp521r1_scalar_set_int(&scalar_i, i);
        secp521r1_scalar_get_b66(buf, &scalar_i);
        buf[0] = 16;
        CHECK(secp521r1_keypair_create(ctx, &keypair[i - 1], buf));
        CHECK(secp521r1_keypair_pub(ctx, &pubkey[i - 1], &keypair[i - 1]));
        CHECK(secp521r1_ec_pubkey_serialize(ctx, pubkey_bytes[i - 1], &pubkey[i - 1]));
    }

    secp521r1_test_exhaustive_schnorrsig_sign(ctx, pubkey_bytes, pubkey, keypair);
    secp521r1_test_exhaustive_schnorrsig_verify(ctx, pubkey, pubkey_bytes);
}

/* Run all exhaustive tests for the secp521r1 module. As for secp256k1, the Jacobian
 * coordinates of the group elements are randomized, unless last is set. */
static void secp521r1_test_exhaustive(const secp256k1_context *ctx, int last) {
    secp521r1_gej groupj[EXHAUSTIVE_TEST_ORDER];
    secp521r1_ge group[EXHAUSTIVE_TEST_ORDER];
    int i;

    /* Generate the entire group */
    secp521r1_gej_set_infinity(&groupj[0]);
    secp521r1_ge_set_gej(&group[0], &groupj[0]);
    for (i = 1; i < EXHAUSTIVE_TEST_ORDER; i++) {
        secp521r1_gej_add_ge(&groupj[i], &groupj[i - 1], &secp521r1_ge_const_g);
        secp521r1_ge_set_gej(&group[i], &groupj[i]);
        if (!last) {
            /* Set a different random z-value for each Jacobian point, except z=1
               is used in the last iteration. */
            secp521r1_fe z;
            secp521r1_testutil_random_fe(&z);
            secp521r1_gej_rescale(&groupj[i], &z);
        }

        /* Verify against ecmult_gen */
        {
            secp521r1_scalar scalar_i;
            secp521r1_ge generated;

            secp521r1_scalar_set_int(&scalar_i, i);
            secp521r1_ecmult_gen_ge(&ctx->secp521r1_ecmult_gen_ctx, &generated, &scalar_i);

            CHECK(!secp521r1_ge_is_infinity(&group[i]));
            CHECK(secp521r1_ge_eq_var(&group[i], &generated));
        }
    }

    /* Run the tests */
    secp521r1_test_exhaustive_addition(group, groupj);
    secp521r1_test_exhaustive_odd_multiples(group, groupj);
    secp521r1_test_exhaustive_ecmult(group, groupj);
    secp521r1_test_exhaustive_keys(ctx, group);
    secp521r1_test_exhaustive_keypairs(ctx, group);
    secp521r1_test_exhaustive_schnorrsig(ctx);
}

#endif /* SECP256K1_MODULE_SECP521R1_TESTS_EXHAUSTIVE_H */
