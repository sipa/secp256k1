/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_MODULE_SECP521R1_BENCH_H
#define SECP256K1_MODULE_SECP521R1_BENCH_H

#include "../../../include/secp256k1_secp521r1.h"

#define SECP521R1_BENCH_MSGLEN 32

typedef struct {
    secp256k1_context *ctx;
    unsigned char msg[32];
    unsigned char key[66];
    secp521r1_keypair keypair;
    unsigned char pubkey[66];
    unsigned char schnorr_sig[131];
} bench_secp521r1_data;

static void bench_secp521r1_setup(void* arg) {
    int i;
    bench_secp521r1_data *data = (bench_secp521r1_data*)arg;

    for (i = 0; i < 32; i++) {
        data->msg[i] = i + 1;
    }
    /* The header byte of a secret key is 16, plus 4 for the top bit of its 521 bits. */
    data->key[0] = 16;
    for (i = 1; i < 66; i++) {
        data->key[i] = i + 65;
    }
}

static void bench_secp521r1_ec_keygen(void *arg, int iters) {
    int i;
    bench_secp521r1_data *data = (bench_secp521r1_data*)arg;

    for (i = 0; i < iters; i++) {
        secp521r1_keypair keypair;
        secp521r1_pubkey pk;
        unsigned char pub66[66];
        CHECK(secp521r1_keypair_create(data->ctx, &keypair, data->key));
        CHECK(secp521r1_keypair_pub(data->ctx, &pk, &keypair));
        CHECK(secp521r1_ec_pubkey_serialize(data->ctx, pub66, &pk));
        /* With the header byte of a secret key in the place of its own, which holds the top
         * bit of the X coordinate and the parity of the Y coordinate, the public key is a
         * valid secret key. */
        memcpy(data->key, pub66, 66);
        data->key[0] = 16;
    }
}

static void bench_secp521r1_ec_pubkey_parse(void *arg, int iters) {
    int i;
    bench_secp521r1_data *data = (bench_secp521r1_data*)arg;

    for (i = 0; i < iters; i++) {
        secp521r1_pubkey pk;
        CHECK(secp521r1_ec_pubkey_parse(data->ctx, &pk, data->pubkey) == 1);
    }
}

static void bench_secp521r1_schnorrsig_sign(void* arg, int iters) {
    bench_secp521r1_data *data = (bench_secp521r1_data *)arg;
    int i;
    unsigned char msg[SECP521R1_BENCH_MSGLEN] = {0};
    unsigned char sig[131];

    for (i = 0; i < iters; i++) {
        msg[0] = i;
        msg[1] = i >> 8;
        CHECK(secp521r1_schnorrsig_sign(data->ctx, sig, msg, SECP521R1_BENCH_MSGLEN, &data->keypair, NULL));
    }
}

static void bench_secp521r1_schnorrsig_verify(void* arg, int iters) {
    bench_secp521r1_data *data = (bench_secp521r1_data *)arg;
    int i;

    for (i = 0; i < iters; i++) {
        secp521r1_pubkey pk;
        data->schnorr_sig[130] ^= (i & 0xFF);
        data->schnorr_sig[129] ^= ((i >> 8) & 0xFF);
        data->schnorr_sig[128] ^= ((i >> 16) & 0xFF);
        CHECK(secp521r1_ec_pubkey_parse(data->ctx, &pk, data->pubkey) == 1);
        CHECK(secp521r1_schnorrsig_verify(data->ctx, data->schnorr_sig, data->msg, SECP521R1_BENCH_MSGLEN, &pk) == (i == 0));
        data->schnorr_sig[130] ^= (i & 0xFF);
        data->schnorr_sig[129] ^= ((i >> 8) & 0xFF);
        data->schnorr_sig[128] ^= ((i >> 16) & 0xFF);
    }
}

static void run_secp521r1_bench(int iters, int argc, char** argv) {
    bench_secp521r1_data data;
    secp521r1_pubkey pubkey;
    int d = argc == 1 || have_flag(argc, argv, "secp521r1");

    /* The operations of this module are roughly an order of magnitude slower than
     * their secp256k1 counterparts. Run fewer iterations to compensate. */
    iters = 1 + iters / 10;

    data.ctx = secp256k1_context_create(SECP256K1_CONTEXT_NONE);

    bench_secp521r1_setup(&data);
    CHECK(secp521r1_keypair_create(data.ctx, &data.keypair, data.key));
    CHECK(secp521r1_keypair_pub(data.ctx, &pubkey, &data.keypair));
    CHECK(secp521r1_ec_pubkey_serialize(data.ctx, data.pubkey, &pubkey) == 1);
    CHECK(secp521r1_schnorrsig_sign(data.ctx, data.schnorr_sig, data.msg, SECP521R1_BENCH_MSGLEN, &data.keypair, NULL));

    if (d || have_flag(argc, argv, "ec") || have_flag(argc, argv, "keygen") || have_flag(argc, argv, "secp521r1_ec_keygen")) run_benchmark("secp521r1_ec_keygen", bench_secp521r1_ec_keygen, bench_secp521r1_setup, NULL, &data, 10, iters);
    if (d || have_flag(argc, argv, "ec") || have_flag(argc, argv, "secp521r1_ec_pubkey_parse")) run_benchmark("secp521r1_ec_pubkey_parse", bench_secp521r1_ec_pubkey_parse, NULL, NULL, &data, 10, iters);
    if (d || have_flag(argc, argv, "schnorrsig") || have_flag(argc, argv, "sign") || have_flag(argc, argv, "secp521r1_schnorrsig_sign")) run_benchmark("secp521r1_schnorrsig_sign", bench_secp521r1_schnorrsig_sign, bench_secp521r1_setup, NULL, &data, 10, iters);
    if (d || have_flag(argc, argv, "schnorrsig") || have_flag(argc, argv, "verify") || have_flag(argc, argv, "secp521r1_schnorrsig_verify")) run_benchmark("secp521r1_schnorrsig_verify", bench_secp521r1_schnorrsig_verify, bench_secp521r1_setup, NULL, &data, 10, iters);

    secp256k1_context_destroy(data.ctx);
}

#endif /* SECP256K1_MODULE_SECP521R1_BENCH_H */
