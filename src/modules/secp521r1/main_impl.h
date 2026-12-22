/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_MODULE_SECP521R1_MAIN_H
#define SECP256K1_MODULE_SECP521R1_MAIN_H

#include <string.h>

#include "../../../include/secp256k1.h"
#include "../../../include/secp256k1_secp521r1.h"

#include "../../hash_impl.h"
#include "../../secp521r1/field_impl.h"
#include "../../secp521r1/scalar_impl.h"
#include "../../secp521r1/group_impl.h"
#include "../../secp521r1/ecmult_impl.h"
#include "../../secp521r1/ecmult_gen_impl.h"

/** Load a group element from the 144 bytes that hold it in a public key or a keypair
 *  object. The all-zero object, which is what failed operations leave behind, is not valid
 *  (note that unlike for secp256k1, there are valid secp521r1 points whose X coordinate is
 *  zero, so both coordinates are inspected). */
static int secp521r1_pubkey_load(const secp256k1_context* ctx, secp521r1_ge* ge, const unsigned char *data144) {
    secp521r1_ge_from_bytes(ge, data144);
    ARG_CHECK(!secp521r1_fe_is_zero(&ge->x) || !secp521r1_fe_is_zero(&ge->y));
    return 1;
}

static void secp521r1_pubkey_save(unsigned char *data144, secp521r1_ge* ge) {
    secp521r1_ge_to_bytes(data144, ge);
}

/** Parse a secret key: the function scalar_from_bytes_nonzero_checked of the BIP draft.
 *
 *      seckey66 = bytes(1, 16 + 4 * (d >> 520)) || bytes(66, d)[1:66]
 *
 *  Returns 1 if the header byte is 16 or 20 and d is in the range [1, n-1], and 0 otherwise.
 *  In both cases r is set to the number that the bit of the header byte and the other 65
 *  bytes encode, modulo n. All of seckey66 is treated as secret, also its header byte. */
static int secp521r1_seckey_parse(secp521r1_scalar *r, const unsigned char *seckey66) {
    unsigned char buf[66];
    int ret;

    ret = (seckey66[0] & 0xFB) == 16;
    buf[0] = (seckey66[0] >> 2) & 1;
    memcpy(buf + 1, seckey66 + 1, 65);
    ret &= secp521r1_scalar_set_b66_seckey(r, buf);
    secp256k1_memclear_explicit(buf, sizeof(buf));
    return ret;
}

/** Serialize a secret key: the function scalar_to_bytes of the BIP draft. */
static void secp521r1_seckey_serialize(unsigned char *seckey66, const secp521r1_scalar *sk) {
    secp521r1_scalar_get_b66(seckey66, sk);
    VERIFY_CHECK(seckey66[0] <= 1);
    seckey66[0] = 16 + (seckey66[0] << 2);
}

int secp521r1_ec_seckey_verify(const secp256k1_context* ctx, const unsigned char *seckey66) {
    secp521r1_scalar sec;
    int ret;
    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(seckey66 != NULL);

    ret = secp521r1_seckey_parse(&sec, seckey66);
    secp521r1_scalar_clear(&sec);
    return ret;
}

static int secp521r1_ec_pubkey_create_helper(const secp521r1_ecmult_gen_context *ecmult_gen_ctx, secp521r1_scalar *seckey_scalar, secp521r1_ge *p, const unsigned char *seckey66) {
    int ret;

    ret = secp521r1_seckey_parse(seckey_scalar, seckey66);
    secp521r1_scalar_cmov(seckey_scalar, &secp521r1_scalar_one, !ret);

    secp521r1_ecmult_gen_ge(ecmult_gen_ctx, p, seckey_scalar);
    return ret;
}

/* Initializes SHA256 with fixed midstate. This midstate was computed by applying
 * SHA256 to SHA256("secp521r1-schnorr/aux")||SHA256("secp521r1-schnorr/aux"). */
static void secp521r1_nonce_sha256_tagged_aux(secp256k1_sha256 *sha) {
    static const uint32_t midstate_aux[8] = {
        0x824dede1ul, 0x9f3353d1ul, 0x1500ffd9ul, 0x14b00ed8ul,
        0x430138a1ul, 0x7d3e6128ul, 0x83914cb7ul, 0xb6e1a997ul
    };
    secp256k1_sha256_initialize_midstate(sha, 64, midstate_aux);
}

/* Initializes SHA256 with fixed midstate. This midstate was computed by applying
 * SHA256 to SHA256("secp521r1-schnorr/nonce")||SHA256("secp521r1-schnorr/nonce"). */
static void secp521r1_nonce_sha256_tagged(secp256k1_sha256 *sha) {
    static const uint32_t midstate_nonce[8] = {
        0x04c6f763ul, 0x959e1aebul, 0x9dc34240ul, 0x21a2f1eful,
        0xd48b9f8cul, 0x96d03ff2ul, 0x0ef3d270ul, 0x02291f28ul
    };
    secp256k1_sha256_initialize_midstate(sha, 64, midstate_nonce);
}

/* Initializes SHA256 with fixed midstate. This midstate was computed by applying
 * SHA256 to SHA256("secp521r1-schnorr/challenge")||SHA256("secp521r1-schnorr/challenge"). */
static void secp521r1_schnorrsig_sha256_tagged(secp256k1_sha256 *sha) {
    static const uint32_t midstate_challenge[8] = {
        0x852e172aul, 0x95774b7aul, 0xca729fecul, 0x0ce062d7ul,
        0x9adb2e49ul, 0x73bb1cabul, 0xfb11f478ul, 0xa54fee22ul
    };
    secp256k1_sha256_initialize_midstate(sha, 64, midstate_challenge);
}

/** Copy the state of a SHA256 computation. Only the bytes of the buffer that are waiting for
 *  the rest of their block are copied. */
static void secp521r1_sha256_copy(secp256k1_sha256 *dst, const secp256k1_sha256 *src) {
    size_t buffered = src->bytes & 0x3F;
    int i;

    for (i = 0; i < 8; i++) {
        dst->s[i] = src->s[i];
    }
    if (buffered > 0) {
        memcpy(dst->buf, src->buf, buffered);
    }
    dst->bytes = src->bytes;
}

/** The function xSHA256 of the BIP draft for an output of 66 bytes. sha is the state of the
 *  tagged hash hash_<name> after the length of the input x and x itself have been written to
 *  it, which is z = bytes(4, len(x)) || x, and out66 is set to the first 66 bytes of
 *
 *      v_0 || v_1 || v_2,  where  v_i = hash_<name>(z || bytes(4, i))
 *
 *  z is hashed only once: the three hashes continue from copies of the state.
 *  sha cannot be used afterwards without initializing it again. */
static void secp521r1_xsha256_finalize(const secp256k1_hash_ctx *hash_ctx, secp256k1_sha256 *sha, unsigned char *out66) {
    secp256k1_sha256 sha_ctr;
    unsigned char ctr[4] = {0, 0, 0, 0};
    unsigned char last[32];

    secp521r1_sha256_copy(&sha_ctr, sha);
    secp256k1_sha256_write(hash_ctx, &sha_ctr, ctr, 4);
    secp256k1_sha256_finalize(hash_ctx, &sha_ctr, out66);

    ctr[3] = 1;
    secp521r1_sha256_copy(&sha_ctr, sha);
    secp256k1_sha256_write(hash_ctx, &sha_ctr, ctr, 4);
    secp256k1_sha256_finalize(hash_ctx, &sha_ctr, out66 + 32);

    ctr[3] = 2;
    secp256k1_sha256_write(hash_ctx, sha, ctr, 4);
    secp256k1_sha256_finalize(hash_ctx, sha, last);
    memcpy(out66 + 64, last, 2);

    secp256k1_sha256_clear(&sha_ctr);
    secp256k1_memclear_explicit(last, sizeof(last));
}

/** Nonce derivation. In the notation of the BIP draft, this computes
 *
 *      mask = xSHA256_secp521r1-schnorr/aux(a || point_to_bytes(P), 66)
 *      t = bytes(66, d) xor mask
 *      rand = xSHA256_secp521r1-schnorr/nonce(t || point_to_bytes(P) || m, 66)
 *
 *  and writes bytes(66, int(rand) mod 2^521) to nonce66. key66 is bytes(66, d), aux_rand32 is
 *  a (if NULL, 32 zero bytes are used) and pk66 is point_to_bytes(P). All of key66 and
 *  aux_rand32 is treated as secret. xSHA256 hashes the length of its input as a 32-bit number
 *  before the input, so msglen must be below 2^32 - 132. */
static void secp521r1_nonce_derive(const secp256k1_hash_ctx *hash_ctx, unsigned char *nonce66, const unsigned char *key66, const unsigned char *aux_rand32, const unsigned char *pk66, const unsigned char *msg, size_t msglen) {
    static const unsigned char zero_aux[32] = {0};
    secp256k1_sha256 sha;
    unsigned char masked_key[66];
    unsigned char len[4];
    int i;

    VERIFY_CHECK(msglen <= 0xFFFFFFFFul - 132);

    secp521r1_nonce_sha256_tagged_aux(&sha);
    secp256k1_write_be32(len, 32 + 66);
    secp256k1_sha256_write(hash_ctx, &sha, len, 4);
    secp256k1_sha256_write(hash_ctx, &sha, aux_rand32 != NULL ? aux_rand32 : zero_aux, 32);
    secp256k1_sha256_write(hash_ctx, &sha, pk66, 66);
    secp521r1_xsha256_finalize(hash_ctx, &sha, masked_key);
    for (i = 0; i < 66; i++) {
        masked_key[i] ^= key66[i];
    }

    secp521r1_nonce_sha256_tagged(&sha);
    secp256k1_write_be32(len, (uint32_t)(66 + 66 + msglen));
    secp256k1_sha256_write(hash_ctx, &sha, len, 4);
    secp256k1_sha256_write(hash_ctx, &sha, masked_key, 66);
    secp256k1_sha256_write(hash_ctx, &sha, pk66, 66);
    secp256k1_sha256_write(hash_ctx, &sha, msg, msglen);
    secp521r1_xsha256_finalize(hash_ctx, &sha, nonce66);
    nonce66[0] &= 1;

    secp256k1_sha256_clear(&sha);
    secp256k1_memclear_explicit(masked_key, sizeof(masked_key));
}

/** Set a scalar to the integer that a 32-byte big endian array encodes. As that integer is
 *  below 2^256, it is never reduced (outside of exhaustive tests). */
static void secp521r1_scalar_set_b32(secp521r1_scalar *r, const unsigned char *b32) {
    unsigned char buf[66] = {0};
    memcpy(buf + 34, b32, 32);
    secp521r1_scalar_set_b66(r, buf, NULL);
}

/** The function point_to_bytes of the BIP draft, which encodes a point in 66 bytes:
 *
 *      out66 = bytes(1, 8 + 2 * (y(P) & 1) + (x(P) >> 520)) || bytes(66, x(P))[1:66]
 *
 *  The X coordinate is a 521-bit number, so the first byte of its 66-byte big endian encoding
 *  only uses its lowest bit. In the header byte, the bit above it holds the parity of the Y
 *  coordinate, and bit 3 says that this is the encoding of a point. Requires that ge is not
 *  infinity and that its coordinates are normalized. */
static void secp521r1_point_serialize(unsigned char *out66, const secp521r1_ge *ge) {
    VERIFY_CHECK(!secp521r1_ge_is_infinity(ge));

    secp521r1_fe_get_b66(out66, &ge->x);
    VERIFY_CHECK(out66[0] <= 1);
    out66[0] |= 8 | (secp521r1_fe_is_odd(&ge->y) << 1);
}

/** Split the 66-byte encoding of a point into its X coordinate and the parity of its Y
 *  coordinate (0 or 1). Returns 0 if the header byte is not in the range [8, 11], or if the X
 *  coordinate is not below the field size. This does not check that there is a point with
 *  that X coordinate. */
static int secp521r1_point_parse_x(secp521r1_fe *x, int *y_odd, const unsigned char *in66) {
    unsigned char buf[66];

    if ((in66[0] & 0xFC) != 8) {
        return 0;
    }
    memcpy(buf, in66, 66);
    buf[0] &= 1;
    *y_odd = (in66[0] >> 1) & 1;
    return secp521r1_fe_set_b66_limit(x, buf);
}

int secp521r1_ec_pubkey_parse(const secp256k1_context* ctx, secp521r1_pubkey *pubkey, const unsigned char *input66) {
    secp521r1_ge pk;
    secp521r1_fe x;
    int y_odd;

    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(pubkey != NULL);
    memset(pubkey, 0, sizeof(*pubkey));
    ARG_CHECK(input66 != NULL);

    if (!secp521r1_point_parse_x(&x, &y_odd, input66)) {
        return 0;
    }
    if (!secp521r1_ge_set_xo_var(&pk, &x, y_odd)) {
        return 0;
    }
    if (!secp521r1_ge_is_in_correct_subgroup(&pk)) {
        return 0;
    }
    secp521r1_pubkey_save(pubkey->data, &pk);
    return 1;
}

int secp521r1_ec_pubkey_serialize(const secp256k1_context* ctx, unsigned char *output66, const secp521r1_pubkey *pubkey) {
    secp521r1_ge pk;

    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(output66 != NULL);
    memset(output66, 0, 66);
    ARG_CHECK(pubkey != NULL);

    if (!secp521r1_pubkey_load(ctx, &pk, pubkey->data)) {
        return 0;
    }
    secp521r1_point_serialize(output66, &pk);
    return 1;
}

/* A keypair object holds the 66-byte serialization of the secret key, followed by the 144
 * bytes that hold the public key in a public key object. */
static void secp521r1_keypair_save(secp521r1_keypair *keypair, const secp521r1_scalar *sk, secp521r1_ge *pk) {
    secp521r1_seckey_serialize(&keypair->data[0], sk);
    secp521r1_pubkey_save(&keypair->data[66], pk);
}

static int secp521r1_keypair_seckey_load(const secp256k1_context* ctx, secp521r1_scalar *sk, const secp521r1_keypair *keypair) {
    int ret;

    ret = secp521r1_seckey_parse(sk, &keypair->data[0]);
    /* We can declassify ret here because the secret key is only invalid if a keypair
     * function failed (which zeroes the keypair) and its return value is ignored. */
    secp256k1_declassify(ctx, &ret, sizeof(ret));
    ARG_CHECK(ret);
    return ret;
}

/* Load a keypair into pk and sk (if non-NULL). This checks that the pubkey is
 * valid and that the secret key is valid, and otherwise sets them to the
 * generator and one, respectively. */
static int secp521r1_keypair_load(const secp256k1_context* ctx, secp521r1_scalar *sk, secp521r1_ge *pk, const secp521r1_keypair *keypair) {
    int ret;
    const unsigned char *pubkey = &keypair->data[66];

    /* Need to declassify the pubkey because pubkey_load ARG_CHECKs if it's
     * invalid. */
    secp256k1_declassify(ctx, pubkey, 144);
    ret = secp521r1_pubkey_load(ctx, pk, pubkey);
    if (sk != NULL) {
        ret = ret && secp521r1_keypair_seckey_load(ctx, sk, keypair);
    }
    if (!ret) {
        secp521r1_ge_copy(pk, &secp521r1_ge_const_g);
        if (sk != NULL) {
            secp521r1_scalar_copy(sk, &secp521r1_scalar_one);
        }
    }
    return ret;
}

int secp521r1_keypair_create(const secp256k1_context* ctx, secp521r1_keypair *keypair, const unsigned char *seckey66) {
    secp521r1_scalar sk;
    secp521r1_ge pk;
    secp521r1_fe zero;
    int ret = 0;
    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(keypair != NULL);
    memset(keypair, 0, sizeof(*keypair));
    ARG_CHECK(secp521r1_ecmult_gen_context_is_built(&ctx->secp521r1_ecmult_gen_ctx));
    ARG_CHECK(seckey66 != NULL);

    ret = secp521r1_ec_pubkey_create_helper(&ctx->secp521r1_ecmult_gen_ctx, &sk, &pk, seckey66);
    /* The keypair of an invalid secret key is all zeros: 66 zero bytes, which are not the
     * serialization of a secret key, and the coordinates (0, 0), whose stored form is 144
     * zero bytes. */
    secp521r1_fe_set_int(&zero, 0);
    secp521r1_fe_cmov(&pk.x, &zero, !ret);
    secp521r1_fe_cmov(&pk.y, &zero, !ret);
    secp521r1_keypair_save(keypair, &sk, &pk);
    secp256k1_memczero(&keypair->data[0], 66, !ret);

    secp521r1_scalar_clear(&sk);
    return ret;
}

int secp521r1_keypair_sec(const secp256k1_context* ctx, unsigned char *seckey66, const secp521r1_keypair *keypair) {
    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(seckey66 != NULL);
    memset(seckey66, 0, 66);
    ARG_CHECK(keypair != NULL);

    memcpy(seckey66, &keypair->data[0], 66);
    return 1;
}

int secp521r1_keypair_pub(const secp256k1_context* ctx, secp521r1_pubkey *pubkey, const secp521r1_keypair *keypair) {
    secp521r1_ge pk;

    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(pubkey != NULL);
    memset(pubkey, 0, sizeof(*pubkey));
    ARG_CHECK(keypair != NULL);

    if (!secp521r1_keypair_load(ctx, NULL, &pk, keypair)) {
        return 0;
    }
    secp521r1_pubkey_save(pubkey->data, &pk);

    return 1;
}

/** Compute the challenge
 *
 *      e = int(hash_secp521r1-schnorr/challenge(point_to_bytes(R) || point_to_bytes(P) || m))
 *
 *  where r66 is point_to_bytes(R) and pk66 is point_to_bytes(P). */
static void secp521r1_schnorrsig_challenge(const secp256k1_hash_ctx *hash_ctx, secp521r1_scalar *e, const unsigned char *r66, const unsigned char *msg, size_t msglen, const unsigned char *pk66) {
    unsigned char buf[32];
    secp256k1_sha256 sha;

    secp521r1_schnorrsig_sha256_tagged(&sha);
    secp256k1_sha256_write(hash_ctx, &sha, r66, 66);
    secp256k1_sha256_write(hash_ctx, &sha, pk66, 66);
    secp256k1_sha256_write(hash_ctx, &sha, msg, msglen);
    secp256k1_sha256_finalize(hash_ctx, &sha, buf);
    secp521r1_scalar_set_b32(e, buf);
    secp256k1_sha256_clear(&sha);
}

/** Serialize a Schnorr signature: the function sig_to_bytes of the BIP draft, given
 *  r66 = point_to_bytes(R) and s:
 *
 *      sig131 = bytes(1, int(r66[0:1]) + 16 + 4 * (s >> 520)) || r66[1:66] || bytes(66, s)[1:66]
 *
 *  The header byte of point_to_bytes(R) uses its two lowest bits for the top bit of the X
 *  coordinate of R and the parity of its Y coordinate, and bit 3 is set. As s is a 521-bit
 *  number, the first byte of its 66-byte encoding only uses its lowest bit, which is stored
 *  in bit 2 of the header byte. Bit 4 says that the encoding contains a scalar. */
static void secp521r1_schnorrsig_serialize(unsigned char *sig131, const unsigned char *r66, const secp521r1_scalar *s) {
    unsigned char buf[66];

    VERIFY_CHECK((r66[0] & 0xFC) == 8);
    secp521r1_scalar_get_b66(buf, s);
    VERIFY_CHECK(buf[0] <= 1);
    memcpy(sig131, r66, 66);
    sig131[0] |= 16 | (buf[0] << 2);
    memcpy(sig131 + 66, buf + 1, 65);
}

/** Parse a Schnorr signature into point_to_bytes(R), the X coordinate of R as a field
 *  element, the parity of the Y coordinate of R (0 or 1), and s. Returns 0 if the header byte
 *  is not in the range [24, 31], if the X coordinate is not below the field size, or if s is
 *  not below the order. This does not check that there is a point with that X coordinate. */
static int secp521r1_schnorrsig_parse(unsigned char *r66, secp521r1_fe *rx, int *ry_odd, secp521r1_scalar *s, const unsigned char *sig131) {
    unsigned char buf[66];
    int overflow;

    if ((sig131[0] & 0xF8) != 24) {
        return 0;
    }
    memcpy(r66, sig131, 66);
    r66[0] &= 11;
    if (!secp521r1_point_parse_x(rx, ry_odd, r66)) {
        return 0;
    }
    buf[0] = (sig131[0] >> 2) & 1;
    memcpy(buf + 1, sig131 + 66, 65);
    secp521r1_scalar_set_b66(s, buf, &overflow);
    return !overflow;
}

/** Create a Schnorr signature for message msg with the given nonce k, which must not be
 *  zero. d is the secret key, and pk66 is the serialization of its public key. */
static void secp521r1_schnorrsig_sign_inner(const secp256k1_context* ctx, unsigned char *sig131, const unsigned char *msg, size_t msglen, const secp521r1_scalar *d, const unsigned char *pk66, const secp521r1_scalar *k) {
    secp521r1_scalar e;
    secp521r1_ge r;
    unsigned char r_buf[66];

    secp521r1_ecmult_gen_ge(&ctx->secp521r1_ecmult_gen_ctx, &r, k);

    /* We declassify r because it is not a secret: it is part of the signature. */
    secp256k1_declassify(ctx, &r, sizeof(r));
    secp521r1_fe_normalize_var(&r.x);
    secp521r1_fe_normalize_var(&r.y);
    secp521r1_point_serialize(r_buf, &r);

    secp521r1_schnorrsig_challenge(&ctx->hash_ctx, &e, r_buf, msg, msglen, pk66);
    secp521r1_scalar_mul(&e, &e, d);
    secp521r1_scalar_add(&e, &e, k);
    /* The signature is not a secret. */
    secp256k1_declassify(ctx, &e, sizeof(e));
    secp521r1_schnorrsig_serialize(sig131, r_buf, &e);
}

int secp521r1_schnorrsig_sign(const secp256k1_context* ctx, unsigned char *sig131, const unsigned char *msg, size_t msglen, const secp521r1_keypair *keypair, const unsigned char *aux_rand32) {
    secp521r1_scalar sk;
    secp521r1_scalar k;
    secp521r1_ge pk;
    unsigned char nonce66[66];
    unsigned char pk_buf[66];
    unsigned char seckey[66];
    int ret = 1;

    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(secp521r1_ecmult_gen_context_is_built(&ctx->secp521r1_ecmult_gen_ctx));
    ARG_CHECK(sig131 != NULL);
    ARG_CHECK(msg != NULL || msglen == 0);
    /* The nonce derivation hashes the length of its input, which is 132 bytes and the
     * message, as a 32-bit number. */
    ARG_CHECK(msglen <= 0xFFFFFFFFul - 132);
    ARG_CHECK(keypair != NULL);

    ret &= secp521r1_keypair_load(ctx, &sk, &pk, keypair);

    secp521r1_scalar_get_b66(seckey, &sk);
    secp521r1_point_serialize(pk_buf, &pk);

    /* Compute the nonce. It is a 521-bit number, which is not reduced: signing fails if it is
     * zero or not below the order. */
    secp521r1_nonce_derive(&ctx->hash_ctx, nonce66, seckey, aux_rand32, pk_buf, msg, msglen);
    ret &= secp521r1_scalar_set_b66_seckey(&k, nonce66);
    secp521r1_scalar_cmov(&k, &secp521r1_scalar_one, !ret);

    secp521r1_schnorrsig_sign_inner(ctx, sig131, msg, msglen, &sk, pk_buf, &k);

    secp256k1_memczero(sig131, 131, !ret);
    secp521r1_scalar_clear(&k);
    secp521r1_scalar_clear(&sk);
    secp256k1_memclear_explicit(seckey, sizeof(seckey));
    secp256k1_memclear_explicit(nonce66, sizeof(nonce66));

    return ret;
}

int secp521r1_schnorrsig_verify(const secp256k1_context* ctx, const unsigned char *sig131, const unsigned char *msg, size_t msglen, const secp521r1_pubkey *pubkey) {
    secp521r1_scalar s;
    secp521r1_scalar e;
    secp521r1_gej rj;
    secp521r1_ge pk;
    secp521r1_gej pkj;
    secp521r1_fe rx;
    secp521r1_ge r;
    int ry_odd;
    unsigned char r_buf[66];
    unsigned char pk_buf[66];

    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(sig131 != NULL);
    ARG_CHECK(msg != NULL || msglen == 0);
    ARG_CHECK(pubkey != NULL);

    if (!secp521r1_pubkey_load(ctx, &pk, pubkey->data)) {
        return 0;
    }
    if (!secp521r1_schnorrsig_parse(r_buf, &rx, &ry_odd, &s, sig131)) {
        return 0;
    }

    /* Compute e. */
    secp521r1_point_serialize(pk_buf, &pk);
    secp521r1_schnorrsig_challenge(&ctx->hash_ctx, &e, r_buf, msg, msglen, pk_buf);

    /* Compute rj =  s*G + (-e)*pkj */
    secp521r1_scalar_negate(&e, &e);
    secp521r1_gej_set_ge(&pkj, &pk);
    secp521r1_ecmult(&rj, &pkj, &e, &s);

    secp521r1_ge_set_gej_var(&r, &rj);
    if (secp521r1_ge_is_infinity(&r)) {
        return 0;
    }

    secp521r1_fe_normalize_var(&r.y);
    return secp521r1_fe_is_odd(&r.y) == ry_odd &&
           secp521r1_fe_equal(&rx, &r.x);
}

#endif /* SECP256K1_MODULE_SECP521R1_MAIN_H */
