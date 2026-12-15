/*************************************************************************
 * To the extent possible under law, the author(s) have dedicated all    *
 * copyright and related and neighboring rights to the software in this  *
 * file to the public domain worldwide. This software is distributed     *
 * without any warranty. For the CC0 Public Domain Dedication, see       *
 * EXAMPLES_COPYING or https://creativecommons.org/publicdomain/zero/1.0 *
 *************************************************************************/

/** This file demonstrates how to use the secp521r1 module to create and
 *  verify Schnorr signatures over the NIST P-521 (secp521r1) curve. The
 *  signature scheme is the one of the BIP draft "Schnorr Signatures for
 *  secp521r1".
 */

#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>

#include <secp256k1.h>
#include <secp256k1_secp521r1.h>

#include "examples_util.h"

int main(void) {
    unsigned char msg[] = {'H', 'e', 'l', 'l', 'o', ' ', 'W', 'o', 'r', 'l', 'd', '!'};
    unsigned char msg_hash[32];
    unsigned char tag[] = {'m', 'y', '_', 'f', 'a', 'n', 'c', 'y', '_', 'p', 'r', 'o', 't', 'o', 'c', 'o', 'l'};
    unsigned char seckey[66];
    unsigned char randomize[32];
    unsigned char auxiliary_rand[32];
    unsigned char serialized_pubkey[66];
    unsigned char signature[131];
    int is_signature_valid, is_signature_valid2;
    int return_val;
    secp521r1_pubkey pubkey;
    secp521r1_keypair keypair;
    /* The secp521r1 module uses the same context objects as the rest of the
     * library. Before we can call actual API functions, we need to create a
     * "context". */
    secp256k1_context* ctx = secp256k1_context_create(SECP256K1_CONTEXT_NONE);
    if (!fill_random(randomize, sizeof(randomize))) {
        printf("Failed to generate randomness\n");
        return EXIT_FAILURE;
    }
    /* Randomizing the context is recommended to protect against side-channel
     * leakage See `secp256k1_context_randomize` in secp256k1.h for more
     * information about it. This should never fail. */
    return_val = secp256k1_context_randomize(ctx, randomize);
    assert(return_val);

    /*** Key Generation ***/
    /* A secp521r1 secret key is a 66-byte array that holds a nonzero integer
     * below the 521-bit group order: a header byte, which is 16 plus 4 times
     * the top bit of the integer, followed by its other 520 bits in big
     * endian. We fill 66 bytes with randomness and make the first byte a
     * header byte, keeping one of its random bits. If the result is zero or
     * out of range (greater than or equal to the group order), we would have
     * to try again with new randomness, but the probability of this occurring
     * is negligible with a properly functioning random number generator. */
    if (!fill_random(seckey, sizeof(seckey))) {
        printf("Failed to generate randomness\n");
        return EXIT_FAILURE;
    }
    seckey[0] = 16 + 4 * (seckey[0] & 1);
    if (!secp521r1_ec_seckey_verify(ctx, seckey)) {
        printf("Generated secret key is invalid. This indicates an issue with the random number generator.\n");
        return EXIT_FAILURE;
    }

    /* Schnorr signatures are created with a keypair, and verified with a
     * public key, which is serialized as 66 bytes. Keypair creation using a
     * valid context with a verified secret key should never fail. */
    return_val = secp521r1_keypair_create(ctx, &keypair, seckey);
    assert(return_val);

    /* Extract the public key from the keypair. This should never fail with a
     * valid context and keypair. */
    return_val = secp521r1_keypair_pub(ctx, &pubkey, &keypair);
    assert(return_val);

    /* Serialize the public key. Should always return 1 for a valid public key. */
    return_val = secp521r1_ec_pubkey_serialize(ctx, serialized_pubkey, &pubkey);
    assert(return_val);

    /*** Signing ***/

    /* The signing function accepts messages of any size. In this example we
     * sign a 32-byte hash of the message, instead of the (possibly very long)
     * message itself.
     *
     * We use secp256k1_tagged_sha256 to create this hash. This function expects
     * a context-specific "tag", which restricts the context in which the signed
     * messages should be considered valid. See the Schnorr example for
     * secp256k1 (schnorr.c) for an explanation. */
    return_val = secp256k1_tagged_sha256(ctx, msg_hash, tag, sizeof(tag), msg, sizeof(msg));
    assert(return_val);

    /* Generate 32 bytes of randomness to use for signing. The signing
     * function derives its nonce deterministically from the secret key and
     * the message, so this is optional (NULL can be passed instead), but
     * providing fresh randomness is recommended to improve security against
     * side-channel and fault attacks. */
    if (!fill_random(auxiliary_rand, sizeof(auxiliary_rand))) {
        printf("Failed to generate randomness\n");
        return EXIT_FAILURE;
    }

    /* Generate a Schnorr signature, which is a 131-byte array. Signing with a
     * valid context, a keypair created by secp521r1_keypair_create, and any
     * message and auxiliary randomness only fails with negligible
     * probability. */
    return_val = secp521r1_schnorrsig_sign(ctx, signature, msg_hash, sizeof(msg_hash), &keypair, auxiliary_rand);
    assert(return_val);

    /*** Verification ***/

    /* Deserialize the public key. This will return 0 if the public key can't
     * be parsed correctly. */
    if (!secp521r1_ec_pubkey_parse(ctx, &pubkey, serialized_pubkey)) {
        printf("Failed parsing the public key\n");
        return EXIT_FAILURE;
    }

    /* Compute the tagged hash on the received message using the same tag as the signer. */
    return_val = secp256k1_tagged_sha256(ctx, msg_hash, tag, sizeof(tag), msg, sizeof(msg));
    assert(return_val);

    /* Verify the signature. This will return 1 if it is valid and 0 if it's
     * not. The signature is passed in its serialized form; there is no
     * separate parsing step. */
    is_signature_valid = secp521r1_schnorrsig_verify(ctx, signature, msg_hash, sizeof(msg_hash), &pubkey);

    printf("Is the signature valid? %s\n", is_signature_valid ? "true" : "false");
    printf("Secret Key: ");
    print_hex(seckey, sizeof(seckey));
    printf("Public Key: ");
    print_hex(serialized_pubkey, sizeof(serialized_pubkey));
    printf("Signature: ");
    print_hex(signature, sizeof(signature));

    /* This will clear everything from the context and free the memory */
    secp256k1_context_destroy(ctx);

    /* Bonus example: if all we need is signature verification (and no key
       generation or signing), we don't need to use a context created via
       secp256k1_context_create(). We can simply use the static (i.e., global)
       context secp256k1_context_static. See its description in
       include/secp256k1.h for details. */
    is_signature_valid2 = secp521r1_schnorrsig_verify(secp256k1_context_static,
                                                      signature, msg_hash, sizeof(msg_hash), &pubkey);
    assert(is_signature_valid2 == is_signature_valid);

    /* It's best practice to try to clear secrets from memory after using them.
     * This is done because some bugs can allow an attacker to leak memory, for
     * example through "out of bounds" array access (see Heartbleed), or the OS
     * swapping them to disk. Hence, we overwrite secret key material with zeros.
     *
     * Here we are preventing these writes from being optimized out, as any good compiler
     * will remove any writes that aren't used. */
    secure_erase(seckey, sizeof(seckey));
    secure_erase(&keypair, sizeof(keypair));
    return is_signature_valid ? EXIT_SUCCESS : EXIT_FAILURE;
}
