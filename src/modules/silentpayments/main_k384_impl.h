/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_MODULE_SILENTPAYMENTS_MAIN_K384_H
#define SECP256K1_MODULE_SILENTPAYMENTS_MAIN_K384_H

/* The tagged hashes of Silent Payments for the 384-bit curve. The scheme is
 * BIP 352 with SHA-384 in place of SHA-256, 48-byte scalars and hashes,
 * 49-byte public keys and the tags below. The outpoint keeps the 36 bytes
 * that it has in a Bitcoin transaction. No specification exists for this
 * variant.
 *
 * The functions keep the names of their secp256k1 counterparts in
 * main_impl.h. They hash the tag, because SHA-384 has no midstate after a
 * tag hash. */

static void secp256k1_silentpayments_sha256_init_inputs(secp256k1_sha384 *hash) {
    static const unsigned char tag[] = {'B', 'I', 'P', '0', '3', '5', '2', '-', 'k', '3', '8', '4', '/', 'I', 'n', 'p', 'u', 't', 's'};
    secp256k1_sha384_initialize_tagged(NULL, hash, tag, sizeof(tag));
}

static void secp256k1_silentpayments_sha256_init_sharedsecret(secp256k1_sha384 *hash) {
    static const unsigned char tag[] = {'B', 'I', 'P', '0', '3', '5', '2', '-', 'k', '3', '8', '4', '/', 'S', 'h', 'a', 'r', 'e', 'd', 'S', 'e', 'c', 'r', 'e', 't'};
    secp256k1_sha384_initialize_tagged(NULL, hash, tag, sizeof(tag));
}

static void secp256k1_silentpayments_sha256_init_label(secp256k1_sha384 *hash) {
    static const unsigned char tag[] = {'B', 'I', 'P', '0', '3', '5', '2', '-', 'k', '3', '8', '4', '/', 'L', 'a', 'b', 'e', 'l'};
    secp256k1_sha384_initialize_tagged(NULL, hash, tag, sizeof(tag));
}

#endif /* SECP256K1_MODULE_SILENTPAYMENTS_MAIN_K384_H */
