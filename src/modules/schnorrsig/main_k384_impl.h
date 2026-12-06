/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_MODULE_SCHNORRSIG_MAIN_K384_H
#define SECP256K1_MODULE_SCHNORRSIG_MAIN_K384_H

/* The hashes of the Schnorr signature scheme for the 384-bit curve. The scheme
 * is BIP-340 with SHA-384 in place of SHA-256, 48-byte keys, hashes and
 * auxiliary randomness, and the tags below. It has no specification yet.
 *
 * The functions keep the names that main_impl.h gives their secp256k1
 * counterparts. A tag hash fills 96 bytes of a 128-byte SHA-384 block twice
 * over, so there is no midstate to precompute and they hash the tag. */

/* algo argument for nonce_function_bip340 to derive the nonce with the tagged
 * hash function of the scheme. */
static const unsigned char bip340_algo[] = {'s', 'e', 'c', 'p', '3', '8', '4', 'k', '1', '/', 'n', 'o', 'n', 'c', 'e'};

static void secp256k1_nonce_function_bip340_sha256_tagged(secp256k1_sha384 *sha) {
    secp256k1_sha384_initialize_tagged(NULL, sha, bip340_algo, sizeof(bip340_algo));
}

static void secp256k1_nonce_function_bip340_sha256_tagged_aux(secp256k1_sha384 *sha) {
    static const unsigned char tag[] = {'s', 'e', 'c', 'p', '3', '8', '4', 'k', '1', '/', 'a', 'u', 'x'};
    secp256k1_sha384_initialize_tagged(NULL, sha, tag, sizeof(tag));
}

static void secp256k1_schnorrsig_sha256_tagged(secp256k1_sha384 *sha) {
    static const unsigned char tag[] = {'s', 'e', 'c', 'p', '3', '8', '4', 'k', '1', '/', 'c', 'h', 'a', 'l', 'l', 'e', 'n', 'g', 'e'};
    secp256k1_sha384_initialize_tagged(NULL, sha, tag, sizeof(tag));
}

/* TaggedHash("secp384k1/aux", 0x0000...00) for 48 zero bytes. */
#define SECP256K1_SCHNORRSIG_K384_ZERO_MASK { \
    0x4f, 0xeb, 0x8b, 0xb0, 0x55, 0x8e, 0xd5, 0x17, \
    0x0f, 0x40, 0x91, 0xd2, 0x79, 0xd8, 0xb0, 0x6c, \
    0xd6, 0xa9, 0xe4, 0xda, 0x1e, 0xb9, 0x23, 0xaf, \
    0x3a, 0x4d, 0x91, 0xe8, 0x42, 0x80, 0x5b, 0xe4, \
    0x12, 0x9a, 0x87, 0xf5, 0x37, 0xe6, 0x5e, 0xd4, \
    0xb5, 0xa8, 0xb9, 0x84, 0xe3, 0xa3, 0x70, 0x85 \
}

#endif /* SECP256K1_MODULE_SCHNORRSIG_MAIN_K384_H */
