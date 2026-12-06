/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_MODULE_MUSIG_MAIN_K384_H
#define SECP256K1_MODULE_MUSIG_MAIN_K384_H

/* The tagged hashes of MuSig2 for the 384-bit curve. The scheme is BIP-327
 * with SHA-384 in place of SHA-256, 48-byte scalars, hashes and messages,
 * 49-byte public keys, and the Schnorr signatures that
 * ../schnorrsig/main_k384_impl.h describes. The tags are those of BIP-327.
 * No specification exists for this variant.
 *
 * The functions keep the names of their secp256k1 counterparts in
 * keyagg_impl.h and session_impl.h. They hash the tag, because SHA-384 has no
 * midstate after a tag hash. */

static void secp256k1_musig_keyagglist_sha256(secp256k1_sha384 *sha) {
    static const unsigned char tag[] = {'K', 'e', 'y', 'A', 'g', 'g', ' ', 'l', 'i', 's', 't'};
    secp256k1_sha384_initialize_tagged(NULL, sha, tag, sizeof(tag));
}

static void secp256k1_musig_keyaggcoef_sha256(secp256k1_sha384 *sha) {
    static const unsigned char tag[] = {'K', 'e', 'y', 'A', 'g', 'g', ' ', 'c', 'o', 'e', 'f', 'f', 'i', 'c', 'i', 'e', 'n', 't'};
    secp256k1_sha384_initialize_tagged(NULL, sha, tag, sizeof(tag));
}

static void secp256k1_nonce_function_musig_sha256_tagged_aux(secp256k1_sha384 *sha) {
    static const unsigned char tag[] = {'M', 'u', 'S', 'i', 'g', '/', 'a', 'u', 'x'};
    secp256k1_sha384_initialize_tagged(NULL, sha, tag, sizeof(tag));
}

static void secp256k1_nonce_function_musig_sha256_tagged(secp256k1_sha384 *sha) {
    static const unsigned char tag[] = {'M', 'u', 'S', 'i', 'g', '/', 'n', 'o', 'n', 'c', 'e'};
    secp256k1_sha384_initialize_tagged(NULL, sha, tag, sizeof(tag));
}

static void secp256k1_musig_compute_noncehash_sha256_tagged(secp256k1_sha384 *sha) {
    static const unsigned char tag[] = {'M', 'u', 'S', 'i', 'g', '/', 'n', 'o', 'n', 'c', 'e', 'c', 'o', 'e', 'f'};
    secp256k1_sha384_initialize_tagged(NULL, sha, tag, sizeof(tag));
}

#endif /* SECP256K1_MODULE_MUSIG_MAIN_K384_H */
