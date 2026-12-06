/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_MODULE_ELLSWIFT_MAIN_K384_H
#define SECP256K1_MODULE_ELLSWIFT_MAIN_K384_H

/* The constants and tagged hashes of ElligatorSwift for the 384-bit curve.
 * main_impl.h includes this file in place of its constants for secp256k1.
 *
 * The map itself is the one of main_impl.h. It works for every curve
 * y^2 = x^3 + 7 of odd order over a field in which -3 is a square, which the
 * prime of the 384-bit curve provides because it is 1 modulo 3. An encoding
 * is 96 bytes long. No specification exists for this variant.
 *
 * As for secp256k1, the square root c0 of -3 is the one for which
 * c2 = (-c0-1)/2 equals the constant beta of the endomorphism. Then
 * c0 = 0x1ed226620bbf506f5adbdfe619c399e4fa8ba34b00b825e576bd0e1b1afa1fc969ca7cbd13d2351370bc619e1345ed06. */

/** c1 = (sqrt(-3)-1)/2 */
static const secp256k1_fe secp256k1_ellswift_c1 = SECP256K1_FE_CONST12(
    0x8f691331, 0x05dfa837, 0xad6deff3, 0x0ce1ccf2,
    0x7d45d1a5, 0x805c12f2, 0xbb5e870d, 0x8d7d0fe4,
    0xb4e53e5e, 0x89e91a89, 0xb85e30cf, 0x02ed7a02
);
/** c2 = (-sqrt(-3)-1)/2 = -(c1+1) */
static const secp256k1_fe secp256k1_ellswift_c2 = SECP256K1_FE_CONST12(
    0x7096ecce, 0xfa2057c8, 0x5292100c, 0xf31e330d,
    0x82ba2e5a, 0x7fa3ed0d, 0x44a178f2, 0x7282f01b,
    0x4b1ac1a1, 0x7616e576, 0x47a1cf30, 0xefa78cfc
);
/** c3 = (-sqrt(-3)+1)/2 = -c1 = c2+1 */
static const secp256k1_fe secp256k1_ellswift_c3 = SECP256K1_FE_CONST12(
    0x7096ecce, 0xfa2057c8, 0x5292100c, 0xf31e330d,
    0x82ba2e5a, 0x7fa3ed0d, 0x44a178f2, 0x7282f01b,
    0x4b1ac1a1, 0x7616e576, 0x47a1cf30, 0xefa78cfd
);
/** c4 = (sqrt(-3)+1)/2 = -c2 = c1+1 */
static const secp256k1_fe secp256k1_ellswift_c4 = SECP256K1_FE_CONST12(
    0x8f691331, 0x05dfa837, 0xad6deff3, 0x0ce1ccf2,
    0x7d45d1a5, 0x805c12f2, 0xbb5e870d, 0x8d7d0fe4,
    0xb4e53e5e, 0x89e91a89, 0xb85e30cf, 0x02ed7a03
);

/* The hashes that sample encodings are SHA-384 with the tags of main_impl.h.
 * SHA-384 has no midstate after a tag hash, so they hash the tag. */

static void secp256k1_ellswift_sha256_init_encode(secp256k1_sha384* hash) {
    static const unsigned char tag[] = {'s', 'e', 'c', 'p', '2', '5', '6', 'k', '1', '_', 'e', 'l', 'l', 's', 'w', 'i', 'f', 't', '_', 'e', 'n', 'c', 'o', 'd', 'e'};
    secp256k1_sha384_initialize_tagged(NULL, hash, tag, sizeof(tag));
}

static void secp256k1_ellswift_sha256_init_create(secp256k1_sha384* hash) {
    static const unsigned char tag[] = {'s', 'e', 'c', 'p', '2', '5', '6', 'k', '1', '_', 'e', 'l', 'l', 's', 'w', 'i', 'f', 't', '_', 'c', 'r', 'e', 'a', 't', 'e'};
    secp256k1_sha384_initialize_tagged(NULL, hash, tag, sizeof(tag));
}

#endif /* SECP256K1_MODULE_ELLSWIFT_MAIN_K384_H */
