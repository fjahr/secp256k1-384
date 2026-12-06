/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_FIELD_K384_H
#define SECP256K1_FIELD_K384_H

/* This file holds the macros for field constants and the field constants for
 * the prime p = 2^384 - 225114369. It is included by field.h in place of the
 * definitions for secp256k1. */

#ifdef VERIFY
/* Magnitude and normalized value for constants. */
#define SECP256K1_FE_VERIFY_CONST12(d11, d10, d9, d8, d7, d6, d5, d4, d3, d2, d1, d0) \
    /* Magnitude is 0 for constant 0; 1 otherwise. */ \
    , (((d11) | (d10) | (d9) | (d8) | (d7) | (d6) | (d5) | (d4) | (d3) | (d2) | (d1) | (d0)) != 0) \
    /* Normalized is 1 unless sum(d_i<<(32*i) for i=0..11) exceeds field modulus. */ \
    , (!(((d11) & (d10) & (d9) & (d8) & (d7) & (d6) & (d5) & (d4) & (d3) & (d2) & (d1)) == 0xfffffffful && ((d0) >= 0xf29506fful)))
#else
#define SECP256K1_FE_VERIFY_CONST12(d11, d10, d9, d8, d7, d6, d5, d4, d3, d2, d1, d0)
#endif

/** This expands to an initializer for a secp256k1_fe valued sum((i*32) * d_i, i=0..11) mod p.
 *
 * It has magnitude 1, unless d_i are all 0, in which case the magnitude is 0.
 * It is normalized, unless sum(2^(i*32) * d_i, i=0..11) >= p.
 *
 * SECP256K1_FE_CONST12_INNER is provided by the implementation.
 */
#define SECP256K1_FE_CONST12(d11, d10, d9, d8, d7, d6, d5, d4, d3, d2, d1, d0) {SECP256K1_FE_CONST12_INNER((d11), (d10), (d9), (d8), (d7), (d6), (d5), (d4), (d3), (d2), (d1), (d0)) SECP256K1_FE_VERIFY_CONST12((d11), (d10), (d9), (d8), (d7), (d6), (d5), (d4), (d3), (d2), (d1), (d0)) }

/** The same for a value below 2^256, given as 8 words. */
#define SECP256K1_FE_CONST(d7, d6, d5, d4, d3, d2, d1, d0) SECP256K1_FE_CONST12(0, 0, 0, 0, (d7), (d6), (d5), (d4), (d3), (d2), (d1), (d0))

static const secp256k1_fe secp256k1_fe_one = SECP256K1_FE_CONST(0, 0, 0, 0, 0, 0, 0, 1);
static const secp256k1_fe secp256k1_const_beta = SECP256K1_FE_CONST12(
    0x7096ecceul, 0xfa2057c8ul, 0x5292100cul, 0xf31e330dul,
    0x82ba2e5aul, 0x7fa3ed0dul, 0x44a178f2ul, 0x7282f01bul,
    0x4b1ac1a1ul, 0x7616e576ul, 0x47a1cf30ul, 0xefa78cfcul
);

#endif /* SECP256K1_FIELD_K384_H */
