/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_GROUP_K384_H
#define SECP256K1_GROUP_K384_H

/* Macros for group element constants of the 384-bit curve, where a coordinate
 * has 12 words of 32 bits. The arguments are x11..x0 followed by y11..y0. */

#define SECP256K1_GE_CONST12(x11, x10, x9, x8, x7, x6, x5, x4, x3, x2, x1, x0, y11, y10, y9, y8, y7, y6, y5, y4, y3, y2, y1, y0) {SECP256K1_FE_CONST12((x11),(x10),(x9),(x8),(x7),(x6),(x5),(x4),(x3),(x2),(x1),(x0)), SECP256K1_FE_CONST12((y11),(y10),(y9),(y8),(y7),(y6),(y5),(y4),(y3),(y2),(y1),(y0)), 0}

#define SECP256K1_GEJ_CONST12(x11, x10, x9, x8, x7, x6, x5, x4, x3, x2, x1, x0, y11, y10, y9, y8, y7, y6, y5, y4, y3, y2, y1, y0) {SECP256K1_FE_CONST12((x11),(x10),(x9),(x8),(x7),(x6),(x5),(x4),(x3),(x2),(x1),(x0)), SECP256K1_FE_CONST12((y11),(y10),(y9),(y8),(y7),(y6),(y5),(y4),(y3),(y2),(y1),(y0)), SECP256K1_FE_CONST(0, 0, 0, 0, 0, 0, 0, 1), 0}

#define SECP256K1_GE_STORAGE_CONST12(x11, x10, x9, x8, x7, x6, x5, x4, x3, x2, x1, x0, y11, y10, y9, y8, y7, y6, y5, y4, y3, y2, y1, y0) {SECP256K1_FE_STORAGE_CONST12((x11),(x10),(x9),(x8),(x7),(x6),(x5),(x4),(x3),(x2),(x1),(x0)), SECP256K1_FE_STORAGE_CONST12((y11),(y10),(y9),(y8),(y7),(y6),(y5),(y4),(y3),(y2),(y1),(y0))}

/* With the macro for 16 words the precomputed tables of secp256k1 would
 * compile into a build for this curve, each coordinate extended by zeros. */
#undef SECP256K1_GE_STORAGE_CONST

#endif /* SECP256K1_GROUP_K384_H */
