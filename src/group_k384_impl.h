/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_GROUP_K384_IMPL_H
#define SECP256K1_GROUP_K384_IMPL_H

/* The generator and the curve constant of the 384-bit curve. group_impl.h
 * includes this file in place of the definitions for secp256k1. */

/** Generator of the 384-bit curve: the point with x = 1 and odd y. */
#define SECP256K1_G SECP256K1_GE_CONST12(\
    0x00000000, 0x00000000, 0x00000000, 0x00000000,\
    0x00000000, 0x00000000, 0x00000000, 0x00000000,\
    0x00000000, 0x00000000, 0x00000000, 0x00000001,\
    0x74ca6fba, 0x6612e219, 0xb7e2e110, 0x0ca93b9c,\
    0xa808c90a, 0x692df81d, 0x671c842f, 0xceeaed94,\
    0x22614bee, 0x9aece325, 0x69bd9f8e, 0x6eef0065\
)

#if defined(EXHAUSTIVE_TEST_ORDER)
#  error "The exhaustive tests are not implemented for this curve yet"
#else

static const secp256k1_ge secp256k1_ge_const_g = SECP256K1_G;
#define SECP256K1_B 7

#endif

#endif /* SECP256K1_GROUP_K384_IMPL_H */
