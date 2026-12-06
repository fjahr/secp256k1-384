/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_FIELD_K384_IMPL_H
#define SECP256K1_FIELD_K384_IMPL_H

#include "field.h"
#include "util.h"

/* This file holds the field code that depends on the prime 2^384 - 225114369
 * but not on how field elements are represented. */

static int secp256k1_fe_sqrt(secp256k1_fe * SECP256K1_RESTRICT r, const secp256k1_fe * SECP256K1_RESTRICT a) {
    /** Given that p is congruent to 3 mod 4, we can compute the square root of
     *  a mod p as the (p+1)/4'th power of a.
     *
     *  As (p+1)/4 is an even number, it will have the same result for a and for
     *  (-a). Only one of these two numbers actually has a square root however,
     *  so we test at the end by squaring and comparing to the input.
     *  Also because (p+1)/4 is an even number, the computed square root is
     *  itself always a square (a ** ((p+1)/4) is the square of a ** ((p+1)/8)).
     */
    secp256k1_fe x2, x3, x5, x10, x11, x22, x44, x88, x89, x178, x356, t1;
    int j, ret;

    VERIFY_CHECK(r != a);
    SECP256K1_FE_VERIFY(a);
    SECP256K1_FE_VERIFY_MAGNITUDE(a, 8);

    /** The binary representation of (p + 1)/4 is a block of 356 ones followed by
     *  00101001010100000111000000. Use an addition chain to calculate 2^n - 1
     *  for the block lengths 3 and 356:
     *  1, 2, [3], 5, 10, 11, 22, 44, 88, 89, 178, [356]
     */

    secp256k1_fe_sqr(&x2, a);
    secp256k1_fe_mul(&x2, &x2, a);

    secp256k1_fe_sqr(&x3, &x2);
    secp256k1_fe_mul(&x3, &x3, a);

    x5 = x3;
    for (j=0; j<2; j++) {
        secp256k1_fe_sqr(&x5, &x5);
    }
    secp256k1_fe_mul(&x5, &x5, &x2);

    x10 = x5;
    for (j=0; j<5; j++) {
        secp256k1_fe_sqr(&x10, &x10);
    }
    secp256k1_fe_mul(&x10, &x10, &x5);

    x11 = x10;
    secp256k1_fe_sqr(&x11, &x11);
    secp256k1_fe_mul(&x11, &x11, a);

    x22 = x11;
    for (j=0; j<11; j++) {
        secp256k1_fe_sqr(&x22, &x22);
    }
    secp256k1_fe_mul(&x22, &x22, &x11);

    x44 = x22;
    for (j=0; j<22; j++) {
        secp256k1_fe_sqr(&x44, &x44);
    }
    secp256k1_fe_mul(&x44, &x44, &x22);

    x88 = x44;
    for (j=0; j<44; j++) {
        secp256k1_fe_sqr(&x88, &x88);
    }
    secp256k1_fe_mul(&x88, &x88, &x44);

    x89 = x88;
    secp256k1_fe_sqr(&x89, &x89);
    secp256k1_fe_mul(&x89, &x89, a);

    x178 = x89;
    for (j=0; j<89; j++) {
        secp256k1_fe_sqr(&x178, &x178);
    }
    secp256k1_fe_mul(&x178, &x178, &x89);

    x356 = x178;
    for (j=0; j<178; j++) {
        secp256k1_fe_sqr(&x356, &x356);
    }
    secp256k1_fe_mul(&x356, &x356, &x178);

    /* The final result is then assembled using a sliding window over the remaining bits. */

    t1 = x356;
    for (j=0; j<3; j++) {
        secp256k1_fe_sqr(&t1, &t1);
    }
    secp256k1_fe_mul(&t1, &t1, a);
    for (j=0; j<2; j++) {
        secp256k1_fe_sqr(&t1, &t1);
    }
    secp256k1_fe_mul(&t1, &t1, a);
    for (j=0; j<3; j++) {
        secp256k1_fe_sqr(&t1, &t1);
    }
    secp256k1_fe_mul(&t1, &t1, a);
    for (j=0; j<2; j++) {
        secp256k1_fe_sqr(&t1, &t1);
    }
    secp256k1_fe_mul(&t1, &t1, a);
    for (j=0; j<2; j++) {
        secp256k1_fe_sqr(&t1, &t1);
    }
    secp256k1_fe_mul(&t1, &t1, a);
    for (j=0; j<8; j++) {
        secp256k1_fe_sqr(&t1, &t1);
    }
    secp256k1_fe_mul(&t1, &t1, &x3);
    for (j=0; j<5; j++) {
        secp256k1_fe_sqr(&t1, &t1);
    }
    secp256k1_fe_sqr(r, &t1);

    /* Check that a square root was actually calculated */

    secp256k1_fe_sqr(&t1, r);
    ret = secp256k1_fe_equal(&t1, a);

#ifdef VERIFY
    if (!ret) {
        secp256k1_fe_negate(&t1, &t1, 1);
        secp256k1_fe_normalize_var(&t1);
        VERIFY_CHECK(secp256k1_fe_equal(&t1, a));
    }
#endif
    return ret;
}

#endif /* SECP256K1_FIELD_K384_IMPL_H */
