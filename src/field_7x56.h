/***********************************************************************
 * Copyright (c) 2013, 2014 Pieter Wuille                              *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_FIELD_7X56_REPR_H
#define SECP256K1_FIELD_7X56_REPR_H

#include <stdint.h>

/** This field implementation represents the value as 7 uint64_t limbs in base
 *  2^56. It is the code of field_5x52.h with wider limbs, for a 384-bit field. */
typedef struct {
   /* A field element f represents the sum(i=0..6, f.n[i] << (i*56)) mod p,
    * where p is the field modulus, 2^384 - 225114369.
    *
    * The individual limbs f.n[i] can exceed 2^56; the field's magnitude roughly
    * corresponds to how much excess is allowed. The value
    * sum(i=0..6, f.n[i] << (i*56)) may exceed p, unless the field element is
    * normalized. */
    uint64_t n[7];
    /*
     * Magnitude m requires:
     *     n[i] <= 2 * m * (2^56 - 1) for i=0..5
     *     n[6] <= 2 * m * (2^48 - 1)
     *
     * Normalized requires:
     *     n[i] <= (2^56 - 1) for i=0..5
     *     sum(i=0..6, n[i] << (i*56)) < p
     *     (together these imply n[6] <= 2^48 - 1)
     */
    SECP256K1_FE_VERIFY_FIELDS
} secp256k1_fe;

/* Unpacks a constant given as 12 32-bit words into a overlapping multi-limbed FE element. */
#define SECP256K1_FE_CONST12_INNER(d11, d10, d9, d8, d7, d6, d5, d4, d3, d2, d1, d0) { \
    (d0) | (((uint64_t)(d1) & 0xFFFFFFUL) << 32), \
    ((uint64_t)(d1) >> 24) | (((uint64_t)(d2)) << 8) | (((uint64_t)(d3) & 0xFFFFUL) << 40), \
    ((uint64_t)(d3) >> 16) | (((uint64_t)(d4)) << 16) | (((uint64_t)(d5) & 0xFFUL) << 48), \
    ((uint64_t)(d5) >> 8) | (((uint64_t)(d6)) << 24), \
    (d7) | (((uint64_t)(d8) & 0xFFFFFFUL) << 32), \
    ((uint64_t)(d8) >> 24) | (((uint64_t)(d9)) << 8) | (((uint64_t)(d10) & 0xFFFFUL) << 40), \
    ((uint64_t)(d10) >> 16) | (((uint64_t)(d11)) << 16) \
}

/* The same for a constant below 2^256, given as 8 32-bit words. */
#define SECP256K1_FE_CONST_INNER(d7, d6, d5, d4, d3, d2, d1, d0) \
    SECP256K1_FE_CONST12_INNER(0, 0, 0, 0, (d7), (d6), (d5), (d4), (d3), (d2), (d1), (d0))

typedef struct {
    uint64_t n[6];
} secp256k1_fe_storage;

#define SECP256K1_FE_STORAGE_CONST12(d11, d10, d9, d8, d7, d6, d5, d4, d3, d2, d1, d0) {{ \
    (d0) | (((uint64_t)(d1)) << 32), \
    (d2) | (((uint64_t)(d3)) << 32), \
    (d4) | (((uint64_t)(d5)) << 32), \
    (d6) | (((uint64_t)(d7)) << 32), \
    (d8) | (((uint64_t)(d9)) << 32), \
    (d10) | (((uint64_t)(d11)) << 32) \
}}

#define SECP256K1_FE_STORAGE_CONST(d7, d6, d5, d4, d3, d2, d1, d0) \
    SECP256K1_FE_STORAGE_CONST12(0, 0, 0, 0, (d7), (d6), (d5), (d4), (d3), (d2), (d1), (d0))

#define SECP256K1_FE_STORAGE_CONST_GET(d) \
    (uint32_t)(d.n[5] >> 32), (uint32_t)d.n[5], \
    (uint32_t)(d.n[4] >> 32), (uint32_t)d.n[4], \
    (uint32_t)(d.n[3] >> 32), (uint32_t)d.n[3], \
    (uint32_t)(d.n[2] >> 32), (uint32_t)d.n[2], \
    (uint32_t)(d.n[1] >> 32), (uint32_t)d.n[1], \
    (uint32_t)(d.n[0] >> 32), (uint32_t)d.n[0]

#endif /* SECP256K1_FIELD_7X56_REPR_H */
