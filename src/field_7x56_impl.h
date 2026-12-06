/***********************************************************************
 * Copyright (c) 2013, 2014 Pieter Wuille                              *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_FIELD_REPR_IMPL_H
#define SECP256K1_FIELD_REPR_IMPL_H

#include "checkmem.h"
#include "util.h"
#include "field.h"
#include "modinv64_7x62_impl.h"

#include "field_7x56_int128_impl.h"

#ifdef VERIFY
static void secp256k1_fe_impl_verify(const secp256k1_fe *a) {
    const uint64_t *d = a->n;
    int m = a->normalized ? 1 : 2 * a->magnitude;
   /* The field prime is 2^384 - 225114369. */
    VERIFY_CHECK(d[0] <= 0xFFFFFFFFFFFFFFULL * m);
    VERIFY_CHECK(d[1] <= 0xFFFFFFFFFFFFFFULL * m);
    VERIFY_CHECK(d[2] <= 0xFFFFFFFFFFFFFFULL * m);
    VERIFY_CHECK(d[3] <= 0xFFFFFFFFFFFFFFULL * m);
    VERIFY_CHECK(d[4] <= 0xFFFFFFFFFFFFFFULL * m);
    VERIFY_CHECK(d[5] <= 0xFFFFFFFFFFFFFFULL * m);
    VERIFY_CHECK(d[6] <= 0x00FFFFFFFFFFFFULL * m);
    if (a->normalized) {
        if ((d[6] == 0x00FFFFFFFFFFFFULL) && ((d[5] & d[4] & d[3] & d[2] & d[1]) == 0xFFFFFFFFFFFFFFULL)) {
            VERIFY_CHECK(d[0] < 0xFFFFFFF29506FFULL);
        }
    }
}
#endif

static void secp256k1_fe_impl_get_bounds(secp256k1_fe *r, int m) {
    r->n[0] = 0xFFFFFFFFFFFFFFULL * 2 * m;
    r->n[1] = 0xFFFFFFFFFFFFFFULL * 2 * m;
    r->n[2] = 0xFFFFFFFFFFFFFFULL * 2 * m;
    r->n[3] = 0xFFFFFFFFFFFFFFULL * 2 * m;
    r->n[4] = 0xFFFFFFFFFFFFFFULL * 2 * m;
    r->n[5] = 0xFFFFFFFFFFFFFFULL * 2 * m;
    r->n[6] = 0x00FFFFFFFFFFFFULL * 2 * m;
}

static void secp256k1_fe_impl_normalize(secp256k1_fe *r) {
    uint64_t t0 = r->n[0], t1 = r->n[1], t2 = r->n[2], t3 = r->n[3], t4 = r->n[4], t5 = r->n[5], t6 = r->n[6];

    /* Reduce t6 at the start so there will be at most a single carry from the first pass */
    uint64_t m;
    uint64_t x = t6 >> 48; t6 &= 0x00FFFFFFFFFFFFULL;

    /* The first pass ensures the magnitude is 1, ... */
    t0 += x * 0xD6AF901ULL;
    t1 += (t0 >> 56); t0 &= 0xFFFFFFFFFFFFFFULL;
    t2 += (t1 >> 56); t1 &= 0xFFFFFFFFFFFFFFULL; m = t1;
    t3 += (t2 >> 56); t2 &= 0xFFFFFFFFFFFFFFULL; m &= t2;
    t4 += (t3 >> 56); t3 &= 0xFFFFFFFFFFFFFFULL; m &= t3;
    t5 += (t4 >> 56); t4 &= 0xFFFFFFFFFFFFFFULL; m &= t4;
    t6 += (t5 >> 56); t5 &= 0xFFFFFFFFFFFFFFULL; m &= t5;

    /* ... except for a possible carry at bit 48 of t6 (i.e. bit 384 of the field element) */
    VERIFY_CHECK(t6 >> 49 == 0);

    /* At most a single final reduction is needed; check if the value is >= the field characteristic */
    x = (t6 >> 48) | ((t6 == 0x00FFFFFFFFFFFFULL) & (m == 0xFFFFFFFFFFFFFFULL)
        & (t0 >= 0xFFFFFFF29506FFULL));

    /* Apply the final reduction (for constant-time behaviour, we do it always) */
    t0 += x * 0xD6AF901ULL;
    t1 += (t0 >> 56); t0 &= 0xFFFFFFFFFFFFFFULL;
    t2 += (t1 >> 56); t1 &= 0xFFFFFFFFFFFFFFULL;
    t3 += (t2 >> 56); t2 &= 0xFFFFFFFFFFFFFFULL;
    t4 += (t3 >> 56); t3 &= 0xFFFFFFFFFFFFFFULL;
    t5 += (t4 >> 56); t4 &= 0xFFFFFFFFFFFFFFULL;
    t6 += (t5 >> 56); t5 &= 0xFFFFFFFFFFFFFFULL;

    /* If t6 didn't carry to bit 48 already, then it should have after any final reduction */
    VERIFY_CHECK(t6 >> 48 == x);

    /* Mask off the possible multiple of 2^384 from the final reduction */
    t6 &= 0x00FFFFFFFFFFFFULL;

    r->n[0] = t0; r->n[1] = t1; r->n[2] = t2; r->n[3] = t3; r->n[4] = t4; r->n[5] = t5; r->n[6] = t6;
}

static void secp256k1_fe_impl_normalize_weak(secp256k1_fe *r) {
    uint64_t t0 = r->n[0], t1 = r->n[1], t2 = r->n[2], t3 = r->n[3], t4 = r->n[4], t5 = r->n[5], t6 = r->n[6];

    /* Reduce t6 at the start so there will be at most a single carry from the first pass */
    uint64_t x = t6 >> 48; t6 &= 0x00FFFFFFFFFFFFULL;

    /* The first pass ensures the magnitude is 1, ... */
    t0 += x * 0xD6AF901ULL;
    t1 += (t0 >> 56); t0 &= 0xFFFFFFFFFFFFFFULL;
    t2 += (t1 >> 56); t1 &= 0xFFFFFFFFFFFFFFULL;
    t3 += (t2 >> 56); t2 &= 0xFFFFFFFFFFFFFFULL;
    t4 += (t3 >> 56); t3 &= 0xFFFFFFFFFFFFFFULL;
    t5 += (t4 >> 56); t4 &= 0xFFFFFFFFFFFFFFULL;
    t6 += (t5 >> 56); t5 &= 0xFFFFFFFFFFFFFFULL;

    /* ... except for a possible carry at bit 48 of t6 (i.e. bit 384 of the field element) */
    VERIFY_CHECK(t6 >> 49 == 0);

    r->n[0] = t0; r->n[1] = t1; r->n[2] = t2; r->n[3] = t3; r->n[4] = t4; r->n[5] = t5; r->n[6] = t6;
}

static void secp256k1_fe_impl_normalize_var(secp256k1_fe *r) {
    uint64_t t0 = r->n[0], t1 = r->n[1], t2 = r->n[2], t3 = r->n[3], t4 = r->n[4], t5 = r->n[5], t6 = r->n[6];

    /* Reduce t6 at the start so there will be at most a single carry from the first pass */
    uint64_t m;
    uint64_t x = t6 >> 48; t6 &= 0x00FFFFFFFFFFFFULL;

    /* The first pass ensures the magnitude is 1, ... */
    t0 += x * 0xD6AF901ULL;
    t1 += (t0 >> 56); t0 &= 0xFFFFFFFFFFFFFFULL;
    t2 += (t1 >> 56); t1 &= 0xFFFFFFFFFFFFFFULL; m = t1;
    t3 += (t2 >> 56); t2 &= 0xFFFFFFFFFFFFFFULL; m &= t2;
    t4 += (t3 >> 56); t3 &= 0xFFFFFFFFFFFFFFULL; m &= t3;
    t5 += (t4 >> 56); t4 &= 0xFFFFFFFFFFFFFFULL; m &= t4;
    t6 += (t5 >> 56); t5 &= 0xFFFFFFFFFFFFFFULL; m &= t5;

    /* ... except for a possible carry at bit 48 of t6 (i.e. bit 384 of the field element) */
    VERIFY_CHECK(t6 >> 49 == 0);

    /* At most a single final reduction is needed; check if the value is >= the field characteristic */
    x = (t6 >> 48) | ((t6 == 0x00FFFFFFFFFFFFULL) & (m == 0xFFFFFFFFFFFFFFULL)
        & (t0 >= 0xFFFFFFF29506FFULL));

    if (x) {
        t0 += 0xD6AF901ULL;
        t1 += (t0 >> 56); t0 &= 0xFFFFFFFFFFFFFFULL;
        t2 += (t1 >> 56); t1 &= 0xFFFFFFFFFFFFFFULL;
        t3 += (t2 >> 56); t2 &= 0xFFFFFFFFFFFFFFULL;
        t4 += (t3 >> 56); t3 &= 0xFFFFFFFFFFFFFFULL;
        t5 += (t4 >> 56); t4 &= 0xFFFFFFFFFFFFFFULL;
        t6 += (t5 >> 56); t5 &= 0xFFFFFFFFFFFFFFULL;

        /* If t6 didn't carry to bit 48 already, then it should have after any final reduction */
        VERIFY_CHECK(t6 >> 48 == x);

        /* Mask off the possible multiple of 2^384 from the final reduction */
        t6 &= 0x00FFFFFFFFFFFFULL;
    }

    r->n[0] = t0; r->n[1] = t1; r->n[2] = t2; r->n[3] = t3; r->n[4] = t4; r->n[5] = t5; r->n[6] = t6;
}

static int secp256k1_fe_impl_normalizes_to_zero(const secp256k1_fe *r) {
    uint64_t t0 = r->n[0], t1 = r->n[1], t2 = r->n[2], t3 = r->n[3], t4 = r->n[4], t5 = r->n[5], t6 = r->n[6];

    /* z0 tracks a possible raw value of 0, z1 tracks a possible raw value of P */
    uint64_t z0, z1;

    /* Reduce t6 at the start so there will be at most a single carry from the first pass */
    uint64_t x = t6 >> 48; t6 &= 0x00FFFFFFFFFFFFULL;

    /* The first pass ensures the magnitude is 1, ... */
    t0 += x * 0xD6AF901ULL;
    t1 += (t0 >> 56); t0 &= 0xFFFFFFFFFFFFFFULL; z0  = t0; z1  = t0 ^ 0xD6AF900ULL;
    t2 += (t1 >> 56); t1 &= 0xFFFFFFFFFFFFFFULL; z0 |= t1; z1 &= t1;
    t3 += (t2 >> 56); t2 &= 0xFFFFFFFFFFFFFFULL; z0 |= t2; z1 &= t2;
    t4 += (t3 >> 56); t3 &= 0xFFFFFFFFFFFFFFULL; z0 |= t3; z1 &= t3;
    t5 += (t4 >> 56); t4 &= 0xFFFFFFFFFFFFFFULL; z0 |= t4; z1 &= t4;
    t6 += (t5 >> 56); t5 &= 0xFFFFFFFFFFFFFFULL; z0 |= t5; z1 &= t5;
                                                 z0 |= t6; z1 &= t6 ^ 0xFF000000000000ULL;

    /* ... except for a possible carry at bit 48 of t6 (i.e. bit 384 of the field element) */
    VERIFY_CHECK(t6 >> 49 == 0);

    return (z0 == 0) | (z1 == 0xFFFFFFFFFFFFFFULL);
}

static int secp256k1_fe_impl_normalizes_to_zero_var(const secp256k1_fe *r) {
    uint64_t t0, t1, t2, t3, t4, t5, t6;
    uint64_t z0, z1;
    uint64_t x;

    t0 = r->n[0];
    t6 = r->n[6];

    /* Reduce t6 at the start so there will be at most a single carry from the first pass */
    x = t6 >> 48;

    /* The first pass ensures the magnitude is 1, ... */
    t0 += x * 0xD6AF901ULL;

    /* z0 tracks a possible raw value of 0, z1 tracks a possible raw value of P */
    z0 = t0 & 0xFFFFFFFFFFFFFFULL;
    z1 = z0 ^ 0xD6AF900ULL;

    /* Fast return path should catch the majority of cases */
    if ((z0 != 0ULL) & (z1 != 0xFFFFFFFFFFFFFFULL)) {
        return 0;
    }

    t1 = r->n[1];
    t2 = r->n[2];
    t3 = r->n[3];
    t4 = r->n[4];
    t5 = r->n[5];

    t6 &= 0x00FFFFFFFFFFFFULL;

    t1 += (t0 >> 56);
    t2 += (t1 >> 56); t1 &= 0xFFFFFFFFFFFFFFULL; z0 |= t1; z1 &= t1;
    t3 += (t2 >> 56); t2 &= 0xFFFFFFFFFFFFFFULL; z0 |= t2; z1 &= t2;
    t4 += (t3 >> 56); t3 &= 0xFFFFFFFFFFFFFFULL; z0 |= t3; z1 &= t3;
    t5 += (t4 >> 56); t4 &= 0xFFFFFFFFFFFFFFULL; z0 |= t4; z1 &= t4;
    t6 += (t5 >> 56); t5 &= 0xFFFFFFFFFFFFFFULL; z0 |= t5; z1 &= t5;
                                                 z0 |= t6; z1 &= t6 ^ 0xFF000000000000ULL;

    /* ... except for a possible carry at bit 48 of t6 (i.e. bit 384 of the field element) */
    VERIFY_CHECK(t6 >> 49 == 0);

    return (z0 == 0) | (z1 == 0xFFFFFFFFFFFFFFULL);
}

SECP256K1_INLINE static void secp256k1_fe_impl_set_int_unchecked(secp256k1_fe *r, int a) {
    r->n[0] = a;
    r->n[1] = r->n[2] = r->n[3] = r->n[4] = r->n[5] = r->n[6] = 0;
}

SECP256K1_INLINE static int secp256k1_fe_impl_is_zero(const secp256k1_fe *a) {
    const uint64_t *t = a->n;
    return (t[0] | t[1] | t[2] | t[3] | t[4] | t[5] | t[6]) == 0;
}

SECP256K1_INLINE static int secp256k1_fe_impl_is_odd(const secp256k1_fe *a) {
    return a->n[0] & 1;
}

static int secp256k1_fe_impl_cmp_var(const secp256k1_fe *a, const secp256k1_fe *b) {
    int i;
    for (i = 6; i >= 0; i--) {
        if (a->n[i] > b->n[i]) {
            return 1;
        }
        if (a->n[i] < b->n[i]) {
            return -1;
        }
    }
    return 0;
}

static void secp256k1_fe_impl_set_b32_mod(secp256k1_fe *r, const unsigned char *a) {
    r->n[0] = (uint64_t)a[47]
            | ((uint64_t)a[46] << 8)
            | ((uint64_t)a[45] << 16)
            | ((uint64_t)a[44] << 24)
            | ((uint64_t)a[43] << 32)
            | ((uint64_t)a[42] << 40)
            | ((uint64_t)a[41] << 48);
    r->n[1] = (uint64_t)a[40]
            | ((uint64_t)a[39] << 8)
            | ((uint64_t)a[38] << 16)
            | ((uint64_t)a[37] << 24)
            | ((uint64_t)a[36] << 32)
            | ((uint64_t)a[35] << 40)
            | ((uint64_t)a[34] << 48);
    r->n[2] = (uint64_t)a[33]
            | ((uint64_t)a[32] << 8)
            | ((uint64_t)a[31] << 16)
            | ((uint64_t)a[30] << 24)
            | ((uint64_t)a[29] << 32)
            | ((uint64_t)a[28] << 40)
            | ((uint64_t)a[27] << 48);
    r->n[3] = (uint64_t)a[26]
            | ((uint64_t)a[25] << 8)
            | ((uint64_t)a[24] << 16)
            | ((uint64_t)a[23] << 24)
            | ((uint64_t)a[22] << 32)
            | ((uint64_t)a[21] << 40)
            | ((uint64_t)a[20] << 48);
    r->n[4] = (uint64_t)a[19]
            | ((uint64_t)a[18] << 8)
            | ((uint64_t)a[17] << 16)
            | ((uint64_t)a[16] << 24)
            | ((uint64_t)a[15] << 32)
            | ((uint64_t)a[14] << 40)
            | ((uint64_t)a[13] << 48);
    r->n[5] = (uint64_t)a[12]
            | ((uint64_t)a[11] << 8)
            | ((uint64_t)a[10] << 16)
            | ((uint64_t)a[9] << 24)
            | ((uint64_t)a[8] << 32)
            | ((uint64_t)a[7] << 40)
            | ((uint64_t)a[6] << 48);
    r->n[6] = (uint64_t)a[5]
            | ((uint64_t)a[4] << 8)
            | ((uint64_t)a[3] << 16)
            | ((uint64_t)a[2] << 24)
            | ((uint64_t)a[1] << 32)
            | ((uint64_t)a[0] << 40);
}

static int secp256k1_fe_impl_set_b32_limit(secp256k1_fe *r, const unsigned char *a) {
    secp256k1_fe_impl_set_b32_mod(r, a);
    return !((r->n[6] == 0x00FFFFFFFFFFFFULL) & ((r->n[5] & r->n[4] & r->n[3] & r->n[2] & r->n[1]) == 0xFFFFFFFFFFFFFFULL) & (r->n[0] >= 0xFFFFFFF29506FFULL));
}

/** Convert a field element to a 48-byte big endian value. Requires the input to be normalized */
static void secp256k1_fe_impl_get_b32(unsigned char *r, const secp256k1_fe *a) {
    secp256k1_write_be64(&r[0], (a->n[6] << 16) | (a->n[5] >> 40));
    secp256k1_write_be64(&r[8], (a->n[5] << 24) | (a->n[4] >> 32));
    secp256k1_write_be64(&r[16], (a->n[4] << 32) | (a->n[3] >> 24));
    secp256k1_write_be64(&r[24], (a->n[3] << 40) | (a->n[2] >> 16));
    secp256k1_write_be64(&r[32], (a->n[2] << 48) | (a->n[1] >> 8));
    secp256k1_write_be64(&r[40], (a->n[1] << 56) | a->n[0]);
}

SECP256K1_INLINE static void secp256k1_fe_impl_negate_unchecked(secp256k1_fe *r, const secp256k1_fe *a, int m) {
    /* For all legal values of m (0..31), the following properties hold: */
    VERIFY_CHECK(0xFFFFFFF29506FFULL * 2 * (m + 1) >= 0xFFFFFFFFFFFFFFULL * 2 * m);
    VERIFY_CHECK(0xFFFFFFFFFFFFFFULL * 2 * (m + 1) >= 0xFFFFFFFFFFFFFFULL * 2 * m);
    VERIFY_CHECK(0x00FFFFFFFFFFFFULL * 2 * (m + 1) >= 0x00FFFFFFFFFFFFULL * 2 * m);

    /* Due to the properties above, the left hand in the subtractions below is never less than
     * the right hand. */
    r->n[0] = 0xFFFFFFF29506FFULL * 2 * (m + 1) - a->n[0];
    r->n[1] = 0xFFFFFFFFFFFFFFULL * 2 * (m + 1) - a->n[1];
    r->n[2] = 0xFFFFFFFFFFFFFFULL * 2 * (m + 1) - a->n[2];
    r->n[3] = 0xFFFFFFFFFFFFFFULL * 2 * (m + 1) - a->n[3];
    r->n[4] = 0xFFFFFFFFFFFFFFULL * 2 * (m + 1) - a->n[4];
    r->n[5] = 0xFFFFFFFFFFFFFFULL * 2 * (m + 1) - a->n[5];
    r->n[6] = 0x00FFFFFFFFFFFFULL * 2 * (m + 1) - a->n[6];
}

SECP256K1_INLINE static void secp256k1_fe_impl_mul_int_unchecked(secp256k1_fe *r, int a) {
    r->n[0] *= a;
    r->n[1] *= a;
    r->n[2] *= a;
    r->n[3] *= a;
    r->n[4] *= a;
    r->n[5] *= a;
    r->n[6] *= a;
}

SECP256K1_INLINE static void secp256k1_fe_impl_add_int(secp256k1_fe *r, int a) {
    r->n[0] += a;
}

SECP256K1_INLINE static void secp256k1_fe_impl_add(secp256k1_fe *r, const secp256k1_fe *a) {
    r->n[0] += a->n[0];
    r->n[1] += a->n[1];
    r->n[2] += a->n[2];
    r->n[3] += a->n[3];
    r->n[4] += a->n[4];
    r->n[5] += a->n[5];
    r->n[6] += a->n[6];
}

SECP256K1_FORCE_INLINE static void secp256k1_fe_impl_mul(secp256k1_fe *r, const secp256k1_fe *a, const secp256k1_fe * SECP256K1_RESTRICT b) {
    secp256k1_fe_mul_inner(r->n, a->n, b->n);
}

SECP256K1_FORCE_INLINE static void secp256k1_fe_impl_sqr(secp256k1_fe *r, const secp256k1_fe *a) {
    secp256k1_fe_sqr_inner(r->n, a->n);
}

SECP256K1_INLINE static void secp256k1_fe_impl_cmov(secp256k1_fe *r, const secp256k1_fe *a, int flag) {
    uint64_t mask0, mask1;
    volatile int vflag = flag;
    VERIFY_CHECK(flag == 0 || flag == 1);
    SECP256K1_CHECKMEM_CHECK_VERIFY(r->n, sizeof(r->n));
    mask0 = vflag + ~((uint64_t)0);
    mask1 = ~mask0;
    r->n[0] = (r->n[0] & mask0) | (a->n[0] & mask1);
    r->n[1] = (r->n[1] & mask0) | (a->n[1] & mask1);
    r->n[2] = (r->n[2] & mask0) | (a->n[2] & mask1);
    r->n[3] = (r->n[3] & mask0) | (a->n[3] & mask1);
    r->n[4] = (r->n[4] & mask0) | (a->n[4] & mask1);
    r->n[5] = (r->n[5] & mask0) | (a->n[5] & mask1);
    r->n[6] = (r->n[6] & mask0) | (a->n[6] & mask1);
}

static SECP256K1_INLINE void secp256k1_fe_impl_half(secp256k1_fe *r) {
    uint64_t t0 = r->n[0], t1 = r->n[1], t2 = r->n[2], t3 = r->n[3], t4 = r->n[4], t5 = r->n[5], t6 = r->n[6];
    uint64_t one = (uint64_t)1;
    uint64_t mask = -(t0 & one) >> 8;

    /* Bounds analysis (over the rationals).
     *
     * Let m = r->magnitude
     *     C = 0xFFFFFFFFFFFFFFULL * 2
     *     D = 0x00FFFFFFFFFFFFULL * 2
     *
     * Initial bounds: t0..t5 <= C * m
     *                     t6 <= D * m
     */

    t0 += 0xFFFFFFF29506FFULL & mask;
    t1 += mask;
    t2 += mask;
    t3 += mask;
    t4 += mask;
    t5 += mask;
    t6 += mask >> 8;

    VERIFY_CHECK((t0 & one) == 0);

    /* t0..t5: added <= C/2
     *     t6: added <= D/2
     *
     * Current bounds: t0..t5 <= C * (m + 1/2)
     *                     t6 <= D * (m + 1/2)
     */

    r->n[0] = (t0 >> 1) + ((t1 & one) << 55);
    r->n[1] = (t1 >> 1) + ((t2 & one) << 55);
    r->n[2] = (t2 >> 1) + ((t3 & one) << 55);
    r->n[3] = (t3 >> 1) + ((t4 & one) << 55);
    r->n[4] = (t4 >> 1) + ((t5 & one) << 55);
    r->n[5] = (t5 >> 1) + ((t6 & one) << 55);
    r->n[6] = (t6 >> 1);

    /* t0..t5: shifted right and added <= C/4 + 1/2
     *     t6: shifted right
     *
     * Current bounds: t0..t5 <= C * (m/2 + 1/2)
     *                     t6 <= D * (m/2 + 1/4)
     *
     * Therefore the output magnitude (M) has to be set such that:
     *     t0..t5: C * M >= C * (m/2 + 1/2)
     *         t6: D * M >= D * (m/2 + 1/4)
     *
     * It suffices for all limbs that, for any input magnitude m:
     *     M >= m/2 + 1/2
     *
     * and since we want the smallest such integer value for M:
     *     M == floor(m/2) + 1
     */
}

static SECP256K1_INLINE void secp256k1_fe_storage_cmov(secp256k1_fe_storage *r, const secp256k1_fe_storage *a, int flag) {
    uint64_t mask0, mask1;
    volatile int vflag = flag;
    VERIFY_CHECK(flag == 0 || flag == 1);
    SECP256K1_CHECKMEM_CHECK_VERIFY(r->n, sizeof(r->n));
    mask0 = vflag + ~((uint64_t)0);
    mask1 = ~mask0;
    r->n[0] = (r->n[0] & mask0) | (a->n[0] & mask1);
    r->n[1] = (r->n[1] & mask0) | (a->n[1] & mask1);
    r->n[2] = (r->n[2] & mask0) | (a->n[2] & mask1);
    r->n[3] = (r->n[3] & mask0) | (a->n[3] & mask1);
    r->n[4] = (r->n[4] & mask0) | (a->n[4] & mask1);
    r->n[5] = (r->n[5] & mask0) | (a->n[5] & mask1);
}

static void secp256k1_fe_impl_to_storage(secp256k1_fe_storage *r, const secp256k1_fe *a) {
    r->n[0] = a->n[0] | a->n[1] << 56;
    r->n[1] = a->n[1] >> 8 | a->n[2] << 48;
    r->n[2] = a->n[2] >> 16 | a->n[3] << 40;
    r->n[3] = a->n[3] >> 24 | a->n[4] << 32;
    r->n[4] = a->n[4] >> 32 | a->n[5] << 24;
    r->n[5] = a->n[5] >> 40 | a->n[6] << 16;
}

static SECP256K1_INLINE void secp256k1_fe_impl_from_storage(secp256k1_fe *r, const secp256k1_fe_storage *a) {
    r->n[0] = a->n[0] & 0xFFFFFFFFFFFFFFULL;
    r->n[1] = a->n[0] >> 56 | ((a->n[1] << 8) & 0xFFFFFFFFFFFFFFULL);
    r->n[2] = a->n[1] >> 48 | ((a->n[2] << 16) & 0xFFFFFFFFFFFFFFULL);
    r->n[3] = a->n[2] >> 40 | ((a->n[3] << 24) & 0xFFFFFFFFFFFFFFULL);
    r->n[4] = a->n[3] >> 32 | ((a->n[4] << 32) & 0xFFFFFFFFFFFFFFULL);
    r->n[5] = a->n[4] >> 24 | ((a->n[5] << 40) & 0xFFFFFFFFFFFFFFULL);
    r->n[6] = a->n[5] >> 16;
}

static void secp256k1_fe_from_signed62(secp256k1_fe *r, const secp256k1_modinv64_signed62 *a) {
    const uint64_t M56 = UINT64_MAX >> 8;
    const uint64_t a0 = a->v[0], a1 = a->v[1], a2 = a->v[2], a3 = a->v[3], a4 = a->v[4], a5 = a->v[5], a6 = a->v[6];

    /* The output from secp256k1_modinv64{_var} should be normalized to range [0,modulus), and
     * have limbs in [0,2^62). The modulus is < 2^384, so the top limb must be below 2^(384-62*6).
     */
    VERIFY_CHECK(a0 >> 62 == 0);
    VERIFY_CHECK(a1 >> 62 == 0);
    VERIFY_CHECK(a2 >> 62 == 0);
    VERIFY_CHECK(a3 >> 62 == 0);
    VERIFY_CHECK(a4 >> 62 == 0);
    VERIFY_CHECK(a5 >> 62 == 0);
    VERIFY_CHECK(a6 >> 12 == 0);

    r->n[0] =  a0                   & M56;
    r->n[1] = (a0 >> 56 | a1 <<  6) & M56;
    r->n[2] = (a1 >> 50 | a2 << 12) & M56;
    r->n[3] = (a2 >> 44 | a3 << 18) & M56;
    r->n[4] = (a3 >> 38 | a4 << 24) & M56;
    r->n[5] = (a4 >> 32 | a5 << 30) & M56;
    r->n[6] = (a5 >> 26 | a6 << 36);
}

static void secp256k1_fe_to_signed62(secp256k1_modinv64_signed62 *r, const secp256k1_fe *a) {
    const uint64_t M62 = UINT64_MAX >> 2;
    const uint64_t a0 = a->n[0], a1 = a->n[1], a2 = a->n[2], a3 = a->n[3], a4 = a->n[4], a5 = a->n[5], a6 = a->n[6];

    r->v[0] = (a0       | a1 << 56) & M62;
    r->v[1] = (a1 >>  6 | a2 << 50) & M62;
    r->v[2] = (a2 >> 12 | a3 << 44) & M62;
    r->v[3] = (a3 >> 18 | a4 << 38) & M62;
    r->v[4] = (a4 >> 24 | a5 << 32) & M62;
    r->v[5] = (a5 >> 30 | a6 << 26) & M62;
    r->v[6] =  a6 >> 36;
}

static const secp256k1_modinv64_modinfo secp256k1_const_modinfo_fe = {
    {{-0xD6AF901LL, 0, 0, 0, 0, 0, 4096}},
    0x361D41119039F8FFLL
};

static void secp256k1_fe_impl_inv(secp256k1_fe *r, const secp256k1_fe *x) {
    secp256k1_fe tmp = *x;
    secp256k1_modinv64_signed62 s;

    secp256k1_fe_normalize(&tmp);
    secp256k1_fe_to_signed62(&s, &tmp);
    secp256k1_modinv64(&s, &secp256k1_const_modinfo_fe);
    secp256k1_fe_from_signed62(r, &s);
}

static void secp256k1_fe_impl_inv_var(secp256k1_fe *r, const secp256k1_fe *x) {
    secp256k1_fe tmp = *x;
    secp256k1_modinv64_signed62 s;

    secp256k1_fe_normalize_var(&tmp);
    secp256k1_fe_to_signed62(&s, &tmp);
    secp256k1_modinv64_var(&s, &secp256k1_const_modinfo_fe);
    secp256k1_fe_from_signed62(r, &s);
}

static int secp256k1_fe_impl_is_square_var(const secp256k1_fe *x) {
    secp256k1_fe tmp;
    secp256k1_modinv64_signed62 s;
    int jac, ret;

    tmp = *x;
    secp256k1_fe_normalize_var(&tmp);
    /* secp256k1_jacobi64_maybe_var cannot deal with input 0. */
    if (secp256k1_fe_is_zero(&tmp)) return 1;
    secp256k1_fe_to_signed62(&s, &tmp);
    jac = secp256k1_jacobi64_maybe_var(&s, &secp256k1_const_modinfo_fe);
    if (jac == 0) {
        /* secp256k1_jacobi64_maybe_var failed to compute the Jacobi symbol. Fall back
         * to computing a square root. This should be extremely rare with random
         * input (except in VERIFY mode, where a lower iteration count is used). */
        secp256k1_fe dummy;
        ret = secp256k1_fe_sqrt(&dummy, &tmp);
    } else {
        ret = jac >= 0;
    }
    return ret;
}

#endif /* SECP256K1_FIELD_REPR_IMPL_H */
