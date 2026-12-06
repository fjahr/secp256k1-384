/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_FIELD_INNER7X56_IMPL_H
#define SECP256K1_FIELD_INNER7X56_IMPL_H

#include <stdint.h>

#include "int128.h"
#include "util.h"

#define VERIFY_BITS(x, n) VERIFY_CHECK(((x) >> (n)) == 0)
#define VERIFY_BITS_128(x, n) VERIFY_CHECK(secp256k1_u128_check_bits((x), (n)))

/* Multiplication and squaring modulo p = 2^384 - C with C = 225114369, for
 * field elements with seven limbs in base 2^56.
 *
 * Both functions work in three steps.
 *
 * 1. Compute the column sums pk = sum(a[i] * b[k-i]) for k = 0..12 and carry
 *    from each column into the next. This gives the product as 14 digits
 *    t[0..13] in base 2^56.
 * 2. Fold the upper seven digits into the lower seven. As 7 * 56 = 392 and
 *    2^392 = 2^8 * 2^384 = 2^8 * C (mod p), digit t[k+7] is multiplied by
 *    R = C << 8 and added to digit k.
 * 3. Fold what is left above bit 384 into the lowest limb with the factor C,
 *    and carry once into the second limb.
 *
 * The interleaved method of field_5x52_int128_impl.h needs fewer carries. The
 * method here has bounds that are simpler to check:
 *
 * - The limbs of the inputs are below 2^60, and the top limb is below 2^52.
 *   That is what magnitude 8 allows.
 * - A product of two limbs is below 2^120. A column has at most seven of them
 *   and a carry below 2^67, so the accumulator stays below 2^123.
 * - In step 2 a digit times R is below 2^56 * 2^36 = 2^92, so the accumulator
 *   stays below 2^93 and the carries below 2^37.
 * - The output has r[1] below 2^56 + 2^11, r[6] below 2^48 and all other limbs
 *   below 2^56. That is magnitude 1.
 */

SECP256K1_FORCE_INLINE static void secp256k1_fe_mul_inner(uint64_t *r, const uint64_t *a, const uint64_t * SECP256K1_RESTRICT b) {
    secp256k1_uint128 c;
    uint64_t t[14];
    uint64_t x;
    const uint64_t a0 = a[0], a1 = a[1], a2 = a[2], a3 = a[3], a4 = a[4], a5 = a[5], a6 = a[6];
    const uint64_t M = 0xFFFFFFFFFFFFFFULL, C = 0xD6AF901ULL, R = 0xD6AF90100ULL;

    VERIFY_BITS(a[0], 60);
    VERIFY_BITS(a[1], 60);
    VERIFY_BITS(a[2], 60);
    VERIFY_BITS(a[3], 60);
    VERIFY_BITS(a[4], 60);
    VERIFY_BITS(a[5], 60);
    VERIFY_BITS(a[6], 52);
    VERIFY_BITS(b[0], 60);
    VERIFY_BITS(b[1], 60);
    VERIFY_BITS(b[2], 60);
    VERIFY_BITS(b[3], 60);
    VERIFY_BITS(b[4], 60);
    VERIFY_BITS(b[5], 60);
    VERIFY_BITS(b[6], 52);
    VERIFY_CHECK(r != b);
    VERIFY_CHECK(a != b);

    /* Step 1: t = a * b. */
    /* p0 */
    secp256k1_u128_mul(&c, a0, b[0]);
    VERIFY_BITS_128(&c, 123);
    t[0] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    /* p1 */
    secp256k1_u128_accum_mul(&c, a0, b[1]);
    secp256k1_u128_accum_mul(&c, a1, b[0]);
    VERIFY_BITS_128(&c, 123);
    t[1] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    /* p2 */
    secp256k1_u128_accum_mul(&c, a0, b[2]);
    secp256k1_u128_accum_mul(&c, a1, b[1]);
    secp256k1_u128_accum_mul(&c, a2, b[0]);
    VERIFY_BITS_128(&c, 123);
    t[2] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    /* p3 */
    secp256k1_u128_accum_mul(&c, a0, b[3]);
    secp256k1_u128_accum_mul(&c, a1, b[2]);
    secp256k1_u128_accum_mul(&c, a2, b[1]);
    secp256k1_u128_accum_mul(&c, a3, b[0]);
    VERIFY_BITS_128(&c, 123);
    t[3] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    /* p4 */
    secp256k1_u128_accum_mul(&c, a0, b[4]);
    secp256k1_u128_accum_mul(&c, a1, b[3]);
    secp256k1_u128_accum_mul(&c, a2, b[2]);
    secp256k1_u128_accum_mul(&c, a3, b[1]);
    secp256k1_u128_accum_mul(&c, a4, b[0]);
    VERIFY_BITS_128(&c, 123);
    t[4] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    /* p5 */
    secp256k1_u128_accum_mul(&c, a0, b[5]);
    secp256k1_u128_accum_mul(&c, a1, b[4]);
    secp256k1_u128_accum_mul(&c, a2, b[3]);
    secp256k1_u128_accum_mul(&c, a3, b[2]);
    secp256k1_u128_accum_mul(&c, a4, b[1]);
    secp256k1_u128_accum_mul(&c, a5, b[0]);
    VERIFY_BITS_128(&c, 123);
    t[5] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    /* p6 */
    secp256k1_u128_accum_mul(&c, a0, b[6]);
    secp256k1_u128_accum_mul(&c, a1, b[5]);
    secp256k1_u128_accum_mul(&c, a2, b[4]);
    secp256k1_u128_accum_mul(&c, a3, b[3]);
    secp256k1_u128_accum_mul(&c, a4, b[2]);
    secp256k1_u128_accum_mul(&c, a5, b[1]);
    secp256k1_u128_accum_mul(&c, a6, b[0]);
    VERIFY_BITS_128(&c, 123);
    t[6] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    /* p7 */
    secp256k1_u128_accum_mul(&c, a1, b[6]);
    secp256k1_u128_accum_mul(&c, a2, b[5]);
    secp256k1_u128_accum_mul(&c, a3, b[4]);
    secp256k1_u128_accum_mul(&c, a4, b[3]);
    secp256k1_u128_accum_mul(&c, a5, b[2]);
    secp256k1_u128_accum_mul(&c, a6, b[1]);
    VERIFY_BITS_128(&c, 123);
    t[7] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    /* p8 */
    secp256k1_u128_accum_mul(&c, a2, b[6]);
    secp256k1_u128_accum_mul(&c, a3, b[5]);
    secp256k1_u128_accum_mul(&c, a4, b[4]);
    secp256k1_u128_accum_mul(&c, a5, b[3]);
    secp256k1_u128_accum_mul(&c, a6, b[2]);
    VERIFY_BITS_128(&c, 123);
    t[8] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    /* p9 */
    secp256k1_u128_accum_mul(&c, a3, b[6]);
    secp256k1_u128_accum_mul(&c, a4, b[5]);
    secp256k1_u128_accum_mul(&c, a5, b[4]);
    secp256k1_u128_accum_mul(&c, a6, b[3]);
    VERIFY_BITS_128(&c, 123);
    t[9] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    /* p10 */
    secp256k1_u128_accum_mul(&c, a4, b[6]);
    secp256k1_u128_accum_mul(&c, a5, b[5]);
    secp256k1_u128_accum_mul(&c, a6, b[4]);
    VERIFY_BITS_128(&c, 123);
    t[10] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    /* p11 */
    secp256k1_u128_accum_mul(&c, a5, b[6]);
    secp256k1_u128_accum_mul(&c, a6, b[5]);
    VERIFY_BITS_128(&c, 123);
    t[11] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    /* p12 */
    secp256k1_u128_accum_mul(&c, a6, b[6]);
    VERIFY_BITS_128(&c, 123);
    t[12] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    VERIFY_BITS_128(&c, 49);
    t[13] = secp256k1_u128_to_u64(&c);

    /* Step 2: [t13 .. t7] * 2^392 = [t13 .. t7] * R (mod p). */
    secp256k1_u128_from_u64(&c, t[0]);
    secp256k1_u128_accum_mul(&c, t[7], R);
    VERIFY_BITS_128(&c, 93);
    r[0] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    secp256k1_u128_accum_u64(&c, t[1]);
    secp256k1_u128_accum_mul(&c, t[8], R);
    VERIFY_BITS_128(&c, 93);
    r[1] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    secp256k1_u128_accum_u64(&c, t[2]);
    secp256k1_u128_accum_mul(&c, t[9], R);
    VERIFY_BITS_128(&c, 93);
    r[2] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    secp256k1_u128_accum_u64(&c, t[3]);
    secp256k1_u128_accum_mul(&c, t[10], R);
    VERIFY_BITS_128(&c, 93);
    r[3] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    secp256k1_u128_accum_u64(&c, t[4]);
    secp256k1_u128_accum_mul(&c, t[11], R);
    VERIFY_BITS_128(&c, 93);
    r[4] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    secp256k1_u128_accum_u64(&c, t[5]);
    secp256k1_u128_accum_mul(&c, t[12], R);
    VERIFY_BITS_128(&c, 93);
    r[5] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    secp256k1_u128_accum_u64(&c, t[6]);
    secp256k1_u128_accum_mul(&c, t[13], R);
    VERIFY_BITS_128(&c, 93);
    r[6] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    VERIFY_BITS_128(&c, 30);

    /* Step 3: x collects everything from bit 384 upwards, which is the part of
     * r[6] above bit 48 and the carry out of r[6]. x * 2^384 = x * C (mod p). */
    x = (r[6] >> 48) | (secp256k1_u128_to_u64(&c) << 8);
    VERIFY_BITS(x, 38);
    r[6] &= M >> 8;
    secp256k1_u128_from_u64(&c, r[0]);
    secp256k1_u128_accum_mul(&c, x, C);
    VERIFY_BITS_128(&c, 67);
    r[0] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    r[1] += secp256k1_u128_to_u64(&c);

    VERIFY_BITS(r[0], 56);
    VERIFY_BITS(r[1], 57);
    VERIFY_BITS(r[2], 56);
    VERIFY_BITS(r[3], 56);
    VERIFY_BITS(r[4], 56);
    VERIFY_BITS(r[5], 56);
    VERIFY_BITS(r[6], 48);
}

SECP256K1_FORCE_INLINE static void secp256k1_fe_sqr_inner(uint64_t *r, const uint64_t *a) {
    secp256k1_uint128 c;
    uint64_t t[14];
    uint64_t x;
    const uint64_t a0 = a[0], a1 = a[1], a2 = a[2], a3 = a[3], a4 = a[4], a5 = a[5], a6 = a[6];
    const uint64_t M = 0xFFFFFFFFFFFFFFULL, C = 0xD6AF901ULL, R = 0xD6AF90100ULL;

    VERIFY_BITS(a[0], 60);
    VERIFY_BITS(a[1], 60);
    VERIFY_BITS(a[2], 60);
    VERIFY_BITS(a[3], 60);
    VERIFY_BITS(a[4], 60);
    VERIFY_BITS(a[5], 60);
    VERIFY_BITS(a[6], 52);

    /* Step 1: t = a * a. Products of two different limbs are counted twice. */
    /* p0 */
    secp256k1_u128_mul(&c, a0, a0);
    VERIFY_BITS_128(&c, 123);
    t[0] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    /* p1 */
    secp256k1_u128_accum_mul(&c, a0*2, a1);
    VERIFY_BITS_128(&c, 123);
    t[1] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    /* p2 */
    secp256k1_u128_accum_mul(&c, a0*2, a2);
    secp256k1_u128_accum_mul(&c, a1, a1);
    VERIFY_BITS_128(&c, 123);
    t[2] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    /* p3 */
    secp256k1_u128_accum_mul(&c, a0*2, a3);
    secp256k1_u128_accum_mul(&c, a1*2, a2);
    VERIFY_BITS_128(&c, 123);
    t[3] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    /* p4 */
    secp256k1_u128_accum_mul(&c, a0*2, a4);
    secp256k1_u128_accum_mul(&c, a1*2, a3);
    secp256k1_u128_accum_mul(&c, a2, a2);
    VERIFY_BITS_128(&c, 123);
    t[4] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    /* p5 */
    secp256k1_u128_accum_mul(&c, a0*2, a5);
    secp256k1_u128_accum_mul(&c, a1*2, a4);
    secp256k1_u128_accum_mul(&c, a2*2, a3);
    VERIFY_BITS_128(&c, 123);
    t[5] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    /* p6 */
    secp256k1_u128_accum_mul(&c, a0*2, a6);
    secp256k1_u128_accum_mul(&c, a1*2, a5);
    secp256k1_u128_accum_mul(&c, a2*2, a4);
    secp256k1_u128_accum_mul(&c, a3, a3);
    VERIFY_BITS_128(&c, 123);
    t[6] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    /* p7 */
    secp256k1_u128_accum_mul(&c, a1*2, a6);
    secp256k1_u128_accum_mul(&c, a2*2, a5);
    secp256k1_u128_accum_mul(&c, a3*2, a4);
    VERIFY_BITS_128(&c, 123);
    t[7] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    /* p8 */
    secp256k1_u128_accum_mul(&c, a2*2, a6);
    secp256k1_u128_accum_mul(&c, a3*2, a5);
    secp256k1_u128_accum_mul(&c, a4, a4);
    VERIFY_BITS_128(&c, 123);
    t[8] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    /* p9 */
    secp256k1_u128_accum_mul(&c, a3*2, a6);
    secp256k1_u128_accum_mul(&c, a4*2, a5);
    VERIFY_BITS_128(&c, 123);
    t[9] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    /* p10 */
    secp256k1_u128_accum_mul(&c, a4*2, a6);
    secp256k1_u128_accum_mul(&c, a5, a5);
    VERIFY_BITS_128(&c, 123);
    t[10] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    /* p11 */
    secp256k1_u128_accum_mul(&c, a5*2, a6);
    VERIFY_BITS_128(&c, 123);
    t[11] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    /* p12 */
    secp256k1_u128_accum_mul(&c, a6, a6);
    VERIFY_BITS_128(&c, 123);
    t[12] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    VERIFY_BITS_128(&c, 49);
    t[13] = secp256k1_u128_to_u64(&c);

    /* Step 2: [t13 .. t7] * 2^392 = [t13 .. t7] * R (mod p). */
    secp256k1_u128_from_u64(&c, t[0]);
    secp256k1_u128_accum_mul(&c, t[7], R);
    VERIFY_BITS_128(&c, 93);
    r[0] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    secp256k1_u128_accum_u64(&c, t[1]);
    secp256k1_u128_accum_mul(&c, t[8], R);
    VERIFY_BITS_128(&c, 93);
    r[1] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    secp256k1_u128_accum_u64(&c, t[2]);
    secp256k1_u128_accum_mul(&c, t[9], R);
    VERIFY_BITS_128(&c, 93);
    r[2] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    secp256k1_u128_accum_u64(&c, t[3]);
    secp256k1_u128_accum_mul(&c, t[10], R);
    VERIFY_BITS_128(&c, 93);
    r[3] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    secp256k1_u128_accum_u64(&c, t[4]);
    secp256k1_u128_accum_mul(&c, t[11], R);
    VERIFY_BITS_128(&c, 93);
    r[4] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    secp256k1_u128_accum_u64(&c, t[5]);
    secp256k1_u128_accum_mul(&c, t[12], R);
    VERIFY_BITS_128(&c, 93);
    r[5] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    secp256k1_u128_accum_u64(&c, t[6]);
    secp256k1_u128_accum_mul(&c, t[13], R);
    VERIFY_BITS_128(&c, 93);
    r[6] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    VERIFY_BITS_128(&c, 30);

    /* Step 3: x collects everything from bit 384 upwards, which is the part of
     * r[6] above bit 48 and the carry out of r[6]. x * 2^384 = x * C (mod p). */
    x = (r[6] >> 48) | (secp256k1_u128_to_u64(&c) << 8);
    VERIFY_BITS(x, 38);
    r[6] &= M >> 8;
    secp256k1_u128_from_u64(&c, r[0]);
    secp256k1_u128_accum_mul(&c, x, C);
    VERIFY_BITS_128(&c, 67);
    r[0] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 56);
    r[1] += secp256k1_u128_to_u64(&c);

    VERIFY_BITS(r[0], 56);
    VERIFY_BITS(r[1], 57);
    VERIFY_BITS(r[2], 56);
    VERIFY_BITS(r[3], 56);
    VERIFY_BITS(r[4], 56);
    VERIFY_BITS(r[5], 56);
    VERIFY_BITS(r[6], 48);
}

#endif /* SECP256K1_FIELD_INNER7X56_IMPL_H */
