/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_TESTS_K384_IMPL_H
#define SECP256K1_TESTS_K384_IMPL_H

/* Unit tests for the 384-bit curve that have no shared code with a secp256k1
 * test. tests.c includes this file in place of its own test_fe_mul. */

/* Takes the place of test_fe_mul in tests.c. Checks a field multiplication or
 * squaring against a schoolbook multiplication on bytes and a reduction that
 * uses nothing but 2^384 = fold (mod p). */
static void test_fe_mul(const secp256k1_fe* a, const secp256k1_fe* b, int use_sqr) {
    /* 2^384 - p */
    static const uint64_t fold = 0xD6AF901;
    secp256k1_fe c, an, bn;
    /* The inputs and the result of the field code, big endian. */
    unsigned char a48[48], b48[48], c48[48];
    /* First the columns of the schoolbook product, then its bytes. Little endian. */
    uint32_t col[96];
    /* The reduced product before and after adding fold, little endian. */
    unsigned char r[48], s[48];
    uint64_t carry;
    int i, j;

    c = *a;
    if (use_sqr) {
        secp256k1_fe_sqr(&c, &c);
    } else {
        secp256k1_fe_mul(&c, &c, b);
    }
    an = *a;
    bn = *b;
    secp256k1_fe_normalize_var(&c);
    secp256k1_fe_normalize_var(&an);
    secp256k1_fe_normalize_var(&bn);
    secp256k1_fe_get_b32(a48, &an);
    secp256k1_fe_get_b32(b48, &bn);
    secp256k1_fe_get_b32(c48, &c);

    memset(col, 0, sizeof(col));
    for (i = 0; i < 48; i++) {
        for (j = 0; j < 48; j++) {
            col[i + j] += (uint32_t)a48[47 - i] * b48[47 - j];
        }
    }
    carry = 0;
    for (i = 0; i < 96; i++) {
        carry += col[i];
        col[i] = carry & 0xFF;
        carry >>= 8;
    }
    CHECK(carry == 0);
    /* r = low half + fold * high half */
    for (i = 0; i < 48; i++) {
        carry += col[i] + fold * col[48 + i];
        r[i] = carry & 0xFF;
        carry >>= 8;
    }
    /* What is left in carry counts multiples of 2^384. Fold it in as well. */
    while (carry != 0) {
        carry *= fold;
        for (i = 0; i < 48; i++) {
            carry += r[i];
            r[i] = carry & 0xFF;
            carry >>= 8;
        }
    }
    /* r >= p exactly if r + fold reaches 2^384, and then r - p = r + fold - 2^384. */
    carry = fold;
    for (i = 0; i < 48; i++) {
        carry += r[i];
        s[i] = carry & 0xFF;
        carry >>= 8;
    }
    for (i = 0; i < 48; i++) {
        CHECK(c48[47 - i] == (carry ? s[i] : r[i]));
    }
}

/* Checks key creation, signing and verification against known answers. */
static void run_ecdsa_k384_known_answers(void) {
    size_t i;
    for (i = 0; i < ARRAY_SIZE(secp256k1_tests_k384_ecdsa_kat); i++) {
        secp256k1_pubkey pubkey;
        secp256k1_ecdsa_signature sig;
        unsigned char buf[97];
        size_t len = sizeof(buf);

        CHECK(secp256k1_ec_pubkey_create(CTX, &pubkey, secp256k1_tests_k384_ecdsa_kat[i].seckey) == 1);
        CHECK(secp256k1_ec_pubkey_serialize(CTX, buf, &len, &pubkey, SECP256K1_EC_UNCOMPRESSED) == 1);
        CHECK(len == sizeof(buf));
        CHECK(memcmp(buf, secp256k1_tests_k384_ecdsa_kat[i].pubkey, len) == 0);
        CHECK(secp256k1_ecdsa_sign(CTX, &sig, secp256k1_tests_k384_ecdsa_kat[i].msg, secp256k1_tests_k384_ecdsa_kat[i].seckey, NULL, NULL) == 1);
        CHECK(secp256k1_ecdsa_signature_serialize_compact(CTX, buf, &sig) == 1);
        CHECK(memcmp(buf, secp256k1_tests_k384_ecdsa_kat[i].sig, 96) == 0);
        CHECK(secp256k1_ecdsa_verify(CTX, &sig, secp256k1_tests_k384_ecdsa_kat[i].msg, &pubkey) == 1);
    }
}

#endif /* SECP256K1_TESTS_K384_IMPL_H */
