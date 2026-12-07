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

#ifdef ENABLE_MODULE_ECDH
/* Checks ECDH with the default hash function against known answers. */
static void test_ecdh_k384_known_answers(void) {
    size_t i;
    for (i = 0; i < ARRAY_SIZE(secp256k1_tests_k384_ecdh_kat); i++) {
        secp256k1_pubkey pubkey;
        unsigned char secret[32];

        CHECK(secp256k1_ec_pubkey_parse(CTX, &pubkey, secp256k1_tests_k384_ecdh_kat[i].pubkey, sizeof(secp256k1_tests_k384_ecdh_kat[i].pubkey)) == 1);
        CHECK(secp256k1_ecdh(CTX, secret, &pubkey, secp256k1_tests_k384_ecdh_kat[i].seckey, NULL, NULL) == 1);
        CHECK(memcmp(secret, secp256k1_tests_k384_ecdh_kat[i].secret, sizeof(secret)) == 0);
    }
}
#endif

/* Checks inversions that need more divsteps than all rounds but the last one
 * of the inversion in constant time provide. */
static void run_inverse_k384_known_answers(void) {
    static const secp256k1_fe fe_case[2] = SECP256K1_TESTS_K384_INVERSE_FE_CASE;
    static const secp256k1_scalar scalar_case[2] = SECP256K1_TESTS_K384_INVERSE_SCALAR_CASE;
    secp256k1_fe fe;
    secp256k1_scalar scalar;
    int i;

    for (i = 0; i < 2; i++) {
        secp256k1_fe_inv(&fe, &fe_case[i]);
        CHECK(fe_equal(&fe, &fe_case[1 - i]));
        secp256k1_fe_inv_var(&fe, &fe_case[i]);
        CHECK(fe_equal(&fe, &fe_case[1 - i]));
        secp256k1_scalar_inverse(&scalar, &scalar_case[i]);
        CHECK(secp256k1_scalar_eq(&scalar, &scalar_case[1 - i]));
        secp256k1_scalar_inverse_var(&scalar, &scalar_case[i]);
        CHECK(secp256k1_scalar_eq(&scalar, &scalar_case[1 - i]));
    }
}

/* Converts a number of 48 big-endian bytes to signed62 notation. */
static void bytes48_to_signed62(secp256k1_modinv64_signed62 *out, const unsigned char *in) {
    int i;
    memset(out->v, 0, sizeof(out->v));
    for (i = 0; i < 384; i++) {
        out->v[i / 62] |= (int64_t)((in[47 - i / 8] >> (i % 8)) & 1) << (i % 62);
    }
}

/* Checks the modular inversion with moduli of up to 384 bits. run_modinv_tests
 * stops at 256 bits, where the two highest limbs of a modulus are zero. */
static void run_modinv_k384_tests(void) {
    static const int64_t M62 = (int64_t)(UINT64_MAX >> 2);
    size_t i;

    for (i = 0; i < ARRAY_SIZE(secp256k1_tests_k384_modinv); i++) {
        secp256k1_modinv64_signed62 x, inverse, out;
        secp256k1_modinv64_modinfo m;
        int round, var, j;

        bytes48_to_signed62(&x, secp256k1_tests_k384_modinv[i].x);
        bytes48_to_signed62(&inverse, secp256k1_tests_k384_modinv[i].inverse);
        bytes48_to_signed62(&m.modulus, secp256k1_tests_k384_modinv[i].modulus);
        m.modulus_inv62 = modinv2p64(m.modulus.v[0]) & M62;

        for (round = 0; round < 4; round++) {
            for (var = 0; var < 2; var++) {
                out = x;
                (var ? secp256k1_modinv64_var : secp256k1_modinv64)(&out, &m);
                for (j = 0; j < 7; j++) CHECK(out.v[j] == inverse.v[j]);
                (var ? secp256k1_modinv64_var : secp256k1_modinv64)(&out, &m);
                for (j = 0; j < 7; j++) CHECK(out.v[j] == x.v[j]);
            }
            /* Change the sign of limbs of the modulus without changing its value. */
            for (j = 0; j < 12; j++) {
                int pos = testrand_int(6);
                if (m.modulus.v[pos] > 0 && m.modulus.v[pos + 1] <= M62) {
                    m.modulus.v[pos] -= (M62 + 1);
                    m.modulus.v[pos + 1] += 1;
                } else if (m.modulus.v[pos] < 0 && m.modulus.v[pos + 1] >= -M62) {
                    m.modulus.v[pos] += (M62 + 1);
                    m.modulus.v[pos + 1] -= 1;
                }
            }
        }
    }
}

/* Checks secp256k1_tagged_sha384 against a known answer. */
static void run_tagged_sha384_api_tests(void) {
    /* SHA384(SHA384("tag") || SHA384("tag") || "msg") */
    static const unsigned char expected[48] = {
        0x3f, 0x0f, 0xa4, 0x0c, 0x70, 0x08, 0x39, 0x7b, 0xf7, 0xae, 0x95, 0xe4, 0xbd, 0x74, 0x6e, 0xed,
        0xab, 0x42, 0x25, 0x71, 0x0d, 0x5d, 0xc2, 0x65, 0x3d, 0x96, 0xb3, 0xb2, 0x61, 0x13, 0x9f, 0x1a,
        0x05, 0xc4, 0xe8, 0xc2, 0x04, 0x4e, 0x84, 0x79, 0x2b, 0xfe, 0x96, 0x81, 0x6d, 0x97, 0x98, 0xe0
    };
    static const unsigned char tag[3] = {'t', 'a', 'g'};
    static const unsigned char msg[3] = {'m', 's', 'g'};
    unsigned char hash48[48];

    CHECK(secp256k1_tagged_sha384(CTX, hash48, tag, sizeof(tag), msg, sizeof(msg)) == 1);
    CHECK(memcmp(hash48, expected, sizeof(hash48)) == 0);
    CHECK_ILLEGAL(CTX, secp256k1_tagged_sha384(CTX, NULL, tag, sizeof(tag), msg, sizeof(msg)));
    CHECK_ILLEGAL(CTX, secp256k1_tagged_sha384(CTX, hash48, NULL, 0, msg, sizeof(msg)));
    CHECK_ILLEGAL(CTX, secp256k1_tagged_sha384(CTX, hash48, tag, sizeof(tag), NULL, 0));
}

#endif /* SECP256K1_TESTS_K384_IMPL_H */
